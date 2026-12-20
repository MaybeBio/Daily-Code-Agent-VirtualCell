"""10x PBMC 10k multiome, stage A (GPU): frozen scGPT over ALL 11,139 cells (RNA modality only) and per-cell
feature activity of every dictionary of --run (tcell_scgpt = fit on Cano-Gamez CD4 T cells; pbmc_scgpt = fit on
Kang PBMC). Same arithmetic as scripts/07_multiome_extract.py (which is Katko-specific: timepoint x donor
subsampling, spike-in filter); only the data loading differs.

  activity[cell, k] = mean over the cell's gene tokens (no <cls>, no padding) of dict.encode(token residual)[k]

Writes results/multiome/pbmc10x_<run>_L<layer>/ (never results/multiome/L<layer>/):
  obs.parquet, act_<dict>.npy, fracact_<dict>.npy (SAE), cell_resid.npy, extract_meta.json
    sbatch --job-name=cs_p10x scripts/slurm/gpu.sbatch scripts/07_multiome_pbmc10x.py --run pbmc_scgpt
Other models (dictionaries fit on Cano-Gamez only; settings as scripts/slurm/multiome_run_model.sh):
    ... 07_multiome_pbmc10x.py --model geneformer --run tcell_geneformer --layer 8 --max_len 2048 --bs 32
    ... 07_multiome_pbmc10x.py --model transcriptformer --run tcell_transcriptformer --layer 7 --max_len 2047 --bs 16
    ... 07_multiome_pbmc10x.py --model uce --run tcell_uce --layer 16 --bs 64
"""
import argparse
import json
import os
import time

import numpy as np
import torch

from scsteer import data as D
from scsteer.common import iter_batches
from scsteer.dictionaries import Dictionary
from scsteer.models import load_model

p = argparse.ArgumentParser()
p.add_argument("--layer", type=int, default=7)
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--model", default="scgpt")
p.add_argument("--max_len", type=int, default=1200)
p.add_argument("--bs", type=int, default=48)
p.add_argument("--root", default="results")
p.add_argument("--limit", type=int, default=0)
a = p.parse_args()

ddir = f"{a.root}/dicts/{a.run}/L{a.layer}_token"
out = f"{a.root}/multiome/pbmc10x_{a.run}_L{a.layer}"
os.makedirs(out, exist_ok=True)
assert os.path.exists(f"{ddir}/selection.json")

import anndata as ad_

rna = ad_.read_h5ad(D.PROCESSED / "multiome_rna.h5ad")
idx = np.arange(rna.n_obs)
if a.limit:
    idx = idx[: a.limit]
meta = rna.obs.iloc[idx].copy()
meta["adata_idx"] = idx
meta["obs_name"] = rna.obs_names[idx]
for c in meta.columns:
    if meta[c].dtype.name == "category" or meta[c].dtype == object:
        meta[c] = meta[c].astype(str)
print(meta["cell_type"].value_counts(), flush=True)

dev = "cuda"


class GpuEnc:
    """Same arithmetic as Dictionary.encode, on GPU tensors (copy of 07_multiome_extract.GpuEnc)."""

    def __init__(self, d: Dictionary):
        self.d = d
        self.K = d.n_features
        self.mean = torch.from_numpy(np.asarray(d.mean, np.float32)).to(dev)
        self.sae = d.sae.to(dev).eval() if d.sae is not None else None
        self.W = None if d.sae is not None else torch.from_numpy(np.asarray(d.enc_W, np.float32)).to(dev)
        self.scale = float(d.scale)

    @torch.no_grad()
    def __call__(self, x):
        if self.sae is not None:
            return self.sae.encode((x - self.mean) / self.scale)
        return (x - self.mean) @ self.W.T


names = ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["diffmeans", "probe", "random", "random_cov"]
enc = {}
for n in names:
    f = f"{ddir}/{n}.pt"
    if os.path.exists(f):
        enc[n] = GpuEnc(Dictionary.from_state(torch.load(f, weights_only=False), device="cpu"))
print("dictionaries:", {n: e.K for n, e in enc.items()}, flush=True)

m = load_model(a.model, device=dev)
genes = list(rna.var_names)
X = rna.X[idx].tocsr()
del rna
gok = np.asarray(m._gene_map(genes)) >= 0
tot, det = np.asarray(X.sum(0)).ravel(), np.asarray((X > 0).sum(0)).ravel()
cover = dict(n_genes=int(len(gok)), n_in_vocab=int(gok.sum()), frac_counts=float(tot[gok].sum() / tot.sum()),
             frac_detections=float(det[gok].sum() / det.sum()))
print("vocabulary coverage:", cover, flush=True)
N = X.shape[0]
act = {n: np.zeros((N, e.K), np.float32) for n, e in enc.items()}
frac = {n: np.zeros((N, e.K), np.float16) for n, e in enc.items() if e.sae is not None}
resid = np.zeros((N, m.d_model), np.float32)
ntok = np.zeros(N, np.int32)
checked, enc_err = False, {}
t0 = time.time()
for s, e in iter_batches(N, a.bs):
    batch = m.tokenize(X[s:e], genes, max_len=a.max_len, seed=0, cell_offset=int(idx[s]))
    o = m.forward(batch, capture_layers=[a.layer], return_expr=False, amp=True)
    h = o["acts"][a.layer].float()
    gm = ~batch["padding_mask"].to(h.device)
    gm[:, 0] = False  # drop <cls>
    # same special-token exclusion as 07_multiome_extract.py / 01_extract.py (both are no-ops for scGPT)
    if getattr(m, "eos_id", None) is not None:  # Geneformer: drop <eos>
        gm = gm & (batch["gene_ids"].to(gm.device) != m.eos_id)
    if "special_mask" in batch:  # UCE: drop chromosome marker tokens
        gm = gm & ~batch["special_mask"].to(gm.device)
    B, L, Dm = h.shape
    cnt = gm.sum(1).clamp(min=1).float()
    ntok[s:e] = gm.sum(1).cpu().numpy()
    resid[s:e] = ((h * gm[..., None]).sum(1) / cnt[:, None]).cpu().numpy()
    flat = h[gm]
    rows = torch.arange(B, device=h.device)[:, None].expand(B, L)[gm]
    for n, en in enc.items():
        z = en(flat)
        acc = torch.zeros(B, en.K, device=h.device).index_add_(0, rows, z)
        act[n][s:e] = (acc / cnt[:, None]).cpu().numpy()
        if en.sae is not None:
            fa = torch.zeros(B, en.K, device=h.device).index_add_(0, rows, (z > 0).float())
            frac[n][s:e] = (fa / cnt[:, None]).half().cpu().numpy()
    if not checked:
        xs = flat[:4096].cpu().numpy()
        for n, en in enc.items():
            ref = en.d.encode(xs)
            err = float(np.abs(ref - en(flat[:4096]).cpu().numpy()).max())
            assert err < 1e-2 * max(1.0, float(np.abs(ref).max())), (n, err)
            enc_err[n] = err
        print("encode check ok", enc_err, flush=True)
        checked = True
    if (s // a.bs) % 50 == 0:
        print(f"{e}/{N} cells  {e / (time.time() - t0):.0f}/s", flush=True)

meta["n_tokens"] = ntok
meta.reset_index(drop=True).to_parquet(f"{out}/obs.parquet")
np.save(f"{out}/cell_resid.npy", resid)
for n in act:
    np.save(f"{out}/act_{n}.npy", act[n])
for n in frac:
    np.save(f"{out}/fracact_{n}.npy", frac[n])
json.dump(dict(dataset="pbmc10x", layer=a.layer, run=a.run, model=a.model, n=int(N), max_len=a.max_len, bs=a.bs,
               dicts={n: e.K for n, e in enc.items()}, median_tokens=float(np.median(ntok)),
               frac_cells_truncated=float((ntok >= a.max_len - 1).mean()), vocab_coverage=cover,
               encode_check_max_abs_diff=enc_err, tokens_q05_q50_q95=[float(q) for q in np.quantile(ntok, [.05, .5, .95])],
               frac_cells_at_token_max=float((ntok == ntok.max()).mean())), open(f"{out}/extract_meta.json", "w"), indent=1)
print("DONE", out, "N", N, "median tokens", np.median(ntok), flush=True)
