"""Multiome aim, stage A (GPU): frozen scGPT over a stratified subsample of the Katko CD4 T-cell multiome
(RNA modality only) and per-nucleus feature activity of every dictionary fitted on Cano-Gamez.

  activity[cell, k] = mean over the cell's gene tokens (no <cls>, no padding) of dict.encode(token residual)[k]

Token activations are encoded on the GPU inside the forward loop and never stored.
Writes results/multiome/L<layer>/:
  obs.parquet            obs of the extracted nuclei (+ adata_idx = row in the Katko AnnData, obs_name, n_tokens)
  act_<dict>.npy         [cells, K] float32 per-nucleus feature activity
  fracact_<dict>.npy     [cells, K] float16 fraction of the cell's tokens with non-zero activation (SAE only)
  cell_resid.npy         [cells, D] mean gene-token residual (lets linear dictionaries be re-encoded offline)
  extract_meta.json
"""
import argparse
import glob
import json
import os
import time

import numpy as np
import pandas as pd
import torch

from scsteer import data as D
from scsteer.common import iter_batches
from scsteer.dictionaries import Dictionary
from scsteer.models import load_model

p = argparse.ArgumentParser()
p.add_argument("--layer", type=int, default=7)
p.add_argument("--run", default="tcell_scgpt", help="dictionary run (results/dicts/<run>/L<layer>_token)")
p.add_argument("--model", default="scgpt")
p.add_argument("--n_per_timepoint", type=int, default=6000)
p.add_argument("--max_len", type=int, default=1200)
p.add_argument("--bs", type=int, default=48)
p.add_argument("--seed", type=int, default=0)
p.add_argument("--root", default="results")
p.add_argument("--limit", type=int, default=0, help="debug: only the first N selected nuclei")
p.add_argument("--out_tag", default=None, help="output dir = results/multiome/<out_tag>_L<layer>; default: "
               "L<layer> for --run tcell_scgpt (original scGPT paths), <run>_L<layer> for any other run")
p.add_argument("--obs_from", default=None, help="obs.parquet of an earlier extraction: reuse exactly its nuclei "
               "(adata_idx, same order) instead of drawing a new subsample")
a = p.parse_args()

ddir = f"{a.root}/dicts/{a.run}/L{a.layer}_token"
tag = a.out_tag if a.out_tag is not None else ("" if a.run == "tcell_scgpt" else a.run)
pre = f"{tag}_" if tag else ""
out = f"{a.root}/multiome/{pre}L{a.layer}"
os.makedirs(out, exist_ok=True)
assert os.path.exists(f"{ddir}/selection.json"), f"{ddir} has no selection.json (layer not finished?)"

# ---------------------------------------------------------------- nuclei: stratified by timepoint x donor
rna, _ = None, None
import anndata as ad_

rna = ad_.read_h5ad(D.PROCESSED / "multiome_tcell_rna.h5ad")
obs = rna.obs.copy()
obs["adata_idx"] = np.arange(len(obs))
ok = ~obs["putative_resting_spikein"].astype(bool).values
rng = np.random.default_rng(a.seed)
keep = []
for tp, g in obs[ok].groupby("timepoint", observed=True):
    groups = sorted([d.adata_idx.values for _, d in g.groupby("donor", observed=True)], key=len)
    remaining = a.n_per_timepoint
    for i, gi in enumerate(groups):  # equal donor quota, unused quota redistributed to larger donors
        take = min(remaining // (len(groups) - i), len(gi))
        keep.append(rng.choice(gi, take, replace=False))
        remaining -= take
idx = np.sort(np.concatenate(keep))
if a.obs_from:  # same nuclei as an earlier run (chromatin / motif scores are aligned to them by cell)
    ref = pd.read_parquet(a.obs_from)
    idx = ref["adata_idx"].values.astype(np.int64)
    assert (np.diff(idx) > 0).all() and (rna.obs_names[idx] == ref["obs_name"].values).all(), "obs_from does not match the AnnData"
    assert ok[idx].all()
if a.limit:
    idx = np.sort(rng.choice(idx, a.limit, replace=False))
meta = obs.iloc[idx].copy()
meta["obs_name"] = rna.obs_names[idx]
for c in meta.columns:
    if meta[c].dtype.name == "category" or meta[c].dtype == object:
        meta[c] = meta[c].astype(str)
print(pd.crosstab(meta["timepoint"], meta["donor"]), flush=True)

# ---------------------------------------------------------------- dictionaries -> GPU encoders
dev = "cuda"


class GpuEnc:
    """Same arithmetic as Dictionary.encode, on GPU tensors."""

    def __init__(self, d: Dictionary):
        self.d = d
        self.K = d.n_features
        self.mean = torch.from_numpy(np.asarray(d.mean, np.float32)).to(dev)
        self.sae = d.sae.to(dev).eval() if d.sae is not None else None
        self.W = None if d.sae is not None else torch.from_numpy(np.asarray(d.enc_W, np.float32)).to(dev)
        self.scale = float(d.scale)

    @torch.no_grad()
    def __call__(self, x):  # x [n, D] float32
        if self.sae is not None:
            return self.sae.encode((x - self.mean) / self.scale)
        return (x - self.mean) @ self.W.T


names = ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["diffmeans", "probe", "random", "random_cov"]
enc = {}
for n in names:
    f = f"{ddir}/{n}.pt"
    if not os.path.exists(f):
        print("MISSING dictionary", f, flush=True)
        continue
    enc[n] = GpuEnc(Dictionary.from_state(torch.load(f, weights_only=False), device="cpu"))
print("dictionaries:", {n: e.K for n, e in enc.items()}, flush=True)

# ---------------------------------------------------------------- forward
m = load_model(a.model, device=dev)
genes = list(rna.var_names)
X = rna.X[idx].tocsr()
del rna
cover = None
if hasattr(m, "_gene_map"):  # vocabulary coverage of the Katko var_names (symbols) for this model
    gok = np.asarray(m._gene_map(genes)) >= 0
    tot, det = np.asarray(X.sum(0)).ravel(), np.asarray((X > 0).sum(0)).ravel()
    cover = dict(n_genes=int(len(gok)), n_in_vocab=int(gok.sum()), frac_genes=float(gok.mean()),
                 frac_counts=float(tot[gok].sum() / tot.sum()), frac_detections=float(det[gok].sum() / det.sum()),
                 n_expressed_genes=int((det > 0).sum()), frac_expressed_genes=float(gok[det > 0].mean()))
    print("vocabulary coverage:", cover, flush=True)
N = X.shape[0]
act = {n: np.zeros((N, e.K), np.float32) for n, e in enc.items()}
frac = {n: np.zeros((N, e.K), np.float16) for n, e in enc.items() if e.sae is not None}
resid = np.zeros((N, m.d_model), np.float32)
ntok = np.zeros(N, np.int32)
checked = False
enc_err = {}
t0 = time.time()
for s, e in iter_batches(N, a.bs):
    batch = m.tokenize(X[s:e], genes, max_len=a.max_len, seed=0, cell_offset=int(idx[s]))
    o = m.forward(batch, capture_layers=[a.layer], return_expr=False, amp=True)
    h = o["acts"][a.layer].float()  # [B, L, D]
    gm = ~batch["padding_mask"].to(h.device)
    gm[:, 0] = False  # drop <cls>
    # same special-token exclusion as scripts/01_extract.py (both are no-ops for scGPT)
    if getattr(m, "eos_id", None) is not None:  # Geneformer: drop <eos>
        gm = gm & (batch["gene_ids"].to(gm.device) != m.eos_id)
    if "special_mask" in batch:  # UCE: drop chromosome marker tokens
        gm = gm & ~batch["special_mask"].to(gm.device)
    B, L, Dm = h.shape
    cnt = gm.sum(1).clamp(min=1).float()
    ntok[s:e] = gm.sum(1).cpu().numpy()
    resid[s:e] = ((h * gm[..., None]).sum(1) / cnt[:, None]).cpu().numpy()
    flat = h[gm]  # [n_tok, D]
    rows = torch.arange(B, device=h.device)[:, None].expand(B, L)[gm]
    for n, en in enc.items():
        z = en(flat)
        acc = torch.zeros(B, en.K, device=h.device).index_add_(0, rows, z)
        act[n][s:e] = (acc / cnt[:, None]).cpu().numpy()
        if en.sae is not None:
            fa = torch.zeros(B, en.K, device=h.device).index_add_(0, rows, (z > 0).float())
            frac[n][s:e] = (fa / cnt[:, None]).half().cpu().numpy()
    if not checked:  # GPU encoder must reproduce Dictionary.encode
        xs = flat[:4096].cpu().numpy()
        for n, en in enc.items():
            ref = en.d.encode(xs)
            got = en(flat[:4096]).cpu().numpy()
            err = float(np.abs(ref - got).max())
            assert err < 1e-2 * max(1.0, float(np.abs(ref).max())), (n, err)
            enc_err[n] = err
            print(f"encode check {n}: max abs diff {err:.2e} (max |ref| {np.abs(ref).max():.2f})", flush=True)
        checked = True
    if (s // a.bs) % 50 == 0:
        print(f"{e}/{N} nuclei  {e / (time.time() - t0):.0f}/s", flush=True)

meta["n_tokens"] = ntok
meta.reset_index(drop=True).to_parquet(f"{out}/obs.parquet")
np.save(f"{out}/cell_resid.npy", resid)
for n in act:
    np.save(f"{out}/act_{n}.npy", act[n])
for n in frac:
    np.save(f"{out}/fracact_{n}.npy", frac[n])
em = dict(layer=a.layer, run=a.run, model=a.model, n=int(N), n_per_timepoint=a.n_per_timepoint,
          max_len=a.max_len, seed=a.seed, dicts={n: e.K for n, e in enc.items()},
          median_tokens=float(np.median(ntok)), frac_cells_truncated=float((ntok >= a.max_len - 1).mean()))
if tag or a.obs_from:  # extra provenance for non-default runs (default scGPT file keeps its original keys)
    em.update(out_tag=tag, obs_from=a.obs_from, bs=a.bs, tokenize_seed=0, cell_offset="adata_idx",
              vocab_coverage=cover, encode_check_max_abs_diff=enc_err,
              tokens_q05_q50_q95=[float(q) for q in np.quantile(ntok, [.05, .5, .95])])
json.dump(em, open(f"{out}/extract_meta.json", "w"), indent=1)
print("DONE", out, "N", N, "median tokens", np.median(ntok), flush=True)
