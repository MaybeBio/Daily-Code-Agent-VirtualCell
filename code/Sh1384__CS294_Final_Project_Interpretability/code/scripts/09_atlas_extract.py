"""Atlas arm, stage 1 (GPU): token-level activations of the frozen model on the scBaseCount subsample.

Same recipe as 01_extract.py (same tokenisation, same random-token sampling, residual stream after block l),
but the atlas has no state label, so there is no `y` and no stratified subsampling: every atlas cell is used
(or --n_cells at random), and a random --val_frac of CELLS is marked split='val' (held-out tokens for FVU).

Outputs (results/acts/<run>/):
  meta.parquet  obs of the extracted cells (+ adata_idx, split in {train, val})
  tok_L<l>.npy (fp16) [n_tok, D], tok_cell.npy, tok_gene.npy, tok_val.npy   sampled gene tokens (all cells)
  cell_L<l>.npy [cells, D] mean over gene tokens, final_emb.npy, n_tokens.npy
"""
import argparse
import os
import time

import numpy as np
import torch

from scsteer import data as D
from scsteer.common import iter_batches
from scsteer.models import load_model

p = argparse.ArgumentParser()
p.add_argument("--model", default="scgpt")
p.add_argument("--run", default="atlas_scgpt")
p.add_argument("--size", default="", help="'' = 244k subsample, '1M' = scbasecount_human_1M.h5ad")
p.add_argument("--layers", type=int, nargs="+", default=[5, 7, 9])
p.add_argument("--n_cells", type=int, default=0, help="0 = all cells")
p.add_argument("--val_frac", type=float, default=0.05)
p.add_argument("--tok_per_cell", type=int, default=12)
p.add_argument("--max_len", type=int, default=1200)
p.add_argument("--bs", type=int, default=64)
p.add_argument("--root", default="results")
a = p.parse_args()
out = f"{a.root}/acts/{a.run}"
os.makedirs(out, exist_ok=True)

ad = D.load_scbasecount(size=a.size)
rng = np.random.default_rng(0)
idx = np.arange(ad.n_obs)
if a.n_cells and a.n_cells < ad.n_obs:
    idx = np.sort(rng.choice(idx, a.n_cells, replace=False))
meta = ad.obs.iloc[idx].copy()
meta["adata_idx"] = idx
meta["obs_name"] = ad.obs_names[idx]
meta["split"] = np.where(rng.random(len(idx)) < a.val_frac, "val", "train")
for c in meta.columns:
    if meta[c].dtype.name == "category" or meta[c].dtype == object:
        meta[c] = meta[c].astype(str)
meta.reset_index(drop=True).to_parquet(f"{out}/meta.parquet")
print(meta["split"].value_counts(), meta["tissue"].nunique(), "tissues", meta["srx"].nunique(), "experiments", flush=True)

m = load_model(a.model, device="cuda")
genes = list(ad.var_names)
X = ad.X.tocsr() if len(idx) == ad.n_obs else ad.X[idx].tocsr()
N, Dm = X.shape[0], m.d_model
cell = {l: np.zeros((N, Dm), np.float32) for l in a.layers}
final = np.zeros((N, Dm), np.float32)
ntok = np.zeros(N, np.int32)
cap = N * a.tok_per_cell  # preallocated (fp16) so that 10M+ tokens never exist twice in RAM
tok = {l: np.zeros((cap, Dm), np.float16) for l in a.layers}
nt = 0
tok_cell, tok_gene, tok_val = [], [], []
g = torch.Generator(device="cpu").manual_seed(0)
t0 = time.time()
for s, e in iter_batches(N, a.bs):
    batch = m.tokenize(X[s:e], genes, max_len=a.max_len, seed=0, cell_offset=s)
    o = m.forward(batch, capture_layers=a.layers, return_expr=False, amp=True)
    pad = batch["padding_mask"].to(o["cell_emb"].device)
    gm = ~pad
    gm[:, 0] = False
    w = gm.float() / gm.sum(1, keepdim=True).clamp(min=1)
    final[s:e] = o["cell_emb"].float().cpu().numpy()
    ntok[s:e] = gm.sum(1).cpu().numpy()
    r = torch.rand(gm.shape, generator=g).to(gm.device).masked_fill(~gm, 2.0)
    k = min(a.tok_per_cell, gm.shape[1])
    ti = r.argsort(1)[:, :k]
    kt = torch.gather(gm, 1, ti)
    rows = torch.arange(e - s, device=gm.device)[:, None].expand_as(ti)
    for l in a.layers:
        h = o["acts"][l].float()
        cell[l][s:e] = (h * w[..., None]).sum(1).cpu().numpy()
        t_ = h[rows[kt], ti[kt]].half().cpu().numpy()
        tok[l][nt:nt + len(t_)] = t_
    tok_cell.append((rows[kt] + s).cpu().numpy())
    nt += len(tok_cell[-1])
    tok_gene.append(batch["gene_ids"].to(gm.device)[rows[kt], ti[kt]].cpu().numpy())
    tok_val.append(batch["values"].to(gm.device)[rows[kt], ti[kt]].float().cpu().numpy())
    if (s // a.bs) % 200 == 0:
        print(f"{e}/{N} cells  {e / (time.time() - t0):.0f} cells/s", flush=True)

np.save(f"{out}/final_emb.npy", final)
np.save(f"{out}/n_tokens.npy", ntok)
for l in a.layers:
    np.save(f"{out}/cell_L{l}.npy", cell[l])
    np.save(f"{out}/tok_L{l}.npy", tok[l][:nt])
np.save(f"{out}/tok_cell.npy", np.concatenate(tok_cell))
np.save(f"{out}/tok_gene.npy", np.concatenate(tok_gene))
np.save(f"{out}/tok_val.npy", np.concatenate(tok_val))
print("median gene tokens per cell", np.median(ntok), "DONE", out, "tokens", sum(len(x) for x in tok_cell), flush=True)
