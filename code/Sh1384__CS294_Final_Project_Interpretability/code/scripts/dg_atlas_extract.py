"""Atlas arm, stage 1 (GPU), model-generic and disk-lean variant of scripts/09_atlas_extract.py (which is left
unchanged). Differences:
  * gene-token mask as in 01_extract.py: also drops Geneformer's <eos> and UCE's chromosome markers
    (09_atlas_extract.py only drops position 0 and padding, which is correct for scGPT only);
  * stores only what the atlas fit needs (meta.parquet, tok_L<l>.npy fp16, tok_cell / tok_gene / tok_val,
    n_tokens.npy) -- no per-cell mean activations or final embeddings (d_model 1152 x 244k cells x fp32 = 1.1 GB each);
  * optional --shard i --n_shards n (cells idx % n == i) writing to <run>/shard<i>/, for slow models.
Same tokenisation, same random-token sampling and the same 5 % of CELLS held out as split='val'.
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
p.add_argument("--model", required=True)
p.add_argument("--run", required=True)
p.add_argument("--size", default="")
p.add_argument("--layers", type=int, nargs="+", required=True)
p.add_argument("--n_cells", type=int, default=0, help="0 = all cells")
p.add_argument("--val_frac", type=float, default=0.05)
p.add_argument("--tok_per_cell", type=int, default=6)
p.add_argument("--max_len", type=int, default=1200)
p.add_argument("--bs", type=int, default=64)
p.add_argument("--shard", type=int, default=0)
p.add_argument("--n_shards", type=int, default=1)
p.add_argument("--root", default="results")
a = p.parse_args()
out = f"{a.root}/acts/{a.run}" + (f"/shard{a.shard}" if a.n_shards > 1 else "")
os.makedirs(out, exist_ok=True)

ad = D.load_scbasecount(size=a.size)
rng = np.random.default_rng(0)
idx = np.arange(ad.n_obs)
if a.n_cells and a.n_cells < ad.n_obs:
    idx = np.sort(rng.choice(idx, a.n_cells, replace=False))
split = np.where(rng.random(len(idx)) < a.val_frac, "val", "train")
if a.n_shards > 1:
    k = np.arange(len(idx)) % a.n_shards == a.shard
    idx, split = idx[k], split[k]
meta = ad.obs.iloc[idx].copy()
meta["adata_idx"] = idx
meta["obs_name"] = ad.obs_names[idx]
meta["split"] = split
for c in meta.columns:
    if meta[c].dtype.name == "category" or meta[c].dtype == object:
        meta[c] = meta[c].astype(str)
meta.reset_index(drop=True).to_parquet(f"{out}/meta.parquet")
print(meta["split"].value_counts(), meta["tissue"].nunique(), "tissues", meta["srx"].nunique(), "experiments", flush=True)

m = load_model(a.model, device="cuda")
genes = list(ad.var_names)
X = ad.X.tocsr() if len(idx) == ad.n_obs else ad.X[idx].tocsr()
N, Dm = X.shape[0], m.d_model
ntok = np.zeros(N, np.int32)
cap = N * a.tok_per_cell
tok = {l: np.zeros((cap, Dm), np.float16) for l in a.layers}
nt = 0
tok_cell, tok_gene, tok_val = [], [], []
g = torch.Generator(device="cpu").manual_seed(a.shard)
t0 = time.time()
for s, e in iter_batches(N, a.bs):
    batch = m.tokenize(X[s:e], genes, max_len=a.max_len, seed=0, cell_offset=s)
    o = m.forward(batch, capture_layers=a.layers, return_expr=False, amp=True)
    pad = batch["padding_mask"].to(o["cell_emb"].device)
    gm = ~pad
    gm[:, 0] = False
    if getattr(m, "eos_id", None) is not None:
        gm = gm & (batch["gene_ids"].to(gm.device) != m.eos_id)
    if "special_mask" in batch:
        gm = gm & ~batch["special_mask"].to(gm.device)
    ntok[s:e] = gm.sum(1).cpu().numpy()
    r = torch.rand(gm.shape, generator=g).to(gm.device).masked_fill(~gm, 2.0)
    k = min(a.tok_per_cell, gm.shape[1])
    ti = r.argsort(1)[:, :k]
    kt = torch.gather(gm, 1, ti)
    rows = torch.arange(e - s, device=gm.device)[:, None].expand_as(ti)
    n_new = int(kt.sum())
    for l in a.layers:
        h = o["acts"][l].float()
        tok[l][nt:nt + n_new] = h[rows[kt], ti[kt]].half().cpu().numpy()
    tok_cell.append((rows[kt] + s).cpu().numpy())
    nt += n_new
    tok_gene.append(batch["gene_ids"].to(gm.device)[rows[kt], ti[kt]].cpu().numpy())
    tok_val.append(batch["values"].to(gm.device)[rows[kt], ti[kt]].float().cpu().numpy())
    if (s // a.bs) % 200 == 0:
        print(f"{e}/{N} cells  {e / (time.time() - t0):.0f} cells/s", flush=True)

np.save(f"{out}/n_tokens.npy", ntok)
for l in a.layers:
    np.save(f"{out}/tok_L{l}.npy", tok[l][:nt])
np.save(f"{out}/tok_cell.npy", np.concatenate(tok_cell))
np.save(f"{out}/tok_gene.npy", np.concatenate(tok_gene))
np.save(f"{out}/tok_val.npy", np.concatenate(tok_val))
print("median gene tokens per cell", np.median(ntok), "cells with 0 gene tokens", int((ntok == 0).sum()),
      "DONE", out, "tokens", nt, flush=True)
