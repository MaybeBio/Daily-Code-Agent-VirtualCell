"""Stage 1 (GPU): run the frozen model over a stratified subsample of a dataset and store
  - meta.parquet           obs of the extracted cells (+ adata_idx = row in the loaded AnnData, y, split)
  - cell_L<l>.npy          [cells, D] residual stream after block l, mean over gene tokens
  - cls_L<l>.npy           [cells, D] same, <cls> position
  - final_emb.npy          [cells, D] final-layer <cls> cell embedding
  - tok_L<l>.npy (fp16)    [n_tok, D] residual of randomly sampled gene tokens (train+val cells)
  - tok_cell.npy / tok_gene.npy / tok_val.npy   cell row, model gene id, input bin of each sampled token
"""
import argparse
import os
import time

import numpy as np
import torch

from scsteer.common import iter_batches, load_dataset, subsample
from scsteer.models import load_model

p = argparse.ArgumentParser()
p.add_argument("--dataset", default="tcell")
p.add_argument("--model", default="scgpt")
p.add_argument("--run", default=None)
p.add_argument("--layers", type=int, nargs="+", default=[1, 3, 5, 7, 9, 11])
p.add_argument("--n_train", type=int, default=30000)
p.add_argument("--n_val", type=int, default=6000)
p.add_argument("--n_test", type=int, default=6000)
p.add_argument("--tok_per_cell", type=int, default=64)
p.add_argument("--max_len", type=int, default=1200)
p.add_argument("--bs", type=int, default=64)
p.add_argument("--random_init", action="store_true", help="control: re-initialise all model weights")
p.add_argument("--root", default="results")
a = p.parse_args()
run = a.run or f"{a.dataset}_{a.model}"
out = f"{a.root}/acts/{run}"
os.makedirs(out, exist_ok=True)

ad = load_dataset(a.dataset)
idx = subsample(ad.obs, dict(train=a.n_train, val=a.n_val, test=a.n_test))
meta = ad.obs.iloc[idx].copy()
meta["adata_idx"] = idx
meta["obs_name"] = ad.obs_names[idx]
for c in meta.columns:
    if meta[c].dtype.name == "category" or meta[c].dtype == object:
        meta[c] = meta[c].astype(str)
meta.reset_index(drop=True).to_parquet(f"{out}/meta.parquet")
print(meta.groupby(["split", "y"]).size(), flush=True)

m = load_model(a.model, device="cuda")
if a.random_init:
    torch.manual_seed(0)
    net = m.model if hasattr(m, "model") else m
    for mod in net.modules():
        if hasattr(mod, "reset_parameters"):
            mod.reset_parameters()
    torch.save(net.state_dict(), f"{out}/random_init_state.pt")
genes = list(ad.var_names)
X = ad.X[idx].tocsr()
N, Dm = X.shape[0], m.d_model
cell = {l: np.zeros((N, Dm), np.float32) for l in a.layers}
cls = {l: np.zeros((N, Dm), np.float32) for l in a.layers}
final = np.zeros((N, Dm), np.float32)
ntok = np.zeros(N, np.int32)
tok = {l: [] for l in a.layers}
tok_cell, tok_gene, tok_val = [], [], []
keep_tok = (meta["split"].values != "test")
g = torch.Generator(device="cpu").manual_seed(0)
t0 = time.time()
for s, e in iter_batches(N, a.bs):
    batch = m.tokenize(X[s:e], genes, max_len=a.max_len, seed=0, cell_offset=s)
    o = m.forward(batch, capture_layers=a.layers, return_expr=False, amp=True)
    pad = batch["padding_mask"].to(o["cell_emb"].device)
    gm = ~pad
    gm[:, 0] = False
    if getattr(m, "eos_id", None) is not None:  # Geneformer: also drop <eos> from pooled / sampled gene tokens
        gm = gm & (batch["gene_ids"].to(gm.device) != m.eos_id)
    if "special_mask" in batch:  # UCE: also drop chromosome marker tokens (only UCE batches carry this key)
        gm = gm & ~batch["special_mask"].to(gm.device)
    w = gm.float() / gm.sum(1, keepdim=True).clamp(min=1)
    final[s:e] = o["cell_emb"].float().cpu().numpy()
    ntok[s:e] = gm.sum(1).cpu().numpy()
    # sample tokens
    r = torch.rand(gm.shape, generator=g).to(gm.device).masked_fill(~gm, 2.0)
    k = min(a.tok_per_cell, gm.shape[1])
    ti = r.argsort(1)[:, :k]
    valid = torch.gather(gm, 1, ti)
    rows = torch.arange(e - s, device=gm.device)[:, None].expand_as(ti)
    kt = torch.from_numpy(keep_tok[s:e]).to(gm.device)[:, None] & valid
    for l in a.layers:
        h = o["acts"][l].float()
        cell[l][s:e] = (h * w[..., None]).sum(1).cpu().numpy()
        cls[l][s:e] = h[:, 0].cpu().numpy()
        tok[l].append(h[rows[kt], ti[kt]].half().cpu().numpy())
    tok_cell.append((rows[kt] + s).cpu().numpy())
    tok_gene.append(batch["gene_ids"].to(gm.device)[rows[kt], ti[kt]].cpu().numpy())
    tok_val.append(batch["values"].to(gm.device)[rows[kt], ti[kt]].float().cpu().numpy())
    if (s // a.bs) % 50 == 0:
        print(f"{e}/{N} cells  {e / (time.time() - t0):.0f} cells/s", flush=True)

np.save(f"{out}/final_emb.npy", final)
np.save(f"{out}/n_tokens.npy", ntok)
for l in a.layers:
    np.save(f"{out}/cell_L{l}.npy", cell[l])
    np.save(f"{out}/cls_L{l}.npy", cls[l])
    np.save(f"{out}/tok_L{l}.npy", np.concatenate(tok[l]))
np.save(f"{out}/tok_cell.npy", np.concatenate(tok_cell))
np.save(f"{out}/tok_gene.npy", np.concatenate(tok_gene))
np.save(f"{out}/tok_val.npy", np.concatenate(tok_val))
print("DONE", out, "tokens", sum(len(x) for x in tok_cell), flush=True)
