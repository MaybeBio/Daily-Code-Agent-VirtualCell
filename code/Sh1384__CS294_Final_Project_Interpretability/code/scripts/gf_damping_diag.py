"""Diagnostic (Geneformer follow-up): how much of a vector added at block `layer` survives to later layers?

For held-out resting cells, add alpha * g * u at block `layer` (positions all / cls / genes) and compare steered vs
unsteered residuals at later blocks:
  rel_norm   ||delta_l|| / (alpha * g)                       (1.0 = injected norm preserved)
  cos_inj    cos(delta_l, u)                                  (does the injected direction persist?)
  cos_axis   cos(delta_l, that layer's resting->activated diff-of-means axis of the <cls> state, TRAIN cells)
  axis_shift (delta_l . axis_l) / gap_l                       (1.0 = moved the full natural gap at that layer)
for the <cls> position and for the mean over gene tokens. Layer 17 <cls> = the cell embedding that is read out.
"""
import argparse
import json

import numpy as np
import pandas as pd
import torch

from scsteer.common import iter_batches, load_dataset
from scsteer.dictionaries import Dictionary
from scsteer.models import add_vector, load_model

p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_geneformer")
p.add_argument("--dataset", default="tcell")
p.add_argument("--model", default="geneformer")
p.add_argument("--layer", type=int, default=5)
p.add_argument("--alphas", type=float, nargs="+", default=[1, 4, 12])
p.add_argument("--n", type=int, default=256)
p.add_argument("--max_len", type=int, default=2048)
p.add_argument("--bs", type=int, default=32)
p.add_argument("--root", default="results")
a = p.parse_args()

src = f"{a.root}/acts/{a.run}"
ddir = f"{a.root}/dicts/{a.run}/L{a.layer}_token"
meta = pd.read_parquet(f"{src}/meta.parquet")
tr, y = (meta["split"] == "train").values, meta["y"].values
dm = Dictionary.from_state(torch.load(f"{ddir}/diffmeans.pt", weights_only=False))
rnd = Dictionary.from_state(torch.load(f"{ddir}/random.pt", weights_only=False))
g = dm.meta["norm"]
dirs = {"diffmeans": dm.directions[0], "random:0": rnd.directions[0]}
m = load_model(a.model, device="cuda")
caps = [l for l in (5, 8, 11, 14, 17) if l >= a.layer and l < m.n_layers]
axis, gap = {}, {}
for l in caps:
    C = np.load(f"{src}/cls_L{l}.npy")
    d = C[tr & (y == 1)].mean(0) - C[tr & (y == 0)].mean(0)
    gap[l] = float(np.linalg.norm(d))
    axis[l] = torch.as_tensor(d / gap[l], device="cuda")
print(f"layer {a.layer}: token diff-of-means gap g={g:.3f}; <cls> gaps per layer {gap}", flush=True)

rng = np.random.default_rng(0)
idx = meta.index[(meta["split"] == "val") & (meta["y"] == 0)].values
rws = np.sort(rng.choice(idx, min(a.n, len(idx)), replace=False))
ad = load_dataset(a.dataset)
genes = list(ad.var_names)
X = ad.X[meta.loc[rws, "adata_idx"].values].tocsr()

acc = {}
base_norm = {"cls": [], "gene": []}
for s, e in iter_batches(len(rws), a.bs):
    batch = m.tokenize(X[s:e], genes, max_len=a.max_len, seed=0, cell_offset=int(rws[s]))
    gm = ~batch["padding_mask"]
    gm[:, 0] = False
    if getattr(m, "eos_id", None) is not None:
        gm = gm & (batch["gene_ids"] != m.eos_id)
    w = (gm.float() / gm.sum(1, keepdim=True).clamp(min=1))[..., None]
    b = {l: h.float() for l, h in m.forward(batch, capture_layers=caps, return_expr=False, amp=True)["acts"].items()}
    base_norm["cls"].append(b[a.layer][:, 0].norm(dim=-1).cpu().numpy())
    base_norm["gene"].append(((b[a.layer].norm(dim=-1)[..., None] * w).sum(1)).squeeze(-1).cpu().numpy())
    for pos in ("all", "cls", "genes"):
        for dn, u in dirs.items():
            ut = torch.as_tensor(u, device="cuda").float()
            for al in a.alphas:
                o = m.forward(batch, capture_layers=caps, steer={a.layer: add_vector(u, al * g, positions=pos)},
                              return_expr=False, amp=True)["acts"]
                for l in caps:
                    dl = o[l].float() - b[l]
                    for where, v in (("cls", dl[:, 0]), ("gene_mean", (dl * w).sum(1))):
                        n_ = v.norm(dim=-1).clamp(min=1e-9)
                        r = dict(rel_norm=n_ / (al * g), cos_inj=(v @ ut) / n_, cos_axis=(v @ axis[l]) / n_,
                                 axis_shift=(v @ axis[l]) / gap[l])
                        for k, t in r.items():
                            acc.setdefault((pos, dn, al, l, where, k), []).append(t.cpu().numpy())
rows = [dict(positions=k[0], direction=k[1], alpha=k[2], layer=k[3], where=k[4], metric=k[5],
             value=float(np.concatenate(v).mean())) for k, v in acc.items()]
df = pd.DataFrame(rows)
out = f"{a.root}/report/{a.run}_damping_L{a.layer}.csv"
df.to_csv(out, index=False)
print("n cells", len(rws), "| mean ||h|| at steered layer: cls %.2f, gene tokens %.2f | injected norm = alpha * %.3f"
      % (np.concatenate(base_norm["cls"]).mean(), np.concatenate(base_norm["gene"]).mean(), g), flush=True)
pd.set_option("display.width", 250)
for where in ("cls", "gene_mean"):
    for met in ("rel_norm", "cos_inj", "cos_axis", "axis_shift"):
        q = df[(df["where"] == where) & (df["metric"] == met)]
        print(f"\n== {where}  {met}")
        print(q.pivot_table(index=["positions", "direction", "alpha"], columns="layer", values="value").round(3).to_string(),
              flush=True)
json.dump(dict(g=g, gap=gap, n=len(rws)), open(out.replace(".csv", ".json"), "w"))
print("DONE", out, flush=True)
