"""Measure rho directly.

`pds` and `mse` are both monotone in one quantity: the correlation between the
effect we predict and the effect that happens. The audit's plan asks for it to
be measured rather than inferred, because it is cheaper than either metric and
it bounds both -- the best raw `mse` attainable at correlation rho is 1 - rho^2,
which at rho = 0.1 is 0.99 against a baseline of 0.989, i.e. zero.
"""
import sys
import numpy as np
import polars as pl
import anndata as ad
import scipy.sparse as sp
from pathlib import Path

PROC = Path("data/proc")
EVAL = sys.argv[1] if len(sys.argv) > 1 else "jurkat"
POOLS = sys.argv[2].split(",") if len(sys.argv) > 2 else ["gwps"]

R = pl.read_parquet(f"data/proc/ce2/{EVAL}_run_ce2_s1.0/de_real.parquet")
A = ad.read_h5ad(f"data/proc/submission/real_{EVAL}_k100_ce2_s1.0.h5ad")
panel = A.var_names.astype(str).to_numpy()
ppos = {g: i for i, g in enumerate(panel)}

pools = {}
for p in POOLS:
    z = np.load(PROC / f"bulk_profiles_{p}.npz", allow_pickle=True)
    pools[p] = ({x: i for i, x in enumerate(z["perts"].astype(str))},
                np.array([ppos.get(g, -1) for g in z["genes"].astype(str)]), z["logfc"])

def prof(p, t):
    pi, col, L = pools[p]
    j = pi.get(t)
    if j is None:
        return None
    out = np.zeros(len(panel))
    ok = col >= 0
    out[col[ok]] = L[j][ok]
    return out

rows = {p: [] for p in POOLS}
rows["consensus"] = []
for t, g in R.group_by("target"):
    t = t[0] if isinstance(t, tuple) else t
    d = g.select(["feature", "log2_fold_change"]).to_numpy()
    idx = np.array([ppos[f] for f in d[:, 0].astype(str) if f in ppos])
    real = np.array([v for f, v in zip(d[:, 0].astype(str), d[:, 1]) if f in ppos], dtype=float)
    ok = np.isfinite(real)
    if ok.sum() < 500:
        continue
    ps = {p: prof(p, t) for p in POOLS}
    if any(v is None for v in ps.values()):
        continue
    for p in POOLS:
        v = ps[p][idx][ok]
        if v.std() > 0:
            rows[p].append(np.corrcoef(v, real[ok])[0, 1])
    if len(POOLS) > 1:
        c = np.mean([ps[p] for p in POOLS], axis=0)[idx][ok]
        if c.std() > 0:
            rows["consensus"].append(np.corrcoef(c, real[ok])[0, 1])

print(f"{EVAL}: correlation between the predicted and the measured effect, per target")
for k, v in rows.items():
    if v:
        a = np.array(v)
        best_mse = 1 - np.median(a) ** 2
        print(f"  {k:12s} rho median {np.median(a):+.3f}  mean {a.mean():+.3f}  "
              f"(n={len(a)})  -> best attainable raw mse {best_mse:.4f}")
print("  mse baseline is 0.986-0.992 and the replicate 0.028-0.045, so raw mse must")
print("  fall below ~0.989 to score anything at all")
