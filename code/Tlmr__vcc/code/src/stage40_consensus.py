"""Does a consensus over independent genome-wide screens transfer better?

The lookup we submit is ONE measurement of each perturbation, in K562, and 24%
of its gene-level signs are wrong on another line. Part of that is the
measurement itself: ~100 cells per perturbation in a single screen. The part of
a response that reproduces ACROSS screens is, by construction, the part that
transfers -- so averaging independent screens should estimate it better than
any one of them.

Scored the way every other predictor in this project has been: sign accuracy on
the genes the target line's own reference calls significant.
"""
import sys
import numpy as np
import polars as pl
import anndata as ad
import scipy.sparse as sp
from pathlib import Path

PROC = Path("data/proc")
EVAL = sys.argv[1] if len(sys.argv) > 1 else "jurkat"
POOLS = sys.argv[2].split(",") if len(sys.argv) > 2 else ["gwps", "hct116"]
MINEXPR = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0   # donor-line expression of the TARGET

R = pl.read_parquet(f"data/proc/ce2/{EVAL}_run_ce2_s1.0/de_real.parquet").filter(pl.col("p_adj") < 0.05)
truth = {}
for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
    truth.setdefault(t, []).append((f, v))
A = ad.read_h5ad(f"data/proc/submission/real_{EVAL}_k100_ce2_s1.0.h5ad")
panel = A.var_names.astype(str).to_numpy()
ppos = {g: i for i, g in enumerate(panel)}

pools = {}
for p in POOLS:
    z = np.load(PROC / f"bulk_profiles_{p}.npz", allow_pickle=True)
    pi = {x: i for i, x in enumerate(z["perts"].astype(str))}
    col = np.array([ppos.get(g, -1) for g in z["genes"].astype(str)])
    pools[p] = (pi, col, z["logfc"])
    print(f"pool {p}: {len(pi)} targets, {(col >= 0).sum()} genes on the {EVAL} panel")


def profile(pool, t):
    pi, col, L = pools[pool]
    j = pi.get(t)
    if j is None:
        return None
    out = np.zeros(len(panel))
    ok = col >= 0
    out[col[ok]] = L[j][ok]
    return out


hexpr = {}
if MINEXPR > 0:
    e = np.load(PROC / "hct116_ctrl_expr.npz", allow_pickle=True)
    hexpr = {g: v for g, v in zip(e["genes"].astype(str), e["cp10k"])}
    print(f"filter: target must reach {MINEXPR} CP10k in the HCT116 control")

acc = {p: [] for p in POOLS}
acc["consensus"] = []
acc["consensus_z"] = []
n_both = 0
for t, items in truth.items():
    if MINEXPR > 0 and hexpr.get(t, 0.0) < MINEXPR:
        continue
    ps = {p: profile(p, t) for p in POOLS}
    if any(v is None for v in ps.values()):
        continue
    idx = np.array([ppos[g] for g, _ in items if g in ppos])
    real = np.array([v for g, v in items if g in ppos])
    if len(idx) < 20:
        continue
    n_both += 1
    for p in POOLS:
        m = (ps[p][idx] != 0) & (real != 0)
        if m.sum() >= 20:
            acc[p].append((np.sign(ps[p][idx][m]) == np.sign(real[m])).mean())
    mean = np.mean([ps[p] for p in POOLS], axis=0)
    zsum = np.sum([ps[p] / (ps[p].std() + 1e-9) for p in POOLS], axis=0)
    for name, pr in (("consensus", mean), ("consensus_z", zsum)):
        m = (pr[idx] != 0) & (real != 0)
        if m.sum() >= 20:
            acc[name].append((np.sign(pr[idx][m]) == np.sign(real[m])).mean())

print(f"\n{n_both} targets present in every pool")
for k, v in acc.items():
    if v:
        print(f"  {k:14s} sign accuracy {np.mean(v):.4f}   (n={len(v)})")
