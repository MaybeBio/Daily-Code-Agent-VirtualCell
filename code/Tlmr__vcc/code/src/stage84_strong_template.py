"""Shared template in the pseudobulk of the strongest targets only.

stage82 put the (covariance-mapped) shared axis into every target's pseudobulk:
pds collapsed, because on a non-essential panel the shared part dominates every
truth. The mse member is a ratio of sums dominated by the strongest targets,
whose own signal keeps them separable. This adds gamma * beta_p * c_X only to
targets whose predicted norm is in the top FRAC of the panel.

    python -m src.stage84_strong_template OUT BASE TARGET GAMMA FRAC SCREENS DONORS [--no-map]
"""
import sys
import numpy as np
from pathlib import Path
from src.stage82_template_pool import shared_axis
from src.stage81_cov_map import controls, lognorm, cov, mpow

PROC = Path("data/proc")
a = [x for x in sys.argv[1:] if not x.startswith("--")]
out, base, target, gamma, frac = a[0], a[1], a[2], float(a[3]), float(a[4])
screens, donors = a[5].split(","), a[6].split(",")
d = np.load(PROC / f"bulk_profiles_{base}.npz", allow_pickle=True)
P, G = d["perts"].astype(str), d["genes"].astype(str)
keep = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
for t in ("h1", "jurkat", "hepg2"):
    keep |= set(np.load(PROC / f"bulk_profiles_{t}.npz", allow_pickle=True)["perts"].astype(str))
rows = np.array([i for i, p in enumerate(P) if p in keep])
L = np.nan_to_num(d["logfc"][rows]).astype(np.float64)
c, loads = shared_axis(screens, G)
beta = np.array([loads.get(p, 1.0) for p in P[rows]])
cX = c.copy()
if "--no-map" not in sys.argv:
    tsym, tX, tlib = controls(target)
    ds = [controls(x) for x in donors]
    tm = dict(zip(tsym, np.asarray(tX.mean(0)).ravel()))
    common = set(G) & set(tsym)
    for s, _, _ in ds:
        common &= set(s)
    genes = sorted(g for g in common if tm[g] >= 0.2)
    Ct = cov(lognorm(tsym, tX, tlib, genes))
    Cd = np.mean([cov(lognorm(s, X, lib, genes)) for s, X, lib in ds], 0)
    T = mpow(Ct, 0.5, 0) @ mpow(Cd, -0.5, 0.3 * np.trace(Cd) / len(genes))
    gi = {g: i for i, g in enumerate(G)}
    gc = np.array([gi[g] for g in genes])
    v = T @ c[gc]
    cX[gc] = v * np.linalg.norm(c[gc]) / np.linalg.norm(v)
pname = {"h1": "h1", "jurkat": "jurkat", "hepg2": "hepg2"}.get(target)
panel = (set(np.load(PROC / f"bulk_profiles_{pname}.npz", allow_pickle=True)["perts"].astype(str)) if pname
         else set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0)))
n0 = np.linalg.norm(L, axis=1)
inp = np.array([p in panel for p in P[rows]])
strong = n0 >= np.quantile(n0[inp], 1 - frac)
L[strong] += gamma * np.outer(beta[strong], cX)
np.savez(PROC / f"bulk_profiles_{out}.npz", perts=P[rows], genes=G, logfc=L.astype(np.float32))
print(f"{out}: {base} + {gamma:g} beta c{'' if '--no-map' in sys.argv else '_X'} on the top {frac:.0%} targets")
