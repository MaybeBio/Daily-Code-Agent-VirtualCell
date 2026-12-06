"""Discrimination levers for the weaker targets' pseudobulk (after a public description).

A leaderboard entry (William, v37a) describes two prediction-side pds levers on
the weaker 80 % of targets: down-weight their bulk effect along the context's
top control-cell axes, and tilt it away from the cross-cell-type generic
response, keeping each target's energy. Both follow from 16.4 / Molina & Zhang:
the line's shared template lives in its top control PCs and every truth carries
it, so for a target whose own signal is weak those directions add similarity to
all 300 truths alike and discriminate nothing.

For the KEEP-strongest targets (by predicted norm) nothing changes; for the rest

    x' = x - a * V_k V_k' x - b * (x . g^) g^,  rescaled to |x|

V_k the top-k PCs of the context's log-normalised control cells (genes shared
with the pool, >= 0.2 UMI/cell), g^ the unit generic response (mean of the
listed screens' uncentred mean responses), on the PC genes.

    python -m src.stage83_pds_levers OUT BASE TARGET K A B KEEP SCREENS

TARGET is a stage81 control source (h1, jurkat, hepg2, ctxA, ...). Writes one
pool restricted to the challenge and harness targets.
"""
import sys
import numpy as np
from pathlib import Path
from src.stage81_cov_map import controls, lognorm
from src.stage82_template_pool import shared_axis

PROC = Path("data/proc")

out, base, target = sys.argv[1], sys.argv[2], sys.argv[3]
K, A, B, KEEP = int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
screens = sys.argv[8].split(",")
d = np.load(PROC / f"bulk_profiles_{base}.npz", allow_pickle=True)
P, G = d["perts"].astype(str), d["genes"].astype(str)
keep = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
keep |= set(np.loadtxt("data/raw/final/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
for t in ("h1", "jurkat", "hepg2"):
    keep |= set(np.load(PROC / f"bulk_profiles_{t}.npz", allow_pickle=True)["perts"].astype(str))
rows = np.array([i for i, p in enumerate(P) if p in keep])
L = np.nan_to_num(d["logfc"][rows]).astype(np.float64)

tsym, tX, tlib = controls(target)
tmean = dict(zip(tsym, np.asarray(tX.mean(0)).ravel()))
genes = sorted(g for g in set(G) & set(tsym) if tmean[g] >= 0.2)
Z = lognorm(tsym, tX, tlib, genes)
Z -= Z.mean(0)
_, _, Vt = np.linalg.svd(Z, full_matrices=False)
V = Vt[:K].T                                    # genes x K
gi = {g: i for i, g in enumerate(G)}
gc = np.array([gi[g] for g in genes])
c, _ = shared_axis(screens, G) if B > 0 else (np.zeros(len(G)), None)
gh = c[gc] / max(np.linalg.norm(c[gc]), 1e-12)

X = L[:, gc]
n0 = np.linalg.norm(L, axis=1)
Xn = X - A * (X @ V) @ V.T - B * np.outer(X @ gh, gh)
Ln = L.copy(); Ln[:, gc] = Xn
Ln *= (n0 / np.maximum(np.linalg.norm(Ln, axis=1), 1e-12))[:, None]
# strongest targets: judged within each panel separately would need the panel; use the
# norm quantile over the rows written (all are panel/harness targets)
panel_name = {"h1": "h1", "jurkat": "jurkat", "hepg2": "hepg2"}.get(target)
panel = (set(np.load(PROC / f"bulk_profiles_{panel_name}.npz", allow_pickle=True)["perts"].astype(str))
         if panel_name else set(np.loadtxt(
             "data/raw/final/pert_counts.csv" if target in ("ctxD", "ctxE", "ctxF")
             else "data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0)))
inpanel = np.array([p in panel for p in P[rows]])
thr = np.quantile(n0[inpanel], 1 - KEEP) if KEEP > 0 else np.inf
strong = n0 >= thr
Ln[strong] = L[strong]
np.savez(PROC / f"bulk_profiles_{out}.npz", perts=P[rows], genes=G, logfc=Ln.astype(np.float32))
print(f"{out}: {base}, {target} top-{K} control PCs x{A:g}, generic tilt x{B:g}, "
      f"strongest {KEEP:.0%} kept; {len(genes)} genes")
