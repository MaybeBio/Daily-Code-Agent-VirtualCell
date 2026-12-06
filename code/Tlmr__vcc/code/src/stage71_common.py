"""Add a common (all-target) response to the per-cell profile pool.

Every screen was centred (`:c`) before the ensemble, which removes the
response shared by all of a screen's targets. The DE members read each
target's cells against the context's controls gene by gene, and on the H1
truth the per-gene majority sign over targets predicts a target's sign at 0.61
against the ensemble's 0.53: the shared shift carries direction information
the centred profile cannot. This writes POOL + lam * c, c the mean over
targets of the listed screens' (uncentred) profiles, own gene included, and
reads it as a --profiles pool; the pseudobulk stays on --bulk-pool.

    python -m src.stage71_common OUT POOL LAM SCREEN [SCREEN[*W] ...] [--z]
"""
import sys
import numpy as np
from pathlib import Path
from src.stage57_h1_bench import pool

PROC = Path("data/proc")

args = [a for a in sys.argv[1:] if not a.startswith("--")]
out, base, lam, screens = args[0], args[1], float(args[2]), args[3:]
zmean = "--z" in sys.argv   # unit-sd each screen's mean before averaging, then restore the plain mean's sd
d = np.load(PROC / f"bulk_profiles_{base}.npz", allow_pickle=True)
P, G, L = d["perts"].astype(str), d["genes"].astype(str), d["logfc"].astype(np.float32)
gi = {g: i for i, g in enumerate(G)}
num = np.zeros(len(G)); den = np.zeros(len(G)); sds = []
for s in screens:
    w = 1.0
    if "*" in s:                # SCREEN*W weights a donor
        s, w = s.split("*"); w = float(w)
    sP, sG, sL = pool(s)
    mu = np.nanmean(sL, 0)
    sds.append(np.nanstd(mu))
    if zmean:
        mu = mu / np.nanstd(mu)
    ok = np.isfinite(mu)
    idx = np.array([gi.get(g, -1) for g in sG])
    m = ok & (idx >= 0)
    num[idx[m]] += w * mu[m]; den[idx[m]] += w
c = np.where(den > 0, num / np.maximum(den, 1), 0).astype(np.float32)
if zmean:
    c *= np.mean(sds)
L = np.where(np.isfinite(L), L, 0) + lam * c[None, :]
np.savez(PROC / f"bulk_profiles_{out}.npz", perts=P, genes=G, logfc=L, common=c)
print(f"{out}: {base} + {lam:g} x mean of {'+'.join(screens)}; c on {int((den>0).sum())}/{len(G)} genes, "
      f"|c| median {np.median(np.abs(c[den>0])):.4f}, row-norm median {np.median(np.linalg.norm(L,axis=1)):.3f}")
