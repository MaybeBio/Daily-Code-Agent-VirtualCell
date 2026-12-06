"""Mix two profile pools gene-wise: (1 - alpha) * A + alpha * B, on A's targets and genes.

Used to put part of the generic response back into the centred ensemble: the
scorer's DE members are scaled against an oracle generic-response baseline,
and centring removes every screen's mean effect, which is our only estimate
of a line's generic response. B's missing entries fall back to A.

    python -m src.stage61_mix OUT A B ALPHA
"""
import sys
import numpy as np
from pathlib import Path

PROC = Path("data/proc")
out, a, b, alpha = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
A = np.load(PROC / f"bulk_profiles_{a}.npz", allow_pickle=True)
B = np.load(PROC / f"bulk_profiles_{b}.npz", allow_pickle=True)
PA, GA, LA = A["perts"].astype(str), A["genes"].astype(str), A["logfc"].astype(np.float64)
PB, GB, LB = B["perts"].astype(str), B["genes"].astype(str), B["logfc"].astype(np.float64)
pi = {p: i for i, p in enumerate(PB)}
gi = {g: i for i, g in enumerate(GB)}
r = np.array([pi.get(p, -1) for p in PA])
c = np.array([gi.get(g, -1) for g in GA])
X = np.full_like(LA, np.nan)
rr, cc = np.where(r >= 0)[0], np.where(c >= 0)[0]
X[np.ix_(rr, cc)] = LB[np.ix_(r[rr], c[cc])]
X = np.where(np.isfinite(X), X, LA)
M = (1 - alpha) * np.nan_to_num(LA) + alpha * np.nan_to_num(X)
np.savez(PROC / f"bulk_profiles_{out}.npz", perts=PA, genes=GA, logfc=M.astype(np.float32))
print(f"{out}: (1-{alpha}) {a} + {alpha} {b}, {len(PA)} x {len(GA)}")
