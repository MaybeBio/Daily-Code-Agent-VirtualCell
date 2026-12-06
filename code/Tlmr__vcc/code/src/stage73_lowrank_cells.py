"""Low-rank denoising of the per-cell profile pool (the pseudobulk stays on --bulk-pool).

Stage 70 found that halving the part of each target's profile outside the
ensemble's top-r subspace raises its correlation with a held-out truth (mse
proxy -0.012) and costs pds. Since 14.7 pds and mse read the pseudobulk only,
so the per-cell pool can be denoised for the DE members alone:

    x' = (1 - lam) x + lam V_r V_r^T x   (+ lam_c * c from a stage71 pool)

    python -m src.stage73_lowrank_cells OUT BASE R LAM [COMMON_POOL LAM_C] [--match]
"""
import sys
import numpy as np
from pathlib import Path
from sklearn.utils.extmath import randomized_svd

PROC = Path("data/proc")
out, base, r, lam = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
d = np.load(PROC / f"bulk_profiles_{base}.npz", allow_pickle=True)
P, G = d["perts"], d["genes"]
X = np.nan_to_num(d["logfc"]).astype(np.float32)
_, _, Vt = randomized_svd(X, r, n_iter=4, random_state=0)
for lo in range(0, len(X), 2000):
    B = X[lo:lo + 2000]
    X[lo:lo + 2000] = (1 - lam) * B + lam * (B @ Vt.T) @ Vt
note = ""
if "--match" in sys.argv:          # restore the base's median row norm before the common term
    n0 = np.median(np.linalg.norm(np.nan_to_num(d["logfc"]), axis=1))
    X *= n0 / np.median(np.linalg.norm(X, axis=1))
    note = ", norm-matched"
    sys.argv.remove("--match")
if len(sys.argv) > 5:
    c = np.load(PROC / f"bulk_profiles_{sys.argv[5]}.npz", allow_pickle=True)
    assert (c["genes"] == G).all()
    X += float(sys.argv[6]) * c["common"][None, :]
    note = f" + {sys.argv[6]} x common of {sys.argv[5]}"
np.savez(PROC / f"bulk_profiles_{out}.npz", perts=P, genes=G, logfc=X)
print(f"{out}: {base} low-rank r {r} lam {lam}{note}; row-norm median {np.median(np.linalg.norm(X, axis=1)):.3f}")
