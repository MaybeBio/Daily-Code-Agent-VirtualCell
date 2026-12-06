"""Power-compress a profile pool: L -> sign(L) |L|^gamma, rescaled to the source's norm.

With exact-bulk emission the harnesses prefer amplitude well above matched
norm (x1.3-x1.5: fid, reach and mse rise), but HepG2 nmae falls beyond x1.3 --
the largest log fold-changes overshoot. gamma < 1 lifts the small entries
relative to the large ones at the same median per-target norm.

    python -m src.stage60_power SRC GAMMA

Writes bulk_profiles_<SRC>_g<GAMMA>.npz (median per-target norm equal to SRC's).
"""
import sys
import numpy as np
from pathlib import Path

PROC = Path("data/proc")
src, gamma = sys.argv[1], float(sys.argv[2])
d = np.load(PROC / f"bulk_profiles_{src}.npz", allow_pickle=True)
out = {k: d[k] for k in d.files}
L = np.nan_to_num(d["logfc"].astype(np.float64))
G = np.sign(L) * np.abs(L) ** gamma
n0 = np.median(np.linalg.norm(L, axis=1))
n1 = np.median(np.linalg.norm(G, axis=1))
out["logfc"] = (G * n0 / max(n1, 1e-12)).astype(np.float32)
tag = f"{src}_g{gamma:g}"
np.savez(PROC / f"bulk_profiles_{tag}.npz", **out)
print(f"{tag}: gamma {gamma}, rescaled x{n0 / n1:.3f} to {src}'s median norm")
