"""Perspective: our predictions are far too generic.

Measured on the same panel: two different targets' predicted significant sets
overlap each other at Jaccard 0.426, while the reference's sets overlap each
other at 0.076. We are calling largely the same 1,178 genes whatever the
target, against a reference that calls ~66 target-specific ones. That alone
caps `fid`, `jac` and `pds`, because every per-target comparison is dominated
by a component shared with all the competitors.

Two ways to strip it, both trivial:

    centred   subtract the mean profile over all targets
    zscored   subtract the mean and divide by the spread, per gene, so what is
              predicted is how unusual this gene's response is for THIS target
"""
import sys
import numpy as np
from pathlib import Path

PROC = Path("data/proc")
src = sys.argv[1] if len(sys.argv) > 1 else "gwps_plus"
z = np.load(PROC / f"bulk_profiles_{src}.npz", allow_pickle=True)
L = z["logfc"].astype(np.float32)
perts, genes = z["perts"], z["genes"]
print(f"{src}: {L.shape[0]} targets x {L.shape[1]} genes")

mu = L.mean(0)
sd = L.std(0) + 1e-6
for name, out in (("centred", L - mu), ("zscored", (L - mu) / sd)):
    # keep the overall amplitude comparable to the source, so this is a change
    # of shape and not a change of scale
    out = out * (np.abs(L).mean() / max(np.abs(out).mean(), 1e-9))
    np.savez(PROC / f"bulk_profiles_{src}_{name}.npz", perts=perts, genes=genes,
             logfc=out.astype(np.float32))
    cs = float(np.abs(np.corrcoef(out[:200])[np.triu_indices(200, 1)]).mean())
    print(f"  {name:8s}: mean |correlation| between two targets' profiles {cs:.3f}, "
          f"RMS {np.sqrt((out**2).mean()):.4f}")
cs0 = float(np.abs(np.corrcoef(L[:200])[np.triu_indices(200, 1)]).mean())
print(f"  {'source':8s}: mean |correlation| between two targets' profiles {cs0:.3f}")
