"""Turn every predictor that was closed on a proxy into a profile pool, so the
protocol can score it the way the leaderboard does.

Each of these was rejected on a correlation or a sign accuracy and never put in
front of cell-eval2:

    modules   the K562 response projected through a rank-100 basis and back
    ccle      covariation across 1,673 CCLE lines, the natural-variation route
    hct116    the genome-wide Orion screen used as the donor on its own
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path

PROC = Path("data/proc")
which = sys.argv[1] if len(sys.argv) > 1 else "modules"

z = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
perts = z["perts"].astype(str)
genes = z["genes"].astype(str)
L = z["logfc"].astype(np.float32)

if which == "modules":
    X = L - L.mean(0)
    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    k = 100
    out = (X @ Vt[:k].T) @ Vt[:k] + L.mean(0)
    print(f"modules: rank {k} carries {100*(S[:k]**2).sum()/(S**2).sum():.1f}% of the variance")
    np.savez(PROC / "bulk_profiles_modules.npz", perts=perts, genes=genes,
             logfc=out.astype(np.float32))

elif which == "ccle":
    ex = pd.read_csv("data/raw/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
    ex.columns = [c.split(" (")[0] for c in ex.columns]
    ex = ex.loc[:, ~ex.columns.duplicated()]
    shared = [g for g in ex.columns if g in set(genes)]
    E = ex[shared].to_numpy(dtype=np.float32)
    E = E - E.mean(0)
    E = E / (E.std(0) + 1e-9)
    n = len(E)
    gi = {g: i for i, g in enumerate(shared)}
    keep = [p for p in perts if p in gi]
    out = np.zeros((len(keep), len(shared)), np.float32)
    for i, p in enumerate(keep):
        out[i] = -(E[:, gi[p]] @ E) / n          # knocking g down lowers what tracks g
    print(f"ccle: {n} lines, {len(keep)} targets, {len(shared)} genes")
    np.savez(PROC / "bulk_profiles_ccle.npz", perts=np.array(keep),
             genes=np.array(shared), logfc=out)

print("wrote", which)
