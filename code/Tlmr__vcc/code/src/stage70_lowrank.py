"""Low-rank denoising of the pseudobulk profile, scored on the stage69 mse proxy.

Each target's ensemble profile is projected onto the top-r right singular
vectors of the whole ensemble (all ~18.8k perturbations, the held-out line
excluded from the ensemble itself), and blended back:

    x' = (1 - lam) x + lam * V_r V_r^T x

The programme-level part of a response is what transfers across lines (Stage
30: rank 32-64 operators transfer, full rank does not); the remainder of a
single target's profile is mostly screen noise. pds is cosine and may lose the
target-specific part; the mse member may gain.

    python -m src.stage70_lowrank TRUTH ENSEMBLE r:lam ...
"""
import sys
import numpy as np
from pathlib import Path
from sklearn.utils.extmath import randomized_svd
from src.stage57_h1_bench import pool, pds
from src.stage69_target_amp import bench

PROC = Path("data/proc")


def main(truth, ens, arms):
    P, G, L = pool(ens)
    X = np.nan_to_num(L).astype(np.float32)
    rmax = max(int(a.split(":")[0]) for a in arms)
    _, _, Vt = randomized_svd(X, rmax, n_iter=4, random_state=0)
    tP = set(pool(truth)[0])
    rows = np.array([i for i, p in enumerate(P) if p in tP])
    Xs = X[rows]
    import src.stage57_h1_bench as sb
    names = []
    for a in arms:
        r, lam = int(a.split(":")[0]), float(a.split(":")[1])
        V = Vt[:r]
        Y = (1 - lam) * Xs + lam * (Xs @ V.T) @ V
        nm = f"{ens}_lr{r}_{lam:g}"
        sb._cache[nm] = (P[rows], G, Y)
        names.append(nm)
    sb._cache[ens + "_sub"] = (P[rows], G, Xs)
    bench(truth, [ens + "_sub"] + names)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
