"""Panel whitening of the pseudobulk: discriminate each target from the panel's other targets.

pds ranks, for each target p, the cosine of its predicted profile to the true
profile of every panel target q; only the direction of the prediction counts.
The competitors are exactly the panel's other targets, whose responses we also
predict. With M the panel's predicted profiles (n x G), this replaces each m_p by

    (M'M/n + lam I)^-1 m_p,   lam = alpha * mean eigenvalue of M'M/n,

i.e. shrinks each target along the panel's shared directions (LDA with the
predicted panel covariance). alpha -> inf is the identity; small alpha moves
towards the dual basis, which separates the predictions perfectly and amplifies
their noise. Scored with the stage69 bench (mse proxy and pds) on a truth.

    python -m src.stage76_panel_whiten TRUTH ENSEMBLE ALPHA ...
"""
import sys
import numpy as np
import src.stage57_h1_bench as sb
from src.stage69_target_amp import bench


def whiten(M, alpha):
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    ev = s ** 2 / len(M)
    lam = alpha * ev.mean()
    f = lam / (ev + lam)                       # (ev+lam)^-1 up to the common factor 1/lam
    return (U * (s * f)) @ Vt


if __name__ == "__main__":
    truth, ens, alphas = sys.argv[1], sys.argv[2], [float(a) for a in sys.argv[3:]]
    P, G, L = sb.pool(ens)
    tP = set(sb.pool(truth)[0])
    rows = np.array([i for i, p in enumerate(P) if p in tP])
    M = np.nan_to_num(L[rows]).astype(np.float64)
    names = [ens + "_sub"]
    sb._cache[ens + "_sub"] = (P[rows], G, M)
    for a in alphas:
        W = whiten(M, a)
        W *= np.median(np.linalg.norm(M, axis=1)) / np.median(np.linalg.norm(W, axis=1))
        nm = f"{ens}_pw{a:g}"
        sb._cache[nm] = (P[rows], G, W)
        names.append(nm)
    bench(truth, names)
