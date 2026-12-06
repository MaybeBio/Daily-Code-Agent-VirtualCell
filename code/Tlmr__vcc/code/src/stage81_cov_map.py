"""Carry a pool of perturbation profiles into a target line through its control covariance.

stage79/80 (K562, Jurkat, HepG2 essential screens, leave-one-line-out): mapping
a donor response delta_D to the target line X as

    delta_X = C_X^1/2 (C_D + lam m I)^-1/2 delta_D

(C the covariance of log-normalised control cells, m its mean eigenvalue)
raises the per-target correlation with X's measured response by 7-16 %
relative over plain transfer, using X's own covariance specifically (the
donor's own or a third line's covariance give much less), and recovers X's
response template (cos 0.61-0.84 -> 0.71-0.92). A pooled donor covariance works
as well as per-donor maps. This applies it to a whole stage57/65 pool.

Gene space: genes present in the pool, the target controls and every donor,
with at least MIN_UMI mean counts per target control cell; other genes keep
their values. Each target's norm over the mapped genes is kept, so the
pseudobulk spread is unchanged.

    python -m src.stage81_cov_map OUT POOL TARGET LAM DONOR [DONOR ...] [--min-umi 0.2] [--blend W]

TARGET / DONOR: k562 | jurkat | hepg2 | h1 | ctxA | ctxB | ctxC | path.h5ad:label_col
--blend W: output (1-W) * original + W * mapped (both at the original norm).
"""
import sys
import numpy as np
import anndata as ad
import scipy.sparse as sp
from pathlib import Path

PROC = Path("data/proc")
SOURCES = {
    "k562": ("data/raw/replogle2022/K562_essential_raw_singlecell_01.h5ad", "gene", "gene_name"),
    "jurkat": ("data/raw/scperturb/NadigOConner2024_jurkat.h5ad", "gene", None),
    "hepg2": ("data/raw/scperturb/NadigOConner2024_hepg2.h5ad", "gene", None),
    "h1": ("data/raw/vcc2025/adata_Training.h5ad", "target_gene", None),
    "ctxA": ("data/raw/context_A.h5ad", "target_gene", None),
    "ctxB": ("data/raw/context_B.h5ad", "target_gene", None),
    "ctxC": ("data/raw/context_C.h5ad", "target_gene", None),
    "ctxD": ("data/raw/final/context_D.h5ad", "target_gene", None),   # final phase
    "ctxE": ("data/raw/final/context_E.h5ad", "target_gene", None),
    "ctxF": ("data/raw/final/context_F.h5ad", "target_gene", None),
}
CTRL = {"non-targeting", "control"}


def controls(src, n_max=6000, seed=0):
    if src in SOURCES:
        f, col, vc = SOURCES[src]
    else:
        f, col = src.split(":"); vc = None
    a = ad.read_h5ad(f, backed="r")
    lab = a.obs[col].astype(str).values
    idx = np.flatnonzero(np.isin(lab, list(CTRL)))
    if len(idx) > n_max:
        idx = np.sort(np.random.default_rng(seed).choice(idx, n_max, replace=False))
    X = sp.csr_matrix(a.X[idx]).astype(np.float64)
    sym = np.asarray(a.var[vc] if vc else a.var_names).astype(str)
    lib = np.asarray(X.sum(1)).ravel()
    return sym, X, lib


def lognorm(sym, X, lib, genes):
    pos = {g: i for i, g in enumerate(sym)}
    cols = np.array([pos[g] for g in genes])
    return np.log1p(1e4 * X[:, cols].toarray() / np.maximum(lib, 1)[:, None])


def cov(Z, shrink=0.1):
    C = np.cov(Z, rowvar=False)
    return (1 - shrink) * C + shrink * np.diag(np.diag(C))


def mpow(C, p, lam):
    w, V = np.linalg.eigh(C)
    w = np.maximum(w, 0) + lam
    return (V * w ** p) @ V.T


def cov_map(pool_P, pool_G, L, target, donors, lam, min_umi=0.2, rows=None):
    """Return the mapped profile matrix (same shape as L) and the mapped gene count."""
    tsym, tX, tlib = controls(target)
    dsets = [controls(d) for d in donors]
    tmean = dict(zip(tsym, np.asarray(tX.mean(0)).ravel()))
    common = set(pool_G) & set(tsym)
    for s, _, _ in dsets:
        common &= set(s)
    genes = sorted(g for g in common if tmean[g] >= min_umi)
    Ct = cov(lognorm(tsym, tX, tlib, genes))
    Cd = np.mean([cov(lognorm(s, X, lib, genes)) for s, X, lib in dsets], 0)
    m = np.trace(Cd) / len(genes)
    T = mpow(Ct, 0.5, 0) @ mpow(Cd, -0.5, lam * m)
    gi = {g: i for i, g in enumerate(pool_G)}
    gc = np.array([gi[g] for g in genes])
    out = L.copy()
    rr = np.arange(len(L)) if rows is None else rows
    sub = np.nan_to_num(L[np.ix_(rr, gc)]).astype(np.float64)
    mapped = sub @ T.T
    n0 = np.linalg.norm(sub, axis=1)
    mapped *= (n0 / np.maximum(np.linalg.norm(mapped, axis=1), 1e-12))[:, None]
    out[np.ix_(rr, gc)] = mapped
    return out, len(genes)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = {sys.argv[i]: sys.argv[i + 1] for i in range(len(sys.argv) - 1) if sys.argv[i].startswith("--")}
    out_name, pool, target, lam, donors = args[0], args[1], args[2], float(args[3]), args[4:]
    blend = float(opt.get("--blend", 1.0))
    d = np.load(PROC / f"bulk_profiles_{pool}.npz", allow_pickle=True)
    P, G = d["perts"].astype(str), d["genes"].astype(str)
    L = d["logfc"]
    # map only the rows a challenge/harness panel can use: the 300 challenge targets plus any
    # target the truth lines carry would need the full matrix; keep it to pool rows with signal
    keep = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
    keep |= set(np.loadtxt("data/raw/final/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
    for t in ("h1", "jurkat", "hepg2"):
        try:
            keep |= set(np.load(PROC / f"bulk_profiles_{t}.npz", allow_pickle=True)["perts"].astype(str))
        except FileNotFoundError:
            pass
    rows = np.array([i for i, p in enumerate(P) if p in keep])
    Lk = np.nan_to_num(L[rows]).astype(np.float32)
    M, n = cov_map(P[rows], G, Lk, target, donors, lam, float(opt.get("--min-umi", 0.2)))
    if blend < 1.0:
        M = (1 - blend) * Lk + blend * M
        nrm = np.linalg.norm(Lk, axis=1) / np.maximum(np.linalg.norm(M, axis=1), 1e-12)
        M *= nrm[:, None]
    np.savez(PROC / f"bulk_profiles_{out_name}.npz", perts=P[rows], genes=G, logfc=M.astype(np.float32))
    print(f"{out_name}: {pool} mapped into {target}'s control covariance (donors {'+'.join(donors)}, "
          f"lam {lam:g}, blend {blend:g}) on {n} genes; {len(rows)} targets kept")
