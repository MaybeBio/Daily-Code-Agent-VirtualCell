"""Canonical dual-axis gene modules and non-parametric / Ridge statistical primitives."""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata

A15 = [
    "CSTB", "CTSD", "CD63", "CTSB", "BRI3", "LGALS1", "GAPDH", "ASAH1",
    "S100A11", "TMSB10", "CTSS", "IFITM3", "CD68", "PLD3", "FCGR3A",
]
B5 = ["APOC1", "APOE", "SPP1", "GPNMB", "LGALS3"]
MHCII6 = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]
PROGRAM_EXCLUDE = set(A15 + B5 + MHCII6)


def cosine_sim(u: np.ndarray, v: np.ndarray) -> float:
    """Cosine similarity between two vectors."""
    nu, nv = float(np.linalg.norm(u)), float(np.linalg.norm(v))
    if nu <= 1e-12 or nv <= 1e-12:
        return float("nan")
    return float(np.dot(u, v) / (nu * nv))


def partial_spearman_multi(x: np.ndarray, y: np.ndarray, covs: list[np.ndarray]) -> float:
    """Rank-based partial correlation adjusting for one or more continuous covariates."""
    rx = rankdata(x).astype(np.float64)
    ry = rankdata(y).astype(np.float64)
    Z = np.column_stack([np.ones(len(rx))] + [rankdata(c).astype(np.float64) for c in covs])
    bx, *_ = np.linalg.lstsq(Z, rx, rcond=None)
    by, *_ = np.linalg.lstsq(Z, ry, rcond=None)
    ex = rx - Z @ bx
    ey = ry - Z @ by
    denom = float(np.sqrt(np.sum(ex * ex) * np.sum(ey * ey)))
    return float(np.sum(ex * ey) / denom) if denom > 1e-12 else float("nan")


def partial_spearman_two_cov(x: np.ndarray, y: np.ndarray, c1: np.ndarray, c2: np.ndarray) -> float:
    """Rank-based partial correlation controlling covariates c1 and c2."""
    return partial_spearman_multi(x, y, [c1, c2])


def benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg false discovery rate adjustment."""
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    bh = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(n)
    res[order] = np.clip(bh, 0.0, 1.0)
    out[ok] = res
    return out


def fit_fast_ridge_dual(
    Xtr: np.ndarray,
    y1: np.ndarray,
    y2: np.ndarray,
    alphas: tuple[float, ...] = (10.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0),
) -> tuple[np.ndarray, np.ndarray]:
    """Closed-form GCV Ridge regression supporting both primal (d <= n) and dual (d > n) regimes."""
    n, d = Xtr.shape
    if d <= n:
        G = Xtr.T @ Xtr
        evals, evecs = np.linalg.eigh(G)
        evals = np.maximum(evals, 0.0)
        z1 = evecs.T @ (Xtr.T @ y1)
        z2 = evecs.T @ (Xtr.T @ y2)
        best_w1, best_g1 = None, np.inf
        best_w2, best_g2 = None, np.inf
        for a in alphas:
            inv = 1.0 / (evals + a)
            denom = max(1.0 - float(np.sum(evals * inv)) / n, 1e-4) ** 2
            w1 = evecs @ (z1 * inv)
            g1 = float(np.mean((y1 - Xtr @ w1) ** 2) / denom)
            if g1 < best_g1:
                best_g1, best_w1 = g1, w1
            w2 = evecs @ (z2 * inv)
            g2 = float(np.mean((y2 - Xtr @ w2) ** 2) / denom)
            if g2 < best_g2:
                best_g2, best_w2 = g2, w2
        return best_w1, best_w2
    K = Xtr @ Xtr.T
    evals, U = np.linalg.eigh(K)
    evals = np.maximum(evals, 0.0)
    uy1, uy2 = U.T @ y1, U.T @ y2
    best_c1, best_g1 = None, np.inf
    best_c2, best_g2 = None, np.inf
    for a in alphas:
        inv = 1.0 / (evals + a)
        denom = max(1.0 - float(np.sum(evals * inv)) / n, 1e-4) ** 2
        g1 = float(np.mean((y1 - U @ (evals * inv * uy1)) ** 2) / denom)
        if g1 < best_g1:
            best_g1, best_c1 = g1, U @ (inv * uy1)
        g2 = float(np.mean((y2 - U @ (evals * inv * uy2)) ** 2) / denom)
        if g2 < best_g2:
            best_g2, best_c2 = g2, U @ (inv * uy2)
    return Xtr.T @ best_c1, Xtr.T @ best_c2
