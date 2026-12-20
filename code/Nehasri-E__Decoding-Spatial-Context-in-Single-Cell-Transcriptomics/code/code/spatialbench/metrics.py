"""Neighbourhood composition vectors and divergence metrics.

Definitions (stated exactly as they should appear in the report)
----------------------------------------------------------------
For index observation i with neighbour set N_k(i) and label matrix L (n x C,
one-hot or soft composition):

    P_i = (1/k) * sum_{j in N_k^spatial(i)}   L_j      (ground truth)
    Q_i = (1/k) * sum_{j in N_k^embedding(i)} L_j      (inferred)

    JS(P, Q) = 1/2 KL(P || M) + 1/2 KL(Q || M),  M = (P + Q)/2,  log base 2
               -> bounded in [0, 1]; we report the divergence, not its sqrt.
    KL(P || Q) = sum_c P_c log2(P_c / Q_c), computed on epsilon-smoothed
               vectors  P' = (P + eps)/(1 + C*eps), same for Q; eps = 1e-6.
               Direction: truth P relative to prediction Q.
"""
from __future__ import annotations

import numpy as np

EPS = 1e-6


def neighbor_props(nbr_idx: np.ndarray, label_matrix: np.ndarray) -> np.ndarray:
    """(n_query, k) neighbour indices + (n_pool, C) labels -> (n_query, C) proportions."""
    return label_matrix[nbr_idx].mean(axis=1)


def _xlogy2(x, y):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(x > 0, x * np.log2(x / y), 0.0)
    return r


def js_divergence(P: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """Row-wise Jensen-Shannon divergence, base 2, in [0, 1]. No smoothing needed."""
    M = 0.5 * (P + Q)
    return 0.5 * _xlogy2(P, M).sum(1) + 0.5 * _xlogy2(Q, M).sum(1)


def kl_divergence(P: np.ndarray, Q: np.ndarray, eps: float = EPS) -> np.ndarray:
    """Row-wise KL(P || Q), base 2, with additive epsilon smoothing."""
    C = P.shape[1]
    Ps = (P + eps) / (1 + C * eps)
    Qs = (Q + eps) / (1 + C * eps)
    return (Ps * np.log2(Ps / Qs)).sum(1)


def bootstrap_ci(x: np.ndarray, stat=np.mean, n_boot: int = 1000, alpha: float = 0.05, seed: int = 0):
    """Percentile bootstrap CI over index observations."""
    rng = np.random.default_rng(seed)
    x = np.asarray(x)
    b = np.array([stat(x[rng.integers(0, len(x), len(x))]) for _ in range(n_boot)])
    return float(np.quantile(b, alpha / 2)), float(np.quantile(b, 1 - alpha / 2))
