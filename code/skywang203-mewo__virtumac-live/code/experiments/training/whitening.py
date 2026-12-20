"""M0-anchored robust scaling and regularized ZCA sphering.

All statistics are fitted on the unactivated control group (``M0``) of the same
timepoint only, so no M1 / M2 / BLK label ever leaks into the transform.
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np


def fit_m0_sphering(X: np.ndarray, m0_mask: np.ndarray, reg: float = 0.1) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    """Fit robust median/MAD scaling + regularized ZCA on M0 and return explicit parameters.

    Returns ``(Z_white, {"med", "scale", "W"})`` where ``Z_white`` is float32 and
    clipped to ``[-10, 10]`` after both the scaling and the sphering step.
    """
    X = np.asarray(X, dtype=np.float64)
    m0_mask = np.asarray(m0_mask, dtype=bool)
    X_m0 = X[m0_mask]
    med = np.median(X_m0, axis=0)
    mad = 1.4826 * np.median(np.abs(X_m0 - med), axis=0)
    std_fb = np.std(X_m0, axis=0) + 1e-6
    scale = np.where(mad < 1e-6, std_fb, mad)

    Z = np.clip((X - med) / scale, -10.0, 10.0)
    Z_m0 = Z[m0_mask]
    cov = np.cov(Z_m0, rowvar=False)
    cov = 0.5 * (cov + cov.T)
    eigvals, eigvecs = np.linalg.eigh(cov)
    eigvals = np.maximum(eigvals, 0.0)
    W = eigvecs @ np.diag(1.0 / np.sqrt(eigvals + reg)) @ eigvecs.T
    Z_white = np.clip(Z @ W, -10.0, 10.0).astype(np.float32)
    return Z_white, {
        "med": med.astype(np.float32),
        "scale": scale.astype(np.float32),
        "W": W.astype(np.float32),
    }


def m0_mad_sphering(
    X: np.ndarray,
    m0_mask: np.ndarray,
    apply_sphering: bool = True,
    reg: float = 0.1,
) -> np.ndarray:
    """M0-anchored robust scaling with optional ZCA sphering (used by the benchmark).

    Low-dimensional feature sets (<= 15 dims, e.g. handcrafted morphology) skip
    sphering automatically, matching the upstream benchmark protocol.
    """
    X = np.asarray(X, dtype=np.float64)
    m0_mask = np.asarray(m0_mask, dtype=bool)
    X_m0 = X[m0_mask]
    med = np.median(X_m0, axis=0)
    mad = 1.4826 * np.median(np.abs(X_m0 - med), axis=0)
    std_fb = np.std(X_m0, axis=0) + 1e-6
    scale = np.where(mad < 1e-6, std_fb, mad)

    Z = np.clip((X - med) / scale, -10.0, 10.0)
    if apply_sphering and X.shape[1] > 15:
        Z_m0 = Z[m0_mask]
        cov = np.cov(Z_m0, rowvar=False)
        cov = 0.5 * (cov + cov.T)
        eigvals, eigvecs = np.linalg.eigh(cov)
        eigvals = np.maximum(eigvals, 0.0)
        W = eigvecs @ np.diag(1.0 / np.sqrt(eigvals + reg)) @ eigvecs.T
        Z = np.clip(Z @ W, -10.0, 10.0)
    return Z.astype(np.float32)
