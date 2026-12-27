"""Training-donor-only HVG + PCA linear baseline (implemented in T5)."""

from __future__ import annotations

import anndata as ad
import numpy as np


def fit_transform_hvg_pca(
    adata: ad.AnnData,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    n_top_hvgs: int = 3000,
    n_comps: int = 50,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Select HVGs and fit PCA strictly on train_idx, then project test_idx."""
    raise NotImplementedError("Implemented in Ticket T5 (baselines.pca_linear).")
