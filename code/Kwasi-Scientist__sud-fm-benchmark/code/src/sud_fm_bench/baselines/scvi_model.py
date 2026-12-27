"""Training-donor-only scVI (NB likelihood) + scArches query projection (implemented in T5)."""

from __future__ import annotations

import anndata as ad
import numpy as np


def fit_transform_scvi(
    adata: ad.AnnData,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    *,
    n_latent: int = 20,
    batch_key: str = "library_id",
    gene_likelihood: str = "nb",
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """Train scVI on train_idx raw counts (no disease label) and map test_idx via scArches."""
    raise NotImplementedError("Implemented in Ticket T5 (baselines.scvi_model).")
