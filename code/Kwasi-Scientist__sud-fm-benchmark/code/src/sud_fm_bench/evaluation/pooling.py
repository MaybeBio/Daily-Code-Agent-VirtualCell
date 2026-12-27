"""Donor-level pooling (l2_mean, 10% trimmed mean, attention MIL) (implemented in T7)."""

from __future__ import annotations

import numpy as np
import pandas as pd


def pool_embeddings_by_donor_cell_class(
    embeddings: np.ndarray,
    obs: pd.DataFrame,
    *,
    rule: str = "l2_mean",
    min_nuclei: int = 10,
) -> tuple[np.ndarray, pd.DataFrame]:
    """Aggregate nucleus embeddings to one vector per (donor_id, cell_class) with >= min_nuclei."""
    raise NotImplementedError("Implemented in Ticket T7 (evaluation.pooling).")
