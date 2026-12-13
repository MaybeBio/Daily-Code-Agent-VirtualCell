"""Donor-grouped cross-validation, and fold-isolated prior estimation.

Two rules this module exists to enforce:

1. Cells from one donor never appear in both train and test. Random cell splits leak donor
   identity and inflate every number downstream.
2. The recalibrated mean-shift prior is recomputed *inside* each fold from training donors
   only. A prior fitted on all donors has seen the test set, and Arm B then measures nothing.

Both are easy to get wrong silently, which is why they live behind functions rather than
in a notebook.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterator, Sequence

import numpy as np

__all__ = ["Fold", "donor_grouped_kfold", "fold_isolated_mean_shift", "check_no_donor_leak"]


@dataclass(frozen=True)
class Fold:
    index: int
    train_idx: np.ndarray
    test_idx: np.ndarray
    train_donors: tuple
    test_donors: tuple


def donor_grouped_kfold(
    donors: Sequence, *, k: int = 5, seed: int = 20261208
) -> Iterator[Fold]:
    """Yield K folds, splitting on unique donor so no donor spans train and test.

    `donors` is one donor label per cell (or per pseudobulk row), in data order.
    Donors are shuffled once with a fixed seed and dealt round-robin into folds, which keeps
    fold sizes close even when donors contribute very different cell counts.
    """
    donors = np.asarray(donors)
    unique = np.unique(donors)
    if unique.size < k:
        raise ValueError(
            f"{unique.size} donors cannot make {k} folds. "
            "Reduce k, or drop this cell type per the preregistration's donor threshold."
        )
    rng = np.random.default_rng(seed)
    shuffled = rng.permutation(unique)
    assignment = {d: i % k for i, d in enumerate(shuffled)}
    fold_of_cell = np.array([assignment[d] for d in donors])

    for f in range(k):
        test_mask = fold_of_cell == f
        test_idx = np.flatnonzero(test_mask)
        train_idx = np.flatnonzero(~test_mask)
        yield Fold(
            index=f,
            train_idx=train_idx,
            test_idx=test_idx,
            train_donors=tuple(np.unique(donors[train_idx]).tolist()),
            test_donors=tuple(np.unique(donors[test_idx]).tolist()),
        )


def fold_isolated_mean_shift(
    perturbed: np.ndarray, control: np.ndarray, train_idx: np.ndarray
) -> np.ndarray:
    """Recompute the dataset-wide mean shift from training rows only.

    This is the African-cohort equivalent of the shipped `mean_delta_global.json`: the average
    change in each gene across all perturbations in the training split. Arms B, B0 and C use it
    in place of the shipped prior.

    `perturbed` and `control` are (n_rows, n_genes) matrices of matched post- and
    pre-perturbation expression. Returns a length-n_genes vector.
    """
    perturbed = np.asarray(perturbed, dtype=float)
    control = np.asarray(control, dtype=float)
    if perturbed.shape != control.shape:
        raise ValueError(f"shape mismatch: {perturbed.shape} vs {control.shape}")
    if train_idx.size == 0:
        raise ValueError("empty training split")
    return (perturbed[train_idx] - control[train_idx]).mean(axis=0)


def check_no_donor_leak(fold: Fold) -> None:
    """Raise if any donor appears in both halves of a fold. Call it in every training loop."""
    overlap = set(fold.train_donors) & set(fold.test_donors)
    if overlap:
        raise AssertionError(
            f"donor leak in fold {fold.index}: {sorted(overlap)[:5]}"
            f"{' and more' if len(overlap) > 5 else ''}"
        )
