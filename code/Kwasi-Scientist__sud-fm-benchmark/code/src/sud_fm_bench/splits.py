"""Leakage-free donor-level StratifiedGroupKFold, naive ablation, and permutations (T4)."""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np


@dataclass(frozen=True)
class FoldSplit:
    fold: int
    train_idx: np.ndarray
    test_idx: np.ndarray
    train_donors: frozenset[str]
    test_donors: frozenset[str]


def validate_donor_uniqueness(adata: ad.AnnData) -> None:
    """Assert each donor_id maps to exactly one (cohort_id, substance, condition)."""
    raise NotImplementedError("Implemented in Ticket T4 (splits).")


def build_donor_cv_splits(
    adata: ad.AnnData,
    n_splits: int = 5,
    small_cohort_threshold: int = 15,
    small_cohort_folds: int = 4,
    seed: int = 42,
) -> list[FoldSplit]:
    """Build strict StratifiedGroupKFold splits grouped by donor_id with zero donor overlap."""
    raise NotImplementedError("Implemented in Ticket T4 (splits).")


def build_naive_nucleus_cv_splits(
    adata: ad.AnnData,
    n_splits: int = 5,
    seed: int = 42,
) -> list[FoldSplit]:
    """Build naive nucleus-level StratifiedKFold splits solely for Δ_leak ablation."""
    raise NotImplementedError("Implemented in Ticket T4 (splits).")


def generate_donor_label_permutations(
    donor_labels: dict[str, int],
    n_permutations: int = 200,
    seed: int = 42,
) -> list[dict[str, int]]:
    """Generate donor-level label permutations preserving class counts."""
    raise NotImplementedError("Implemented in Ticket T4 (splits).")


def exact_permutation_pvalue(n_extreme: int, n_permutations: int) -> float:
    """Phipson & Smyth (2010, PMID:21044043) exact Monte Carlo p-value: (b + 1) / (B + 1)."""
    raise NotImplementedError("Implemented in Ticket T4 (splits).")
