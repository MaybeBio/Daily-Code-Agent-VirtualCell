"""Nested donor-CV classification, Δ_leak inflation, transfer, and 4-way concordance (T7)."""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np

from sud_fm_bench.config import EvaluationConfig


@dataclass(frozen=True)
class BenchmarkScore:
    auroc: float
    auprc: float
    brier: float
    nll: float
    ece_q5: float
    ci_low_auroc: float
    ci_high_auroc: float


def evaluate_representation_donor_cv(
    embeddings: np.ndarray,
    adata: ad.AnnData,
    eval_cfg: EvaluationConfig,
    *,
    cell_class: str,
    mode: str = "donor_cv",
) -> BenchmarkScore:
    """Run nested L2 logistic + temperature calibration in donor_cv or naive_cv mode."""
    raise NotImplementedError("Implemented in Ticket T7 (evaluation.classification).")
