"""Layer 5 Scientific Control Tests: null Δ_leak inflation & positive glial regulon recovery."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pytest

from sud_fm_bench.config import load_study_config
from sud_fm_bench.evaluation.classification import evaluate_representation_donor_cv

REPO_ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T7")
def test_null_donor_random_effects_expose_naive_pseudoreplication_inflation(
    synthetic_null_donor_re_adata: ad.AnnData,
) -> None:
    """Zero true disease signal + donor random effects: naive AUROC > 0.75 vs donor CV ~0.50."""
    smoke_cfg = load_study_config(REPO_ROOT / "configs" / "smoke_synthetic.yaml")
    # Use log1p expression SVD surrogate as input representation for control verification
    x_dense = synthetic_null_donor_re_adata.X.toarray().astype(np.float32)

    donor_score = evaluate_representation_donor_cv(
        x_dense,
        synthetic_null_donor_re_adata,
        smoke_cfg.evaluation,
        cell_class="Microglia",
        mode="donor_cv",
    )
    naive_score = evaluate_representation_donor_cv(
        x_dense,
        synthetic_null_donor_re_adata,
        smoke_cfg.evaluation,
        cell_class="Microglia",
        mode="naive_cv",
    )

    assert naive_score.auroc > 0.75
    assert 0.35 <= donor_score.auroc <= 0.65
    assert (naive_score.auroc - donor_score.auroc) > 0.15


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T7")
def test_positive_glial_nfkb1_stat3_signal_is_recovered_under_donor_cv(
    synthetic_positive_glial_adata: ad.AnnData,
) -> None:
    """Injected shared glial inflammatory program must be separable on held-out donors."""
    smoke_cfg = load_study_config(REPO_ROOT / "configs" / "smoke_synthetic.yaml")
    x_dense = synthetic_positive_glial_adata.X.toarray().astype(np.float32)

    donor_score = evaluate_representation_donor_cv(
        x_dense,
        synthetic_positive_glial_adata,
        smoke_cfg.evaluation,
        cell_class="Microglia",
        mode="donor_cv",
    )
    assert donor_score.auroc > 0.80
