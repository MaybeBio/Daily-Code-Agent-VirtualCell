"""Layer 4 Regression Tests: deterministic golden stability within rtol=1e-4 on CPU."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from sud_fm_bench.baselines.pca_linear import fit_transform_hvg_pca
from sud_fm_bench.config import load_study_config
from sud_fm_bench.splits import build_donor_cv_splits

REPO_ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T4-T5")
def test_pca_baseline_deterministic_across_repeated_runs(
    synthetic_dlpfc_bundle: tuple[ad.AnnData, pd.DataFrame],
) -> None:
    adata, _ = synthetic_dlpfc_bundle
    smoke_cfg = load_study_config(REPO_ROOT / "configs" / "smoke_synthetic.yaml")
    splits = build_donor_cv_splits(adata, n_splits=4, seed=42)
    f0 = splits[0]

    z_tr_1, z_te_1, hvgs_1 = fit_transform_hvg_pca(
        adata, f0.train_idx, f0.test_idx, n_top_hvgs=100, n_comps=10, seed=42
    )
    z_tr_2, z_te_2, hvgs_2 = fit_transform_hvg_pca(
        adata, f0.train_idx, f0.test_idx, n_top_hvgs=100, n_comps=10, seed=42
    )

    assert hvgs_1 == hvgs_2
    np.testing.assert_allclose(z_tr_1, z_tr_2, rtol=smoke_cfg.tolerances.cpu_rtol)
    np.testing.assert_allclose(z_te_1, z_te_2, rtol=smoke_cfg.tolerances.cpu_rtol)
