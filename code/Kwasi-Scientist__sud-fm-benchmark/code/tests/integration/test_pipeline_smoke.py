"""Layer 3 Integration Tests: 12-donor synthetic DLPFC fixture & end-to-end smoke pipeline."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import pandas as pd
import pytest
from scipy import sparse

from sud_fm_bench.baselines.pca_linear import fit_transform_hvg_pca
from sud_fm_bench.config import load_harmonization_config, load_study_config
from sud_fm_bench.data_ingest import filter_donors_with_audit
from sud_fm_bench.qc_harmonize import compute_qc_and_filter
from sud_fm_bench.splits import build_donor_cv_splits

REPO_ROOT = Path(__file__).resolve().parents[2]


def test_synthetic_dlpfc_fixture_meets_anndata_contract(
    synthetic_dlpfc_bundle: tuple[ad.AnnData, pd.DataFrame],
) -> None:
    """Verify the T2 synthetic fixture itself satisfies Stage 03 AnnData invariants."""
    adata, gencode_df = synthetic_dlpfc_bundle
    assert adata.shape == (1200, 200)
    assert adata.obs_names.is_unique
    assert adata.var_names.is_unique
    assert sparse.isspmatrix_csr(adata.layers["counts"])
    assert sparse.isspmatrix_csr(adata.X)
    assert int(adata.layers["counts"].min()) >= 0
    assert adata.obs["donor_id"].nunique() == 12
    assert set(adata.obs["substance"].unique()) == {"AUD", "OUD"}
    assert set(adata.obs["cell_class"].unique()) == {"Excitatory_Neuron", "Astrocyte", "Microglia"}
    assert len(gencode_df) == 200


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T3")
def test_hiv_positive_donor_is_strictly_excluded_and_audited(
    synthetic_dlpfc_with_hiv_adata: ad.AnnData,
) -> None:
    smoke_cfg = load_study_config(REPO_ROOT / "configs" / "smoke_synthetic.yaml")
    filtered, audit_df = filter_donors_with_audit(synthetic_dlpfc_with_hiv_adata, smoke_cfg.qc)
    assert "positive" not in set(filtered.obs["hiv_status"].unique())
    assert filtered.obs["donor_id"].nunique() == 11
    assert len(audit_df) >= 1


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T3-T5")
def test_end_to_end_synthetic_smoke_pipeline(
    synthetic_dlpfc_bundle: tuple[ad.AnnData, pd.DataFrame],
) -> None:
    adata, _ = synthetic_dlpfc_bundle
    smoke_cfg = load_study_config(REPO_ROOT / "configs" / "smoke_synthetic.yaml")
    harm_cfg = load_harmonization_config(REPO_ROOT / "configs" / "celltype_harmonization.yaml")

    qc_adata, _ = compute_qc_and_filter(adata.copy(), smoke_cfg.qc, harm_cfg, seed=42)
    splits = build_donor_cv_splits(qc_adata, n_splits=smoke_cfg.evaluation.outer_cv_folds, seed=42)
    fold0 = splits[0]
    z_train, z_test, hvgs = fit_transform_hvg_pca(
        qc_adata,
        fold0.train_idx,
        fold0.test_idx,
        n_top_hvgs=smoke_cfg.features_and_baselines.n_top_hvgs,
        n_comps=smoke_cfg.features_and_baselines.pca_n_comps,
        seed=42,
    )
    assert z_train.shape == (len(fold0.train_idx), smoke_cfg.features_and_baselines.pca_n_comps)
    assert z_test.shape == (len(fold0.test_idx), smoke_cfg.features_and_baselines.pca_n_comps)
    assert len(hvgs) == smoke_cfg.features_and_baselines.n_top_hvgs
