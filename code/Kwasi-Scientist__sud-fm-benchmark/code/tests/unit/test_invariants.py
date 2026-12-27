"""Layer 2 Property-Based Tests (Hypothesis): zero donor leakage, CSR counts & row invariance."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from scipy import sparse

from sud_fm_bench.data_ingest import assert_raw_csr_integer_counts
from sud_fm_bench.evaluation.pooling import pool_embeddings_by_donor_cell_class
from sud_fm_bench.splits import build_donor_cv_splits


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T4")
@settings(max_examples=10, deadline=None)
@given(seed=st.integers(min_value=0, max_value=10_000))
def test_donor_cv_has_zero_donor_overlap_across_all_seeds(
    seed: int,
    synthetic_dlpfc_bundle: tuple[ad.AnnData, pd.DataFrame],
) -> None:
    adata, _ = synthetic_dlpfc_bundle
    splits = build_donor_cv_splits(adata, n_splits=4, seed=seed)
    assert len(splits) == 4
    for fold in splits:
        assert fold.train_donors.isdisjoint(fold.test_donors)
        assert len(set(fold.train_idx).intersection(set(fold.test_idx))) == 0


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T3")
@settings(max_examples=10, deadline=None)
@given(seed=st.integers(min_value=0, max_value=10_000))
def test_raw_csr_counts_invariant_rejects_negative_or_float(seed: int) -> None:
    rng = np.random.default_rng(seed)
    mat = sparse.csr_matrix(rng.poisson(2.0, size=(20, 10)).astype(np.int32))
    adata = ad.AnnData(X=mat.astype(np.float32))
    adata.layers["counts"] = mat
    assert_raw_csr_integer_counts(adata, layer="counts")


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T7")
@settings(max_examples=10, deadline=None)
@given(seed=st.integers(min_value=0, max_value=10_000))
def test_donor_pooling_is_row_order_permutation_invariant(
    seed: int,
    synthetic_dlpfc_bundle: tuple[ad.AnnData, pd.DataFrame],
) -> None:
    adata, _ = synthetic_dlpfc_bundle
    rng = np.random.default_rng(seed)
    emb = rng.normal(size=(adata.n_obs, 16)).astype(np.float32)
    perm = rng.permutation(adata.n_obs)

    pooled_a, meta_a = pool_embeddings_by_donor_cell_class(emb, adata.obs, rule="l2_mean")
    pooled_b, meta_b = pool_embeddings_by_donor_cell_class(
        emb[perm], adata.obs.iloc[perm], rule="l2_mean"
    )

    order_a = meta_a.sort_values(["donor_id", "cell_class"]).index
    order_b = meta_b.sort_values(["donor_id", "cell_class"]).index
    np.testing.assert_allclose(pooled_a[order_a], pooled_b[order_b], rtol=1e-5, atol=1e-6)
