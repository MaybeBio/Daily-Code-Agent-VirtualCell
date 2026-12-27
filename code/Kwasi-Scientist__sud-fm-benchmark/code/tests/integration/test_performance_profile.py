"""Layer 6 Performance & Memory Tests: sparse CSR guardrails and Colab T4 VRAM budget."""

from __future__ import annotations

import tracemalloc

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from sud_fm_bench.baselines.pseudobulk_de import aggregate_pseudobulk_counts


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T5")
def test_pseudobulk_aggregation_stays_sparse_without_dense_spike() -> None:
    """Ensure pseudobulk summing on 10,000 x 5,000 sparse CSR never triggers a dense spike."""
    rng = np.random.default_rng(7)
    n_obs, n_vars = 10_000, 5_000
    mat = sparse.random(
        n_obs, n_vars, density=0.01, format="csr", random_state=rng, data_rvs=lambda s: np.ones(s)
    ).astype(np.int32)
    obs = pd.DataFrame(
        {
            "donor_id": [f"D{i % 20:02d}" for i in range(n_obs)],
            "cell_class": ["Microglia"] * n_obs,
            "condition": ["case" if (i % 2 == 0) else "control" for i in range(n_obs)],
        },
        index=[f"cell_{i}" for i in range(n_obs)],
    )
    adata = ad.AnnData(X=mat.astype(np.float32), obs=obs)
    adata.layers["counts"] = mat

    tracemalloc.start()
    try:
        pb_counts, _ = aggregate_pseudobulk_counts(adata, min_nuclei=10)
        _, peak_bytes = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert pb_counts.shape == (20, n_vars)
    # Dense 10k x 5k int32 would allocate ~200 MB; sparse aggregation must stay well below 80 MB
    assert peak_bytes < 80 * 1024 * 1024


@pytest.mark.gpu
def test_colab_t4_vram_under_13gb_placeholder() -> None:
    """Executed on Colab T4 in Tickets T6a/T6b to enforce peak VRAM < 13.0 GB and 0 NaNs."""
    pytest.skip("GPU VRAM profiling executes on Colab T4 in Tickets T6a/T6b.")
