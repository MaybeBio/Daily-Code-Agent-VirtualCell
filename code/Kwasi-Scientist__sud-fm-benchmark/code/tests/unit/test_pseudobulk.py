"""Layer 1 Unit Tests: hand-calculated pseudobulk sums and minimum-nuclei floors (T5)."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from sud_fm_bench.baselines.pseudobulk_de import aggregate_pseudobulk_counts


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T5")
def test_pseudobulk_exact_hand_calculated_sums_and_floor() -> None:
    # Donor A has 10 Microglia nuclei (passes min_nuclei=10), Donor B has 4 (must be dropped)
    n_a, n_b = 10, 4
    counts_a = np.tile(np.array([2, 0, 5], dtype=np.int32), (n_a, 1))
    counts_b = np.tile(np.array([7, 3, 1], dtype=np.int32), (n_b, 1))
    mat = sparse.csr_matrix(np.vstack([counts_a, counts_b]), dtype=np.int32)

    obs = pd.DataFrame(
        {
            "donor_id": ["D_A"] * n_a + ["D_B"] * n_b,
            "cell_class": ["Microglia"] * (n_a + n_b),
            "condition": ["case"] * n_a + ["control"] * n_b,
        },
        index=[f"cell_{i}" for i in range(n_a + n_b)],
    )
    var = pd.DataFrame(index=["ENSG00000000001", "ENSG00000000002", "ENSG00000000003"])
    adata = ad.AnnData(X=mat.astype(np.float32), obs=obs, var=var)
    adata.layers["counts"] = mat

    pb_counts, pb_meta = aggregate_pseudobulk_counts(adata, min_nuclei=10)
    assert list(pb_meta["donor_id"]) == ["D_A"]
    assert pb_counts.shape == (1, 3)
    np.testing.assert_array_equal(pb_counts.iloc[0].to_numpy(), np.array([20, 0, 50]))
