"""Layer 1 Unit Tests: GENCODE v47 Ensembl<->HGNC mapping & duplicate count summing (T3)."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from sud_fm_bench.gene_mapping import (
    collapse_duplicate_hgnc_counts,
    map_ensembl_to_hgnc,
    strip_ensembl_version,
)


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T3")
def test_strip_ensembl_version() -> None:
    assert strip_ensembl_version("ENSG00000104884.15") == "ENSG00000104884"
    assert strip_ensembl_version("ENSG00000104884") == "ENSG00000104884"


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T3")
def test_duplicate_hgnc_collision_sums_raw_integer_counts(
    synthetic_dlpfc_bundle: tuple[ad.AnnData, pd.DataFrame],
) -> None:
    adata, gencode_df = synthetic_dlpfc_bundle
    mapped, audit = map_ensembl_to_hgnc(adata.copy(), gencode_df)
    assert audit.n_duplicate_hgnc_groups == 1
    assert all("." not in g for g in mapped.var_names)

    collapsed = collapse_duplicate_hgnc_counts(mapped)
    assert collapsed.var_names.is_unique
    assert "DUPGENE" in collapsed.var_names

    # Total UMI conservation across the entire dataset after summing duplicate symbols
    orig_total = int(mapped.layers["counts"].sum())
    collapsed_total = int(collapsed.layers["counts"].sum())
    assert orig_total == collapsed_total
    np.testing.assert_array_equal(
        np.asarray(mapped.layers["counts"].sum(axis=1)).ravel(),
        np.asarray(collapsed.layers["counts"].sum(axis=1)).ravel(),
    )
