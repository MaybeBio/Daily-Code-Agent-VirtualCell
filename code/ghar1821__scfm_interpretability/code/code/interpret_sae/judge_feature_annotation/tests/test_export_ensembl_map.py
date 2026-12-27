"""Tests for export_ensembl_map — a dataset's Ensembl -> symbol map from its h5ad."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from interpret_sae.judge_feature_annotation.export_ensembl_map import export_ensembl_map
from interpret_sae.judge_feature_annotation.feature_prep import load_ensembl_to_symbol


def _write_h5ad(path, var: pd.DataFrame) -> None:
    ad.AnnData(X=np.zeros((2, len(var)), dtype=np.float32), var=var).write_h5ad(path)


def test_map_round_trips_through_load_ensembl_to_symbol(tmp_path):
    var = pd.DataFrame(
        {"gene_symbol": ["WARS1", "CXCL8"]},
        index=["ENSG00000140105", "ENSG00000169429"],
    )
    _write_h5ad(tmp_path / "data.h5ad", var)

    export_ensembl_map(tmp_path / "data.h5ad", "gene_symbol").to_csv(
        tmp_path / "map.csv", index=False
    )

    assert load_ensembl_to_symbol(tmp_path / "map.csv") == {
        "ENSG00000140105": "WARS1",
        "ENSG00000169429": "CXCL8",
    }


def test_missing_symbol_raises(tmp_path):
    var = pd.DataFrame(
        {"feature_name": ["WARS1", None]},
        index=["ENSG00000140105", "ENSG00000169429"],
    )
    _write_h5ad(tmp_path / "data.h5ad", var)

    with pytest.raises(ValueError, match="missing symbols"):
        export_ensembl_map(tmp_path / "data.h5ad", "feature_name")
