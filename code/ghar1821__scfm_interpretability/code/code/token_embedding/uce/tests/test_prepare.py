"""Tests for token_embedding/uce/prepare.py."""

import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from token_embedding.uce.prepare import all_counts_are_integers, keep_one_gene_per_symbol
from token_embedding.uce.tests.conftest import N_TEST_CELLS


def test_counts_with_a_fraction_are_not_integers():
    assert all_counts_are_integers(sp.csr_matrix(np.array([[0.0, 3.0], [1.0, 0.0]])))
    assert not all_counts_are_integers(sp.csr_matrix(np.array([[0.0, 3.5], [1.0, 0.0]])))
    assert not all_counts_are_integers(np.array([[0.2, 3.0]]))


def test_one_gene_kept_per_symbol_first_by_sorted_ensembl_id(capsys):
    adata = ad.AnnData(
        X=np.ones((2, 4), dtype=np.float32),
        var=pd.DataFrame(
            {"gene_symbol": ["HSPA14", "ENO1", "hspa14", "ACTB"]},
            index=["ENSG0002", "ENSG0010", "ENSG0001", "ENSG0003"],
        ),
    )
    kept = keep_one_gene_per_symbol(adata, "gene_symbol")

    # HSPA14 and hspa14 are the same symbol to UCE; ENSG0001 sorts first.
    assert sorted(kept.var_names) == ["ENSG0001", "ENSG0003", "ENSG0010"]
    assert "HSPA14" in capsys.readouterr().out


def test_prepare_keeps_every_cell_and_writes_its_outputs(prepared_dataset):
    params = json.loads((prepared_dataset["prepared_dir"] / "prepare_params.json").read_text())
    processed = ad.read_h5ad(params["uce_files"]["proc_h5_path"])

    assert params["n_cells"] == N_TEST_CELLS
    assert processed.n_obs == N_TEST_CELLS
    assert list(processed.obs["condition"].unique()) == ["ctrl", "stim"]
    # The lower-case duplicate of the first symbol was dropped before UCE saw it.
    assert processed.var["ensembl_id"].is_unique
    assert len(set(processed.var_names.str.upper())) == processed.n_vars


def test_non_integer_counts_are_refused(tmp_path, monkeypatch):
    from token_embedding.uce import prepare
    from token_embedding.uce.tests.conftest import UCE_DIR, make_test_adata

    adata = make_test_adata()
    adata.X = adata.X * 0.5
    input_h5ad = tmp_path / "fractional.h5ad"
    adata.write_h5ad(input_h5ad)
    monkeypatch.setattr("sys.argv", [
        "prepare", "--input_h5ad", str(input_h5ad), "--gene_symbol_col", "gene_symbol",
        "--condition_key", "label", "--dataset_name", "fractional", "--uce_dir", str(UCE_DIR),
        "--output_dir", str(tmp_path / "prepared"),
    ])

    with pytest.raises(ValueError, match="raw counts"):
        prepare.main()
