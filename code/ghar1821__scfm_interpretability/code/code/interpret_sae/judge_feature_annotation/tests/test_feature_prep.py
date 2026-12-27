"""Tests for feature_prep: the Ensembl ID to gene symbol mapping."""

import pandas as pd

from interpret_sae.judge_feature_annotation.feature_prep import load_ensembl_to_symbol


def test_load_ensembl_to_symbol_none_returns_empty():
    assert load_ensembl_to_symbol(None) == {}


def test_load_ensembl_to_symbol_reads_mapping(tmp_path):
    mapping_path = tmp_path / "ensembl_map.csv"
    pd.DataFrame({"ensembl_id": ["ENSG001", "ENSG002"], "gene_symbol": ["BRCA1", "TP53"]}).to_csv(
        mapping_path, index=False
    )

    mapping = load_ensembl_to_symbol(mapping_path)

    assert mapping == {"ENSG001": "BRCA1", "ENSG002": "TP53"}
