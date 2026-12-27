"""Tests for extract_background_genes.scgpt — the ORA background gene universe."""

import json

import pytest
from datasets import Dataset

from extract_background_genes.scgpt import extract_background_genes


def test_extract_background_genes_dedupes_across_cells(tmp_path):
    gene_id_to_ensembl_path = tmp_path / "gene_id_to_ensembl.json"
    gene_id_to_ensembl_path.write_text(json.dumps({"0": "ENSG1", "1": "ENSG2", "2": "ENSG3"}))

    # 90 and 91 stand in for <cls>/<pad>, which padding leaves in every row.
    dataset = Dataset.from_dict({"genes": [[90, 0, 1, 91], [90, 1, 2, 91]]})
    dataset_path = tmp_path / "tokens.dataset"
    dataset.save_to_disk(str(dataset_path))

    genes = extract_background_genes(dataset_path, gene_id_to_ensembl_path, [90, 91])

    assert genes == ["ENSG1", "ENSG2", "ENSG3"]


def test_unmapped_non_special_gene_raises(tmp_path):
    """Only the declared special ids are skippable; anything else missing from
    the map is a bug upstream and must not shorten the background silently."""
    gene_id_to_ensembl_path = tmp_path / "gene_id_to_ensembl.json"
    gene_id_to_ensembl_path.write_text(json.dumps({"0": "ENSG1"}))

    dataset = Dataset.from_dict({"genes": [[90, 0, 7, 91]]})
    dataset_path = tmp_path / "tokens.dataset"
    dataset.save_to_disk(str(dataset_path))

    with pytest.raises(KeyError):
        extract_background_genes(dataset_path, gene_id_to_ensembl_path, [90, 91])
