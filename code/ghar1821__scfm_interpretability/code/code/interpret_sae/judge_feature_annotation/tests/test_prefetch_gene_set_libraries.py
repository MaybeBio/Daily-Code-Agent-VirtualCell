"""Tests for prefetch_gene_set_libraries — one-off GO/KEGG library fetch to JSON."""

import json
from unittest.mock import patch

from interpret_sae.judge_feature_annotation.ora import GENE_SETS
from interpret_sae.judge_feature_annotation.prefetch_gene_set_libraries import (
    prefetch_gene_set_libraries,
)


def test_prefetch_writes_one_json_per_gene_set(tmp_path):
    fake_libraries = {
        "GO_Biological_Process_2023": {"Term A": ["BRCA1", "TP53"]},
        "KEGG_2021_Human": {"Term B": ["KRAS"]},
    }

    with patch(
        "interpret_sae.judge_feature_annotation.prefetch_gene_set_libraries.gseapy.get_library",
        side_effect=lambda gene_set, organism: fake_libraries[gene_set],
    ):
        prefetch_gene_set_libraries(tmp_path)

    for gene_set in set(GENE_SETS.values()):
        out_path = tmp_path / f"{gene_set}.json"
        assert out_path.exists()
        assert json.loads(out_path.read_text()) == fake_libraries[gene_set]
