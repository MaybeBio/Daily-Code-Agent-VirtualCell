"""Tests for ora.run_ora — single-database ORA via gseapy."""

import json
from unittest.mock import MagicMock, patch

import pandas as pd
import pytest

from interpret_sae.judge_feature_annotation.ora import (
    GENE_SETS,
    load_background_genes,
    load_local_library,
    run_ora,
)


def _make_enrichr_result(terms, adj_pvals):
    df = pd.DataFrame({"Term": terms, "Adjusted P-value": adj_pvals})
    mock_result = MagicMock()
    mock_result.results = df
    return mock_result


def test_run_ora_picks_top1_by_adj_pval():
    terms = ["Term A", "Term B", "Term C"]
    pvals = [0.05, 0.001, 0.02]

    with patch("gseapy.enrichr", return_value=_make_enrichr_result(terms, pvals)):
        term, adj_pval = run_ora(["BRCA1", "TP53", "KRAS"], "GO_Biological_Process_2023")

    assert term == "Term B"
    assert adj_pval == 0.001


def test_run_ora_no_enrichment():
    with patch("gseapy.enrichr", return_value=_make_enrichr_result([], [])):
        term, adj_pval = run_ora(["GENE1", "GENE2"], "KEGG_2021_Human")

    assert term == "No overlapping terms"
    assert adj_pval is None


def test_run_ora_above_threshold_returns_no_match():
    with patch("gseapy.enrichr", return_value=_make_enrichr_result(["Ribosome biogenesis"], [0.2])):
        term, adj_pval = run_ora(["RPL5", "RPS6", "RPL11"], "GO_Biological_Process_2023",
                                 pval_threshold=0.05)

    assert term == "No significant enrichment"
    assert adj_pval == 0.2


def test_run_ora_returns_string():
    with patch("gseapy.enrichr", return_value=_make_enrichr_result(["Ribosome biogenesis"], [0.01])):
        term, adj_pval = run_ora(["RPL5", "RPS6", "RPL11"], "GO_Biological_Process_2023")

    assert isinstance(term, str) and len(term) > 0
    assert adj_pval == 0.01


def test_gene_sets_has_go_and_kegg():
    """GENE_SETS must expose one entry per database so callers can iterate."""
    assert "ora_go" in GENE_SETS
    assert "ora_kegg" in GENE_SETS
    assert len(GENE_SETS) == 2


def test_run_ora_passes_background_genes_through():
    with patch("gseapy.enrichr", return_value=_make_enrichr_result(["Term A"], [0.01])) as mock_enrichr:
        run_ora(
            ["BRCA1", "TP53"],
            "GO_Biological_Process_2023",
            background_genes=["BRCA1", "TP53", "KRAS"],
        )

    assert mock_enrichr.call_args.kwargs["background"] == ["BRCA1", "TP53", "KRAS"]


def test_run_ora_default_background_is_none():
    with patch("gseapy.enrichr", return_value=_make_enrichr_result(["Term A"], [0.01])) as mock_enrichr:
        run_ora(["BRCA1", "TP53"], "GO_Biological_Process_2023")

    assert mock_enrichr.call_args.kwargs["background"] is None


# ---------------------------------------------------------------------------
# engine="local" (offline, via gseapy.enrich, against a pre-fetched library)
# ---------------------------------------------------------------------------


_LOCAL_LIBRARY = {"Term A": ["BRCA1", "TP53"], "Term B": ["KRAS"]}


def test_local_engine_allows_no_background_genes():
    """gseapy.enrich's own default (background=None) uses every gene in
    local_library as the background universe -- same as Enrichr's own default
    for the online path, so engine="local" shouldn't require an explicit list."""
    with patch("gseapy.enrich", return_value=_make_enrichr_result(["Term A"], [0.01])) as mock_enrich:
        run_ora(
            ["BRCA1", "TP53"],
            "GO_Biological_Process_2023",
            engine="local",
            local_library=_LOCAL_LIBRARY,
        )

    assert mock_enrich.call_args.kwargs["background"] is None


def test_local_engine_requires_local_library():
    with pytest.raises(ValueError, match="local_library"):
        run_ora(
            ["BRCA1", "TP53"],
            "GO_Biological_Process_2023",
            engine="local",
            background_genes=["BRCA1", "TP53", "KRAS"],
        )


def test_local_engine_calls_enrich_with_library_and_background():
    with patch("gseapy.enrich", return_value=_make_enrichr_result(["Term A"], [0.01])) as mock_enrich:
        term, adj_pval = run_ora(
            ["BRCA1", "TP53"],
            "GO_Biological_Process_2023",
            engine="local",
            background_genes=["BRCA1", "TP53", "KRAS"],
            local_library=_LOCAL_LIBRARY,
        )

    assert mock_enrich.call_args.kwargs["gene_sets"] == _LOCAL_LIBRARY
    assert mock_enrich.call_args.kwargs["background"] == ["BRCA1", "TP53", "KRAS"]
    assert term == "Term A"
    assert adj_pval == 0.01


def test_local_engine_no_shared_genes_returns_no_term_overlap():
    """Runs gseapy for real: no term in the library contains any input gene,
    so gseapy returns an empty list rather than an empty table."""
    term, adj_pval = run_ora(
        ["GENE_X", "GENE_Y"],
        "GO_Biological_Process_2023",
        engine="local",
        background_genes=["BRCA1", "TP53", "KRAS", "GENE_X", "GENE_Y"],
        local_library=_LOCAL_LIBRARY,
    )

    assert term == "No overlapping terms"
    assert adj_pval is None


def test_run_ora_unknown_engine_raises():
    with pytest.raises(ValueError, match="engine"):
        run_ora(["BRCA1"], "GO_Biological_Process_2023", engine="bogus")


def test_load_local_library_reads_json(tmp_path):
    (tmp_path / "GO_Biological_Process_2023.json").write_text(json.dumps(_LOCAL_LIBRARY))

    library = load_local_library("GO_Biological_Process_2023", tmp_path)

    assert library == _LOCAL_LIBRARY


def test_load_background_genes_maps_ensembl_ids_to_symbols(tmp_path):
    background_path = tmp_path / "background.csv"
    pd.DataFrame({"gene_ensembl_id": ["ENSG1", "ENSG2"]}).to_csv(background_path, index=False)

    background_genes = load_background_genes(background_path, {"ENSG1": "BRCA1"})

    assert background_genes == ["BRCA1", "ENSG2"]  # ENSG2 falls back to itself, unmapped
