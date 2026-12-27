"""Unit tests for Seal #28 EmbeddingGemma for Biomedicine & EmbeddingGemma 2 audit."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

from vitiligo.embeddinggemma.audit import (
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    _mean_center_and_normalize,
    _paired_bootstrap_ci,
    render_markdown_report,
    verify_prereg_seal,
)
from vitiligo.embeddinggemma.encoder import (
    format_document_text,
    format_query_text,
    serialize_single_cell_profile,
    truncate_and_renormalize,
)


def test_seal28_preregistration_hash_verified() -> None:
    seal = verify_prereg_seal()
    assert seal["verified"] is True
    assert seal["seal_number"] == 28
    assert seal["sha256_prefix"] == "3659b86df307"


def test_section5_single_cell_serialization_matches_google_readme_example() -> None:
    """Exact character-for-character parity with Google's official Section 5 example."""
    canon = {
        "CD74": "CD74",
        "CD3E": "CD3E",
        "CD3D": "CD3D",
        "IL7R": "IL7R",
        "MS4A1": "MS4A1",
        "NKG7": "NKG7",
    }
    raw = {
        "CD74": 120.0,
        "CD3E": 9.0,
        "CD3D": 9.0,
        "IL7R": 4.0,
        "MS4A1": 1.0,
        "NKG7": 1.0,
        "NON_CANONICAL_FAKE": 999.0,
    }
    text, n_expr = serialize_single_cell_profile(raw, canon)
    assert n_expr == 6
    # Note deterministic alphabetical tie-breaking within identical 2-decimal tiers (CD3D, CD3E)
    assert text.startswith(
        "Expressed genes: 6. Expression histogram (log1p, bin=0.5): 4.0:2 5.5:1 6.0:2 7.5:1. Genes: "
    )
    assert "9.03: CD74;" in text
    assert "6.44: CD3D, CD3E;" in text
    assert "5.63: IL7R;" in text
    assert "4.25: MS4A1, NKG7" in text
    assert "NON_CANONICAL_FAKE" not in text


def test_mouse_mgi_uppercase_mapping_in_serializer() -> None:
    canon = {"BRCA1": "BRCA1", "CD8A": "CD8A"}
    text, n_expr = serialize_single_cell_profile({"Brca1": 10.0, "Cd8a": 30.0}, canon)
    assert n_expr == 2
    assert "CD8A" in text and "BRCA1" in text


def test_mrl_truncate_and_renormalize_unit_norm() -> None:
    rng = np.random.default_rng(42)
    vecs = rng.normal(size=(10, 768)).astype(np.float32)
    vecs /= np.linalg.norm(vecs, axis=-1, keepdims=True)
    for dim in (512, 256):
        sliced = truncate_and_renormalize(vecs, dim)
        assert sliced.shape == (10, dim)
        assert sliced.dtype == np.float32
        np.testing.assert_allclose(np.linalg.norm(sliced, axis=-1), np.ones(10), atol=1e-5)


def test_prompt_formatters() -> None:
    assert (
        format_query_text("vitiligo JAK", "SearchQuery")
        == "task: search result | query: vitiligo JAK"
    )
    assert (
        format_query_text("IL-15 drives relapse", "FactChecking")
        == "task: fact checking | query: IL-15 drives relapse"
    )
    assert format_query_text("raw text", None) == "raw text"
    assert (
        format_document_text("TRuE-V1", "Abstract body") == "title: TRuE-V1 | text: Abstract body"
    )
    assert format_document_text("", "Abstract body") == "title: none | text: Abstract body"
    with pytest.raises(ValueError, match="Unknown EmbeddingGemma task"):
        format_query_text("x", "InvalidTask")


def test_modality_mean_centering_and_bootstrap() -> None:
    rng = np.random.default_rng(7)
    x = rng.normal(size=(20, 16)).astype(np.float32) + 5.0
    centered = _mean_center_and_normalize(x)
    np.testing.assert_allclose(np.linalg.norm(centered, axis=-1), np.ones(20), atol=1e-5)
    ci = _paired_bootstrap_ci([0.8, 0.9, 0.7, 0.85, 0.95], [0.4, 0.5, 0.3, 0.45, 0.55])
    assert ci["mean_diff"] > 0.35
    assert ci["ci95_low"] > 0.3


def test_committed_seal28_validation_json_and_markdown_parity() -> None:
    """Verify committed Seal #28 JSON invariants and exact deterministic Markdown parity."""
    assert DEFAULT_OUT_JSON.is_file()
    assert DEFAULT_OUT_MD.is_file()
    payload = json.loads(DEFAULT_OUT_JSON.read_text(encoding="utf-8"))

    assert payload["seal"]["verified"] is True
    assert payload["seal"]["seal_number"] == 28
    assert payload["summary"]["gates_passed"] == 6
    assert payload["summary"]["gates_total"] == 9
    assert payload["arm1_literature"]["n_documents"] == 14509
    assert payload["arm1_literature"]["gates"]["EG1a"]["pass"] is True
    assert payload["arm1_literature"]["gates"]["EG1c"]["pass"] is True
    assert payload["arm2_singlecell"]["n_cells_total"] == 2000
    assert payload["arm2_singlecell"]["gates"]["EG2b"]["pass"] is True
    assert (
        payload["arm2_singlecell"]["gates"]["EG2b"]["biomed_bidir_sample_auroc"]
        - payload["arm2_singlecell"]["gates"]["EG2b"]["pca50_bidir_sample_auroc"]
    ) > 0.20
    assert (
        payload["arm2_singlecell"]["gates"]["EG2c"]["verdict"] == "PBMC_BIOLOGICAL_NULL_CONFIRMED"
    )
    assert payload["arm2_singlecell"]["gates"]["EG2d"]["pass"] is True
    assert payload["arm3_crossmodal"]["gates"]["EG3a"]["pass"] is True
    assert (
        payload["arm3_crossmodal"]["models"]["embeddinggemma_biomed"]["setC_s1pr1_disambiguation"][
            "raw_endo_vs_tcell_auroc"
        ]
        == 1.0
    )
    assert payload["arm4_figures"]["n_figures"] == 18
    assert payload["arm4_figures"]["gates"]["EG4"]["ceiling_tie_100pct"] is True
    assert payload["arm4_figures"]["gates"]["EG4"]["biomed_mean_recall1"] == 1.0

    # Committed Markdown report must match deterministic renderer verbatim
    rendered = render_markdown_report(payload)
    assert DEFAULT_OUT_MD.read_text(encoding="utf-8") == rendered


def test_seal28_svg_figure_xml_wellformed_and_data_driven() -> None:
    """Verify the 4-panel Seal #28 SVG parses cleanly as XML and encodes key results."""
    svg_path = (
        Path(__file__).resolve().parents[2]
        / "docs"
        / "embeddinggemma"
        / "figures"
        / "fig_embeddinggemma_biomed_vitiligo.svg"
    )
    assert svg_path.is_file()
    svg_text = svg_path.read_text(encoding="utf-8")
    root = ET.fromstring(svg_text)
    assert root.tag.endswith("svg")
    assert "3659b86df307" in svg_text
    assert "0.870" in svg_text
    assert "1.000 (58 vs 3)" in svg_text
    assert "18/18 (100%)" in svg_text
