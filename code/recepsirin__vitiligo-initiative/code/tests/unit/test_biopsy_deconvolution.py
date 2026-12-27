"""Unit tests for Seal #29 GSE311770 single-cell NNLS compartment deconvolution audit."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.sparse import csc_array

from vitiligo.models.biopsy_deconvolution import (
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    NON_CIRCULAR_EXCLUDED_GENES,
    SIX_LINEAGES,
    classify_cells_dominant_ambient_purified,
    render_markdown_report,
    solve_row_scaled_nnls,
    verify_prereg_seal,
)


def test_seal29_preregistration_hash_verified() -> None:
    seal = verify_prereg_seal()
    assert seal["verified"] is True
    assert seal["seal_number"] == 29
    assert seal["sha256_prefix"] == "d056432738e0"


def test_row_scaled_nnls_recovers_exact_synthetic_mixture_across_scales() -> None:
    """Row-max scaling preserves exact linear mixture weights even with 1000x gene scale span."""
    rng = np.random.default_rng(20261220)
    # 60 genes x 6 lineages: first 10 genes hyper-abundant (50,000 CPM), rest ~200 CPM
    sig = np.zeros((60, 6), dtype=np.float64)
    for k in range(6):
        scale = 50_000.0 if k == 0 else 200.0
        sig[k * 10 : (k + 1) * 10, k] = scale * (0.5 + rng.random(10))
        sig += rng.random((60, 6)) * 2.0

    true_w = np.array([0.70, 0.03, 0.12, 0.08, 0.04, 0.03], dtype=np.float64)
    y = sig @ true_w
    est_w, r2 = solve_row_scaled_nnls(sig, y)
    np.testing.assert_allclose(est_w, true_w, atol=1e-5)
    assert r2 > 0.9999


def test_ambient_purified_classifier_resists_single_umi_ambient_leakage() -> None:
    """A keratinocyte with 500 KRT14 UMIs and 1 ambient PMEL UMI must stay Keratinocyte."""
    # Genes: KRT14 (0), PMEL (1), PECAM1 (2), CLDN5 (3), CD3D (4), COL1A1 (5), LYZ (6)
    # Cell 0: true keratinocyte with 1 ambient PMEL UMI
    # Cell 1: true melanocyte with 80 PMEL UMIs and 2 ambient KRT14 UMIs
    # Cell 2: ambiguous doublet (equal KRT14 and COL1A1) -> unassigned (-1)
    counts = np.array(
        [
            [500.0, 2.0, 100.0],  # KRT14
            [1.0, 80.0, 0.0],  # PMEL
            [0.0, 0.0, 0.0],  # PECAM1
            [0.0, 0.0, 0.0],  # CLDN5
            [0.0, 0.0, 0.0],  # CD3D
            [0.0, 0.0, 100.0],  # COL1A1
            [0.0, 0.0, 0.0],  # LYZ
        ],
        dtype=np.float64,
    )
    mat = csc_array(counts)
    gene_to_rows = {
        "KRT14": [0],
        "PMEL": [1],
        "PECAM1": [2],
        "CLDN5": [3],
        "CD3D": [4],
        "COL1A1": [5],
        "LYZ": [6],
    }
    totals = np.array([2000.0, 1000.0, 1000.0], dtype=np.float64)
    labels = classify_cells_dominant_ambient_purified(mat, gene_to_rows, totals)
    assert labels[0] == SIX_LINEAGES.index("Keratinocyte")
    assert labels[1] == SIX_LINEAGES.index("Melanocyte")
    assert labels[2] == -1


def test_committed_seal29_validation_json_and_markdown_parity() -> None:
    """Verify committed Seal #29 JSON invariants, 0% circular overlap, and Markdown parity."""
    assert DEFAULT_OUT_JSON.is_file()
    assert DEFAULT_OUT_MD.is_file()
    payload = json.loads(DEFAULT_OUT_JSON.read_text(encoding="utf-8"))

    assert payload["seal"]["verified"] is True
    assert payload["seal"]["seal_number"] == 29
    assert payload["license"] == "Apache-2.0"

    # Primary sealed run honestly caught D0 ambient-RNA contamination
    prim = payload["primary_sealed_priority_mask"]
    assert prim["gates"]["D0"]["pass"] is False
    assert prim["signature_matrix"]["markers_per_lineage_count"]["Keratinocyte"] == 0

    # Amendment 1 calibrated audit restores 240/240 non-circular markers & passes 5/6 gates
    cal = payload["ambient_purified_dominant_lineage"]
    assert cal["signature_matrix"]["total_signature_genes"] == 240
    assert cal["signature_matrix"]["circular_overlap_with_trm_mcsc"] == 0
    for top5 in cal["signature_matrix"]["top5_markers_per_lineage"].values():
        assert set(top5).isdisjoint(NON_CIRCULAR_EXCLUDED_GENES)
    assert cal["gates"]["D0"]["pass"] is True
    assert cal["gates"]["D0"]["mean_within_biopsy_r"] >= 0.95
    assert cal["gates"]["D1a"]["pass"] is True
    assert cal["gates"]["D1a"]["auroc"] == 1.0
    assert cal["gates"]["D2a"]["pass"] is True
    assert cal["gates"]["D2b"]["pass"] is True
    assert cal["gates"]["D3"]["verdict"] == "COMPUTATIONAL_RESCUE_INSUFFICIENT_SEPARATION_REQUIRED"
    assert len(cal["gse311770_punch_samples"]) == 105
    assert len(cal["gse203262_blister_samples"]) == 12

    # Committed Markdown report must match deterministic renderer verbatim
    assert DEFAULT_OUT_MD.read_text(encoding="utf-8") == render_markdown_report(payload)


def test_seal29_svg_figure_xml_wellformed_and_data_driven() -> None:
    svg_path = (
        Path(__file__).resolve().parents[2]
        / "docs"
        / "figures"
        / "methods"
        / "fig13_biopsy_compartment_deconvolution.svg"
    )
    assert svg_path.is_file()
    svg_text = svg_path.read_text(encoding="utf-8")
    root = ET.fromstring(svg_text)
    assert root.tag.endswith("svg")
    assert "d056432738e0" in svg_text
    assert "AUROC 1.000" in svg_text
    assert "+0.719" in svg_text
    assert "COMPUTATIONAL_RESCUE_INSUFFICIENT" in svg_text
