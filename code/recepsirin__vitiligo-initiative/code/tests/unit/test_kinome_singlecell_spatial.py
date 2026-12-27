"""Unit tests for Seal #26: Single-cell & 8 um spatial AlphaFold Kinome co-residency audit."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

from vitiligo.kinome.singlecell_spatial_coresidency import (
    LINEAGES,
    classify_cells_mutually_exclusive,
)


def test_classify_cells_mutually_exclusive_priority_and_melanocyte_guard() -> None:
    """Lineage rules assign mutually exclusive identities and block keratinocyte spillover."""
    # 7 synthetic cells: Endo, T_Cell, Melanocyte, ambient-KRT Mel->Kerat, Myeloid, Fibro, Other
    n = 7
    counts = {
        "PECAM1": np.array([2, 0, 0, 0, 0, 0, 0], dtype=float),
        "CLDN5": np.array([1, 0, 0, 0, 0, 0, 0], dtype=float),
        "CD3D": np.array([1, 2, 0, 0, 0, 0, 0], dtype=float),
        "MLANA": np.array([0, 0, 3, 2, 0, 0, 0], dtype=float),
        "DCT": np.array([0, 0, 1, 0, 0, 0, 0], dtype=float),
        "KRT14": np.array([0, 0, 2, 10, 0, 0, 0], dtype=float),
        "LYZ": np.array([0, 0, 0, 0, 3, 0, 0], dtype=float),
        "COL1A1": np.array([0, 0, 0, 0, 0, 4, 0], dtype=float),
        "DCN": np.array([0, 0, 0, 0, 0, 3, 0], dtype=float),
    }
    labels = classify_cells_mutually_exclusive(counts, n)
    got = [LINEAGES[int(i)] for i in labels]
    assert got == [
        "Endothelial",
        "T_Cell",
        "Melanocyte",
        "Keratinocyte",
        "Myeloid",
        "Fibroblast",
        "Other",
    ]


def test_committed_seal26_singlecell_spatial_contract() -> None:
    """Committed Seal #26 JSON verifies all 4 arms, PKC safety split, & CC BY-NC segregation."""
    root = Path(__file__).resolve().parents[2]
    data = json.loads(
        (root / "docs" / "kinome" / "data" / "kinome-singlecell-spatial-validation.json").read_text(
            encoding="utf-8"
        )
    )
    assert data["preregistration_id"] == "PREREG-KINOME-SINGLECELL-SPATIAL-CORESIDENCY-2026-V1"
    assert data["seal_verified"] is True
    assert data["license"]["excluded_from_apache_kg"] is True

    a1 = data["arm1_gate_sc1_vascular_control"]
    assert a1["verdict"] == "SC1_VASCULAR_CONTROL_CAUGHT"
    assert a1["gse298871_endothelial_share_pct"] > 90.0
    assert a1["gse298871_tcell_plus_melanocyte_share_pct"] < 5.0
    assert a1["gse326094_spatial_vascular_vs_epidermis"]["ratio_a_over_b"] > 10.0

    a2 = data["arm2_gate_sc2_edge_coresidency"]
    assert a2["verdict"] == "SC2_SINGLECELL_CORESIDENCY_FILTER_INFORMATIVE"
    assert a2["n_accessible_conserved_edges"] == 111
    assert a2["n_val_kinome_lead_pairs_validated"] == 16
    assert a2["n_bulk_skin_edges_reclassified_by_sc"] >= 10

    a3 = data["arm3_gate_sc3_drug_target_safety"]
    assert a3["sc3a_verdict"] == "SC3A_PKC_IMMUNE_VS_MELANOCYTE_RESOLVED"
    assert a3["sc3a_prkcq_tcell_restricted"] is True
    assert a3["sc3a_prkcb_tcell_restricted"] is True
    assert a3["sc3b_verdict"] == "SC3B_LESIONAL_TARGET_PERSISTENCE_CONFIRMED"
    assert a3["sc3b_n_tier1a_pass_80pct"] == 4
    assert a3["kinase_lineage_profiles"]["GRK1"]["lineages"]["Melanocyte"]["pct_cells"] == 0.0

    a4 = data["arm4_gate_sc4_spatial_localization"]
    assert a4["verdict"] == "SC4_SPATIAL_COMPARTMENT_SEPARATION_CONFIRMED"
    assert a4["pooled_regenerative_epi_vs_vasc"]["ratio_a_over_b"] > 2.0

    svg_path = root / "docs" / "kinome" / "figures" / "fig_kinome_singlecell_spatial.svg"
    assert svg_path.is_file()
    tree = ET.fromstring(svg_path.read_text(encoding="utf-8"))
    assert tree.tag.endswith("svg")
