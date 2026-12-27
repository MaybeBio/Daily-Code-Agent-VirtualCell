"""Unit tests for Seal #27 (3D AFDB v6 accessibility, genetics, & JAK1-escape audit)."""

from __future__ import annotations

import importlib.util
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from vitiligo.kinome.structure_genetics_escape import (
    classify_3d_accessibility,
    compute_pdb_ser_thr_rsa_plddt,
)

ROOT = Path(__file__).resolve().parent.parent.parent
SEAL27_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-structure-genetics-escape-validation.json"
SEAL27_SVG = ROOT / "docs" / "kinome" / "figures" / "fig_kinome_structure_genetics_escape.svg"
FIG_SCRIPT = ROOT / "scripts" / "kinome" / "make_kinome_sge_figure.py"


def test_classify_3d_accessibility_rules() -> None:
    assert classify_3d_accessibility(0.0, 96.1) == "3D_BURIED_FOLDED_CORE_CAUTION"
    assert classify_3d_accessibility(0.018, 98.2) == "3D_BURIED_FOLDED_CORE_CAUTION"
    assert classify_3d_accessibility(0.361, 90.4) == "3D_SURFACE_OR_IDR_ACCESSIBLE"
    assert classify_3d_accessibility(0.10, 55.0) == "3D_SURFACE_OR_IDR_ACCESSIBLE"
    assert classify_3d_accessibility(0.20, 80.0) == "3D_PARTIAL_EXPOSURE"
    assert classify_3d_accessibility(None, 90.0) == "3D_MODEL_UNAVAILABLE"


def test_compute_pdb_ser_thr_rsa_plddt_isolated_residue_is_fully_exposed() -> None:
    # Isolated SER with 3 heavy atoms should have high RSA (>0.5) and exact CA pLDDT
    pdb = "\n".join(
        [
            "ATOM      1  N   SER A  10       0.000   0.000   0.000  1.00 88.50           N",
            "ATOM      2  CA  SER A  10       1.458   0.000   0.000  1.00 88.50           C",
            "ATOM      3  CB  SER A  10       2.000   1.420   0.000  1.00 88.50           C",
            "ATOM      4  OG  SER A  10       3.400   1.420   0.000  1.00 88.50           O",
            "END",
        ]
    )
    res = compute_pdb_ser_thr_rsa_plddt(pdb)
    assert 10 in res
    assert res[10]["aa"] == "S"
    assert res[10]["plddt"] == 88.5
    assert res[10]["rsa"] >= 0.80


def test_committed_seal27_json_contract_and_svg_parity() -> None:
    assert SEAL27_JSON.is_file()
    data = json.loads(SEAL27_JSON.read_text(encoding="utf-8"))
    assert data["seal_verified"] is True
    assert data["license"]["excluded_from_apache_kg"] is True

    a1 = data["arm1_gate_sg1_3d_structure_and_modres"]
    assert a1["sg1a_pass"] is True
    assert a1["sg1b_pass"] is True
    assert a1["jak1_228s_audit"]["accessibility_3d_class"] == "3D_SURFACE_OR_IDR_ACCESSIBLE"
    assert a1["jak1_228s_audit"]["is_known_uniprot_phosphosite"] is True
    buried_pairs = {(b["substrate"], b["site"]) for b in a1["buried_folded_core_sites"]}
    assert ("CTNNB1", "179S") in buried_pairs
    assert ("IL1B", "133S") in buried_pairs

    a2 = data["arm2_gate_sg2_human_genetics_and_mgi"]
    assert a2["sg2a_pass"] is True
    assert a2["tier1b_constrained_count"] >= 4
    assert a2["sg2b_verdict"] == "MAMMALIAN_KO_SPARSE"

    a3 = data["arm3_gate_sg3_jak1_escape_and_105_biopsies"]
    assert a3["sg3a_pass"] is True
    assert a3["sg3b_pass"] is True
    assert a3["tier1a_persistent_count"] == 4
    assert a3["val_kinome_border_ls_expressed_count"] >= 12

    # Verify SVG is valid XML and matches committed file byte-for-byte
    assert SEAL27_SVG.is_file()
    root = ET.parse(SEAL27_SVG).getroot()
    assert root.tag.endswith("svg")
    spec = importlib.util.spec_from_file_location("make_kinome_sge_figure", FIG_SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.render_seal27_svg(data) == SEAL27_SVG.read_text(encoding="utf-8")
