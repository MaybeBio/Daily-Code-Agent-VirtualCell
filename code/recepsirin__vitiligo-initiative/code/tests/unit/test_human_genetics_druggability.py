"""Unit tests for Seal #31 human causal genetics, gnomAD LOEUF, Zero-Onc repurposing & CT.gov safety."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

from vitiligo.models.human_genetics_druggability import (
    ALL_78_GENES,
    ANTAGONIZE_WHITESPACE_TARGETS,
    CLASS1_TROPHIC_ADHESION_PIGMENT,
    CLASS2_IMMUNE_EFFECTOR_ESCAPE,
    CLASS3_CHECKPOINT_REGULATORY,
    CLASS4_JAK_STAT_VASCULAR,
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    LOCKED_WHITE_SPACE_CIRCUITS,
    PROTECT_AGONIZE_TROPHIC_TARGETS,
    _base_drug_name,
    classify_drug_oncology_and_direction,
    verify_prereg_seal,
)

ROOT = Path(__file__).resolve().parents[2]
FIG15_SVG = ROOT / "docs" / "figures" / "methods" / "fig15_human_genetics_druggability_safety.svg"


def test_seal31_cryptographic_verification() -> None:
    seal = verify_prereg_seal()
    assert seal["verified"] is True
    assert seal["seal_number"] == 31
    assert seal["prereg_id"] == "PREREG-HUMAN-GENETICS-DRUGGABILITY-SAFETY-NICHE-2026-V1"


def test_locked_78_gene_disjoint_partition_and_directional_sets() -> None:
    c1 = set(CLASS1_TROPHIC_ADHESION_PIGMENT)
    c2 = set(CLASS2_IMMUNE_EFFECTOR_ESCAPE)
    c3 = set(CLASS3_CHECKPOINT_REGULATORY)
    c4 = set(CLASS4_JAK_STAT_VASCULAR)
    assert len(c1) == 23
    assert len(c2) == 34
    assert len(c3) == 11
    assert len(c4) == 10
    assert c1.isdisjoint(c2)
    assert c1.isdisjoint(c3)
    assert c1.isdisjoint(c4)
    assert c2.isdisjoint(c3)
    assert c2.isdisjoint(c4)
    assert c3.isdisjoint(c4)
    assert len(ALL_78_GENES) == 78
    assert set(ALL_78_GENES) == (c1 | c2 | c3 | c4)

    assert set(ANTAGONIZE_WHITESPACE_TARGETS).isdisjoint(set(PROTECT_AGONIZE_TROPHIC_TARGETS))
    assert len(LOCKED_WHITE_SPACE_CIRCUITS) == 18


def test_salt_deduplication_and_directional_zero_onc_classifier() -> None:
    assert _base_drug_name("PAZOPANIB HYDROCHLORIDE") == "PAZOPANIB"
    assert _base_drug_name("imatinib mesylate") == "IMATINIB"
    assert _base_drug_name("MARAVIROC") == "MARAVIROC"

    # Case 1: Clean Zero-Onc antagonist for an ANTAGONIZE escape target
    res_clean = classify_drug_oncology_and_direction(
        diseases=[
            {
                "disease": {
                    "name": "HIV infection",
                    "therapeuticAreas": [{"id": "EFO_0005741", "name": "infectious disease"}],
                }
            }
        ],
        action_types=["ANTAGONIST"],
        warnings=[],
        required_direction="ANTAGONIZE",
    )
    assert res_clean["is_zero_onc"] is True
    assert res_clean["is_oncology_only"] is False
    assert res_clean["is_withdrawn"] is False
    assert res_clean["direction_status"] == "CORRECT_DIRECTION_ANTAGONIST"

    # Case 2: Oncology-only inhibitor is excluded from Zero-Onc
    res_onc = classify_drug_oncology_and_direction(
        diseases=[
            {
                "disease": {
                    "name": "renal cell carcinoma",
                    "therapeuticAreas": [{"id": "MONDO_0045024", "name": "cancer or benign tumor"}],
                }
            }
        ],
        action_types=["INHIBITOR"],
        warnings=[],
        required_direction="ANTAGONIZE",
    )
    assert res_onc["is_oncology_only"] is True
    assert res_onc["is_zero_onc"] is False

    # Case 3: Withdrawn drug is excluded from Zero-Onc
    res_wd = classify_drug_oncology_and_direction(
        diseases=[
            {
                "disease": {
                    "name": "rheumatoid arthritis",
                    "therapeuticAreas": [{"id": "EFO_0000540", "name": "immune system disease"}],
                }
            }
        ],
        action_types=["INHIBITOR"],
        warnings=[{"warningType": "Withdrawn", "description": "hepatotoxicity"}],
        required_direction="ANTAGONIZE",
    )
    assert res_wd["is_withdrawn"] is True
    assert res_wd["is_zero_onc"] is False

    # Case 4: Wrong-direction antagonist on melanocyte trophic deficit receptor is mechanically blocked
    res_block = classify_drug_oncology_and_direction(
        diseases=[
            {
                "disease": {
                    "name": "pulmonary arterial hypertension",
                    "therapeuticAreas": [{"id": "EFO_0000319", "name": "cardiovascular disease"}],
                }
            }
        ],
        action_types=["ANTAGONIST"],
        warnings=[],
        required_direction="PROTECT_OR_AGONIZE",
    )
    assert res_block["direction_status"] == "WRONG_DIRECTION_DEPIGMENTATION_RISK"


def test_committed_seal31_json_markdown_and_svg_parity() -> None:
    assert DEFAULT_OUT_JSON.is_file()
    assert DEFAULT_OUT_MD.is_file()
    assert FIG15_SVG.is_file()

    payload = json.loads(DEFAULT_OUT_JSON.read_text(encoding="utf-8"))
    assert payload["seal"]["verified"] is True
    assert payload["license"] == "Apache-2.0"

    summ = payload["summary"]
    assert summ["n_genes_audited"] == 78
    assert summ["gates_passed"] == 5
    assert summ["gates_total"] == 6
    assert summ["gate_results"] == {
        "G1a": True,
        "G1b": True,
        "G2": False,
        "G3": True,
        "G4": True,
        "G5": True,
    }
    assert summ["n_zero_onc_escape_drugs"] == 29
    assert summ["n_blocked_wrong_direction_antagonists"] == 56

    g4 = payload["arm4_ctgov_human_safety"]["gate_g4"]
    assert g4["clean_total_pigment_events"] == 0
    assert g4["clean_total_active_exposures"] == 6350
    assert g4["kit_collision_total_pigment_events"] == 94
    assert g4["kit_collision_total_active_exposures"] == 3225

    md = DEFAULT_OUT_MD.read_text(encoding="utf-8")
    assert "PREREG-HUMAN-GENETICS-DRUGGABILITY-SAFETY-NICHE-2026-V1" in md
    assert "fig15_human_genetics_druggability_safety.svg" in md
    assert "MARAVIROC" in md
    assert "AXATILIMAB" in md
    assert "IGURATIMOD" in md

    root_el = ET.parse(FIG15_SVG).getroot()
    assert root_el.tag.endswith("svg")
