"""Unit tests for Seal #32 topical permeation, ChEMBL 37 potency, KIT selectivity & skin audit."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from vitiligo.models.topical_potency_selectivity import (
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    DERM_REFERENCE_SPECS,
    classify_topical_permeation,
    compute_rdkit_topical_descriptors,
    desalt_smiles_largest_organic,
    potts_guy_log10_kp_cm_h,
    summarize_chembl_potency_and_selectivity,
    verify_prereg_seal,
)

ROOT = Path(__file__).resolve().parents[2]
FIG16_SVG = ROOT / "docs" / "figures" / "methods" / "fig16_topical_potency_kit_selectivity.svg"


def test_seal32_cryptographic_verification() -> None:
    seal = verify_prereg_seal()
    assert seal["verified"] is True
    assert seal["seal_number"] == 32
    assert seal["prereg_id"] == "PREREG-TOPICAL-PERMEATION-POTENCY-KIT-SELECTIVITY-2026-V1"


def test_potts_guy_and_topical_classification_without_rdkit() -> None:
    assert len(DERM_REFERENCE_SPECS) == 10
    assert potts_guy_log10_kp_cm_h(350.0, 3.5) == pytest.approx(
        -2.72 + 0.71 * 3.5 - 0.0061 * 350.0, abs=1e-9
    )
    assert (
        classify_topical_permeation(
            drug_type="Small molecule",
            descriptors={
                "mw": 349.5,
                "clogp": 3.58,
                "tpsa": 70.8,
                "hbd": 1,
                "potts_guy_log10_kp_cm_h": -2.31,
            },
        )
        == "PASSIVE_TOPICAL_WINDOW"
    )
    assert classify_topical_permeation(drug_type="Antibody", descriptors=None) == (
        "NON_PASSIVE_OR_MACROMOLECULE"
    )


def test_rdkit_desalting_and_descriptors_when_installed() -> None:
    pytest.importorskip("rdkit")
    desalted = desalt_smiles_largest_organic("CCN(CC)CC.Cl")
    assert "." not in desalted

    desc = compute_rdkit_topical_descriptors("Cc1ccc(NC(=O)c2ccccc2)cc1")
    assert desc["mw"] < 300.0
    assert desc["bos_meinardi_mw_le_500"] is True
    assert classify_topical_permeation(drug_type="Small molecule", descriptors=desc) == (
        "PASSIVE_TOPICAL_WINDOW"
    )


def test_chembl_potency_and_hidden_kit_collision_classifier() -> None:
    targets_meta = {
        "CHEMBL_CSF1R": {"target_type": "SINGLE PROTEIN", "gene_symbols": ["CSF1R"]},
        "CHEMBL_KIT": {"target_type": "SINGLE PROTEIN", "gene_symbols": ["KIT"]},
        "CHEMBL_CXCR4": {"target_type": "SINGLE PROTEIN", "gene_symbols": ["CXCR4"]},
        "CHEMBL_COMPLEX": {"target_type": "PROTEIN COMPLEX", "gene_symbols": ["KIT"]},
    }
    # Case 1: Hidden KIT-colliding CSF1R TKI must be mechanically blocked
    res_tki = summarize_chembl_potency_and_selectivity(
        intended_target="CSF1R",
        activities=[
            {"target_chembl_id": "CHEMBL_CSF1R", "assay_type": "B", "pchembl_value": 8.0},
            {"target_chembl_id": "CHEMBL_KIT", "assay_type": "B", "pchembl_value": 7.7},
        ],
        targets_meta=targets_meta,
    )
    assert res_tki["potency_tier"] == "VERIFIED_NANOMOLAR"
    assert res_tki["biochemical_trophic_blocked"] is True
    assert res_tki["trophic_hits_ge_6_5"] == ["KIT"]
    assert res_tki["kit_fold_selectivity"] == pytest.approx(2.0, abs=0.05)

    # Case 2: Clean nanomolar CXCR4 lead ignoring non-SINGLE-PROTEIN complexes
    res_clean = summarize_chembl_potency_and_selectivity(
        intended_target="CXCR4",
        activities=[
            {"target_chembl_id": "CHEMBL_CXCR4", "assay_type": "B", "pchembl_value": 7.64},
            {"target_chembl_id": "CHEMBL_COMPLEX", "assay_type": "B", "pchembl_value": 9.0},
        ],
        targets_meta=targets_meta,
    )
    assert res_clean["potency_tier"] == "VERIFIED_NANOMOLAR"
    assert res_clean["biochemical_trophic_blocked"] is False
    assert res_clean["trophic_hits_ge_6_0"] == []


def test_committed_seal32_json_markdown_and_svg_parity() -> None:
    assert DEFAULT_OUT_JSON.is_file()
    assert DEFAULT_OUT_MD.is_file()
    assert FIG16_SVG.is_file()

    payload = json.loads(DEFAULT_OUT_JSON.read_text(encoding="utf-8"))
    assert payload["seal"]["verified"] is True
    summ = payload["summary"]
    assert summ["gates_passed"] == 6
    assert summ["gates_total"] == 6
    assert summ["n_seal31_leads_audited"] == 29
    assert summ["n_derm_reference_controls"] == 10
    assert set(summ["newly_caught_hidden_kit_drugs"]) == {"LINIFANIB", "EDICOTINIB"}
    assert summ["n_qualified_escape_circuits"] == 5

    by_name = {r["drug_name"]: r for r in payload["per_lead"]}
    assert by_name["MAVORIXAFOR"]["assay_tier"] == "TIER_A_PASSIVE_TOPICAL_NANOMOLAR_CLEAN"
    assert by_name["LINIFANIB"]["newly_caught_hidden_biochem_kit"] is True
    assert by_name["EDICOTINIB"]["newly_caught_hidden_biochem_kit"] is True
    assert (
        by_name["IGURATIMOD"]["chembl_potency_selectivity"]["potency_tier"]
        == "WEAK_OR_UNCONFIRMED_DIRECT_POTENCY"
    )
    assert by_name["IGURATIMOD"]["target_melanocyte_direct_exposure_watch"] is True
    assert (
        by_name["APLAVIROC HYDROCHLORIDE"]["assay_tier"]
        == "TIER_D_BLOCKED_KIT_COLLISION_OR_SAFETY_KILL"
    )

    md = DEFAULT_OUT_MD.read_text(encoding="utf-8")
    assert "PREREG-TOPICAL-PERMEATION-POTENCY-KIT-SELECTIVITY-2026-V1" in md
    assert "fig16_topical_potency_kit_selectivity.svg" in md
    assert "MAVORIXAFOR" in md
    assert "LINIFANIB" in md
    assert "EDICOTINIB" in md

    root_el = ET.parse(FIG16_SVG).getroot()
    assert root_el.tag.endswith("svg")
