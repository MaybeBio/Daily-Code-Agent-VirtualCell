"""Unit tests for Pre-Registered Seal #34 (Topical Co-Formulation, Cutaneous ADME & openFDA Safety)."""

from __future__ import annotations

import importlib.util
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from vitiligo.models.topical_coformulation_safety import (
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    PREREG_ID,
    compute_epidermal_flux_and_chemistry,
    compute_faers_ror,
    delaney_esol_log10_s_mol_l,
    verify_seal34,
)

ROOT = Path(__file__).resolve().parents[2]
HAS_RDKIT = importlib.util.find_spec("rdkit") is not None


def test_seal34_sha256_verified() -> None:
    seal = verify_seal34()
    assert seal["prereg_id"] == PREREG_ID
    assert seal["seal_number"] == 34
    assert seal["verified"] is True


def test_delaney_esol_and_faers_ror_math() -> None:
    # Sanity check ESOL equation on a lipophilic vs hydrophilic small molecule
    s_hydro = delaney_esol_log10_s_mol_l(
        mw=200.0, clogp=0.5, rotatable_bonds=2, aromatic_proportion=0.2
    )
    s_lipo = delaney_esol_log10_s_mol_l(
        mw=450.0, clogp=4.5, rotatable_bonds=4, aromatic_proportion=0.6
    )
    assert s_hydro > s_lipo

    # Exact 2x2 FAERS ROR check (strong signal vs null)
    sig = compute_faers_ror(
        a_drug_event=80,
        drug_total=25000,
        bg_event_total=4000,
        bg_grand_total=18000000,
    )
    assert sig["ror"] is not None and sig["ror"] > 10.0
    assert sig["ci95_low"] is not None and sig["ci95_low"] > 5.0
    assert sig["fisher_p_greater"] < 1e-10

    zero_ev = compute_faers_ror(
        a_drug_event=0,
        drug_total=500,
        bg_event_total=4000,
        bg_grand_total=18000000,
    )
    assert zero_ev["ror"] == 0.0
    assert zero_ev["fisher_p_greater"] == 1.0


@pytest.mark.skipif(not HAS_RDKIT, reason="RDKit optional in lightweight CI")
def test_rdkit_chemistry_flags_detect_ester_and_polybasic_amine() -> None:
    # Simple carboxylic ester (methyl benzoate) triggers ester prodrug flag
    ester = compute_epidermal_flux_and_chemistry("COC(=O)c1ccccc1", ic50_nm=10.0)
    assert ester["chemistry_flags"]["ester_hydrolysis_prodrug_flag"] is True
    assert ester["chemistry_flags"]["n_hydrolyzable_esters"] == 1
    assert ester["epidermal_margin_central"] is not None and ester["epidermal_margin_central"] > 0

    # Diamine (putrescine) triggers polybasic pH-5 ionization drag flag
    poly = compute_epidermal_flux_and_chemistry("NCCCCN", ic50_nm=10.0)
    assert poly["chemistry_flags"]["polybasic_ph5_ionization_drag"] is True
    assert poly["chemistry_flags"]["n_aliphatic_basic_amines"] == 2


def test_committed_seal34_json_md_and_svg_integrity() -> None:
    assert DEFAULT_OUT_JSON.is_file(), "Missing Seal #34 JSON output"
    assert DEFAULT_OUT_MD.is_file(), "Missing Seal #34 Markdown report"
    data = json.loads(DEFAULT_OUT_JSON.read_text(encoding="utf-8"))
    assert data["protocol_id"] == PREREG_ID
    assert data["seal"]["verified"] is True
    assert data["summary"]["gates_total"] == 5
    assert data["summary"]["n_compounds_audited"] == 20
    assert len(data["arm4_coformulation_matrix"]["pair_cards"]) == 5

    # Ensure strict RFC 8259 JSON round-trip (no NaN / Inf)
    raw = json.dumps(data, allow_nan=False)
    assert json.loads(raw) == data

    svg_path = ROOT / "docs" / "figures" / "methods" / "fig21_topical_coformulation_safety.svg"
    assert svg_path.is_file(), "Missing Figure 21 SVG"
    root_el = ET.parse(svg_path).getroot()
    assert root_el.tag.endswith("svg")
