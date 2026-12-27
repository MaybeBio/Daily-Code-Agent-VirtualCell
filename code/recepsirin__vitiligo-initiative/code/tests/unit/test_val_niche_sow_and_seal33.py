"""Unit and integrity tests for VAL-NICHE SOW/BOM and Seal #33 TROPHIC_5g rescue audit."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

from vitiligo.models.wetlab_sow import (
    DEFAULT_POWER_JSON,
    build_val_niche_sow_package,
    render_val_niche_sow_markdown,
)

ROOT = Path(__file__).resolve().parent.parent.parent
SOW_JSON = ROOT / "docs" / "durability" / "data" / "val-niche-sow-and-plates.json"
SOW_MD = ROOT / "docs" / "durability" / "val-niche-sow-and-bom.md"
SEAL33_PREREG = ROOT / "docs" / "repigmentation" / "trophic-receptor-rescue-preregistration.md"
SEAL33_SHA = ROOT / "forecasts" / "trophic-receptor-rescue-preregistration.sha256"
SEAL33_JSON = ROOT / "docs" / "repigmentation" / "data" / "trophic-receptor-rescue-validation.json"
SEAL33_MD = ROOT / "docs" / "repigmentation" / "trophic-receptor-rescue-result.md"
FIG20_SVG = ROOT / "docs" / "figures" / "methods" / "fig20_trophic_receptor_rescue.svg"


def test_val_niche_sow_and_blinded_plates_integrity() -> None:
    """VAL-NICHE SOW package builds deterministically with complete blinded layouts and zero EDICOTINIB."""
    assert SOW_JSON.exists() and SOW_MD.exists()
    pkg = build_val_niche_sow_package(ROOT / DEFAULT_POWER_JSON, seed=2026)
    committed = json.loads(SOW_JSON.read_text(encoding="utf-8"))

    assert committed["protocol_id"] == "VAL-NICHE-2026-V1"
    assert committed["randomization_seed"] == 2026
    bom_drugs = {r["compound"] for r in pkg["reagent_bom"]}
    assert "MAVORIXAFOR" in bom_drugs
    assert "RUXOLITINIB" in bom_drugs
    assert "PAZOPANIB" in bom_drugs
    assert "EDICOTINIB" not in bom_drugs  # Blocked hidden-KIT collision

    # Blinded layouts have exact donor counts and every donor receives all arms exactly once
    for skey, exp_donors, exp_arms in [
        ("stage1_melanocyte_safety", 6, 12),
        ("stage2_3d_skin_topical", 6, 6),
        ("stage3_explant_escape_addon", 8, 9),
    ]:
        st = pkg["blinded_plate_designs"][skey]
        assert st["n_donors"] == exp_donors
        assert st["n_arms"] == exp_arms
        all_codes = {r["blind_code"] for r in st["blinded_unblinding_key"]}
        assert len(all_codes) == exp_arms
        for layout in st["donor_matched_layouts"]:
            assert set(layout["well_or_punch_order"]) == all_codes

    md = render_val_niche_sow_markdown(pkg)
    assert "/Users/" not in md
    assert "MAVORIXAFOR" in md
    assert "dispase" in md.lower()


def test_committed_seal33_trophic_rescue_json_and_fig20_svg() -> None:
    """Committed Seal #33 validation JSON, report, and Figure 20 SVG satisfy all invariants in CI."""
    for p in (SEAL33_PREREG, SEAL33_SHA, SEAL33_JSON, SEAL33_MD, FIG20_SVG):
        assert p.exists(), f"Missing Seal #33 artifact: {p}"

    data = json.loads(SEAL33_JSON.read_text(encoding="utf-8"))
    assert data["seal"]["verified"] is True
    assert data["seal"]["protocol_id"] == "PREREG-TROPHIC-RECEPTOR-RESCUE-ACRAL-2026-V1"
    assert data["locked_panels"]["TROPHIC_5g"] == ["KIT", "MET", "EDNRB", "FZD1", "CDH1"]
    assert data["summary"]["gates_total"] == 6
    assert data["summary"]["r5_hcq_negative_control_clean"] is True
    assert data["R6_chembl37_topical_rescue_portfolio"]["passed"] is True
    assert set(data["summary"]["r6_topical_rescue_axes_qualified"]) == {"HTR1A", "PDE4", "ROCK1_2"}

    # Verify ROFLUMILAST & NETARSUDIL pass all 4 R6 criteria
    by_drug = {c["drug"]: c for c in data["R6_chembl37_topical_rescue_portfolio"]["candidates"]}
    assert by_drug["ROFLUMILAST"]["qualified_topical_rescue_addon"] is True
    assert by_drug["NETARSUDIL"]["qualified_topical_rescue_addon"] is True
    assert by_drug["AFAMELANOTIDE"]["qualified_topical_rescue_addon"] is False

    # SVG strict XML and zero private paths
    svg_txt = FIG20_SVG.read_text(encoding="utf-8")
    assert "/Users/" not in svg_txt
    root = ET.fromstring(svg_txt)
    assert root.tag.endswith("svg")
