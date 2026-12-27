"""Unit tests for the pre-registered ChEMBL 37 + Open Targets 26.09 kinome repurposing audit (Seal #25)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from vitiligo.kinome.chembl_repurposing import (
    LICENSE_SUMMARY,
    evaluate_kinome_repurposing,
    load_locked_50_kinases,
    render_repurposing_markdown,
    verify_prereg_seal,
)


def test_prereg25_seal_verifies_and_detects_tampering(tmp_path: Path) -> None:
    """Real Seal #25 verifies cleanly and edits above ## Amendments fail."""
    info = verify_prereg_seal()
    assert info["verified"] is True
    assert info["prereg_id"] == "PREREG-KINOME-CHEMBL-REPURPOSING-2026-V1"
    assert len(info["sealed_sha256"]) == 64

    doc = tmp_path / "p25.md"
    seal = tmp_path / "p25.sha256"
    doc.write_text("# Plan\n\nRule >= 5\n\n## Amendments\n\nNone yet.\n", encoding="utf-8")
    digest = hashlib.sha256(doc.read_bytes()).hexdigest()
    seal.write_text(f"{digest}  p25.md  2026-12-13T00:00:00Z\n", encoding="utf-8")
    assert verify_prereg_seal(doc, seal)["verified"] is True

    doc.write_text(
        "# Plan\n\nRule >= 5\n\n## Amendments\n\n### Amendment 1\nNotes.\n", encoding="utf-8"
    )
    assert verify_prereg_seal(doc, seal)["verified"] is True

    doc.write_text("# Plan\n\nRule >= 2\n\n## Amendments\n\nNone yet.\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Pre-registration seal mismatch"):
        verify_prereg_seal(doc, seal)


def test_load_locked_50_kinases_matches_seal24_counts() -> None:
    """Exactly 50 conserved skin-expressed kinases (9 immune, 26 regen, 15 dual-conflict) load from Seal #24."""
    kinases = load_locked_50_kinases()
    assert len(kinases) == 50
    by_cls = {}
    for k in kinases:
        by_cls[k["triage_class"]] = by_cls.get(k["triage_class"], 0) + 1
    assert by_cls == {
        "AXIS_SELECTIVE_IMMUNE_BARRIER": 9,
        "AXIS_SELECTIVE_REGENERATIVE": 26,
        "DUAL_AXIS_CONFLICT_LIABILITY": 15,
    }


def test_repurposing_gates_safety_topical_and_polypharmacology_reclassification() -> None:
    """Synthetic end-to-end verification of activator exclusion, oncology filter, topical rules, and 50-kinase selectivity."""
    kinases = [
        {
            "kinase_symbol": "MAPK14",
            "kinase_accession": "Q16539",
            "kinase_family": "MAPK",
            "triage_class": "AXIS_SELECTIVE_IMMUNE_BARRIER",
            "immune_barrier_substrates": ["STAT1"],
            "regenerative_tolerance_substrates": [],
            "other_substrates": [],
            "zero_kg_whitespace_substrates": [],
            "seal24_structured_kg_inhibitors": [],
        },
        {
            "kinase_symbol": "GSK3B",
            "kinase_accession": "P49841",
            "kinase_family": "GSK",
            "triage_class": "AXIS_SELECTIVE_REGENERATIVE",
            "immune_barrier_substrates": [],
            "regenerative_tolerance_substrates": ["CTNNB1", "SOX9"],
            "other_substrates": [],
            "zero_kg_whitespace_substrates": [],
            "seal24_structured_kg_inhibitors": [],
        },
        {
            "kinase_symbol": "GRK2",
            "kinase_accession": "P25098",
            "kinase_family": "GRK",
            "triage_class": "AXIS_SELECTIVE_REGENERATIVE",
            "immune_barrier_substrates": [],
            "regenerative_tolerance_substrates": ["EDNRB", "MITF"],
            "other_substrates": ["S1PR1"],
            "zero_kg_whitespace_substrates": [],
            "seal24_structured_kg_inhibitors": [],
        },
        {
            "kinase_symbol": "PRKAA1",
            "kinase_accession": "Q13131",
            "kinase_family": "CAMKL",
            "triage_class": "DUAL_AXIS_CONFLICT_LIABILITY",
            "immune_barrier_substrates": ["IL7R", "STAT1"],
            "regenerative_tolerance_substrates": ["SOX10"],
            "other_substrates": [],
            "zero_kg_whitespace_substrates": ["IL7R"],
            "seal24_structured_kg_inhibitors": [],
        },
    ]

    def _mol(
        cid: str,
        name: str,
        *,
        phase: float = 4.0,
        topical: bool = False,
        withdrawn: bool = False,
        atc: list[str] | None = None,
        mw: float = 380.0,
        alogp: float = 2.8,
        psa: float = 70.0,
        hbd: int = 2,
    ) -> dict[str, object]:
        return {
            "molecule_chembl_id": cid,
            "pref_name": name,
            "max_phase": str(phase),
            "molecule_type": "Small molecule",
            "topical": topical,
            "oral": True,
            "black_box_warning": 0,
            "first_approval": 2015 if phase >= 4.0 else None,
            "withdrawn_flag": withdrawn,
            "atc_classifications": atc or [],
            "molecule_properties": {
                "full_mwt": str(mw),
                "alogp": str(alogp),
                "psa": str(psa),
                "hbd": hbd,
                "qed_weighted": "0.75",
            },
            "molecule_hierarchy": {"parent_chembl_id": cid},
        }

    cache = {
        "chembl_db_version": "ChEMBL_37",
        "chembl_release_date": "2026-05-01",
        "opentargets_version": {"dataVersion": {"year": "26", "month": "09"}},
        "n_total_chembl_phase2_small_molecules_scanned": 100,
        "targets_by_symbol": {
            "MAPK14": {"target_chembl_id": "CHEMBL260"},
            "GSK3B": {"target_chembl_id": "CHEMBL262"},
            "GRK2": {"target_chembl_id": "CHEMBL4079"},
            "PRKAA1": {"target_chembl_id": "CHEMBL1997"},
        },
        "ensembl_by_symbol": {
            "MAPK14": "ENSG1",
            "GSK3B": "ENSG2",
            "GRK2": "ENSG3",
            "PRKAA1": "ENSG4",
        },
        "opentargets_targets": {
            "MAPK14": {
                "chemicalProbes": [
                    {"id": "PROBE_P38", "isHighQuality": True, "mechanismOfAction": "inhibitor"}
                ],
                "safetyLiabilities": [{"event": "hepatotoxicity"}],
                "tractability": [{"modality": "SM", "value": True}],
                "drugAndClinicalCandidates": {"rows": []},
            }
        },
        "chembl_mechanisms_on_50": [
            {
                "molecule_chembl_id": "CHEMBL_IMM",
                "target_chembl_id": "CHEMBL260",
                "action_type": "INHIBITOR",
                "direct_interaction": 1,
            },
            {
                "molecule_chembl_id": "CHEMBL_POLY",
                "target_chembl_id": "CHEMBL260",
                "action_type": "INHIBITOR",
                "direct_interaction": 1,
            },
            {
                "molecule_chembl_id": "CHEMBL_REG",
                "target_chembl_id": "CHEMBL262",
                "action_type": "INHIBITOR",
                "direct_interaction": 1,
            },
            {
                "molecule_chembl_id": "CHEMBL_GRK",
                "target_chembl_id": "CHEMBL4079",
                "action_type": "INHIBITOR",
                "direct_interaction": 1,
            },
            {
                "molecule_chembl_id": "CHEMBL_ONC",
                "target_chembl_id": "CHEMBL260",
                "action_type": "INHIBITOR",
                "direct_interaction": 1,
            },
            {
                "molecule_chembl_id": "CHEMBL_ACT",
                "target_chembl_id": "CHEMBL1997",
                "action_type": "ACTIVATOR",
                "direct_interaction": 1,
            },
        ],
        "chembl_activities_on_50": [
            # CHEMBL_IMM: pure selective MAPK14 inhibitor (pChEMBL 8.2)
            {
                "molecule_chembl_id": "CHEMBL_IMM",
                "target_chembl_id": "CHEMBL260",
                "pchembl_value": "8.2",
            },
            # CHEMBL_POLY: peak MAPK14 (8.0) BUT co-engages GSK3B (7.6, delta 0.4 <= 1.0) -> reclassified to conflict!
            {
                "molecule_chembl_id": "CHEMBL_POLY",
                "target_chembl_id": "CHEMBL260",
                "pchembl_value": "8.0",
            },
            {
                "molecule_chembl_id": "CHEMBL_POLY",
                "target_chembl_id": "CHEMBL262",
                "pchembl_value": "7.6",
            },
            # CHEMBL_REG: clean GSK3B regenerative inhibitor
            {
                "molecule_chembl_id": "CHEMBL_REG",
                "target_chembl_id": "CHEMBL262",
                "pchembl_value": "7.8",
            },
            # CHEMBL_GRK: vascular S1PR1-coupled GRK2 inhibitor
            {
                "molecule_chembl_id": "CHEMBL_GRK",
                "target_chembl_id": "CHEMBL4079",
                "pchembl_value": "7.0",
            },
        ],
        "hit_molecules": {
            "CHEMBL_IMM": _mol("CHEMBL_IMM", "CLEANP38", phase=3.0, topical=True),
            "CHEMBL_POLY": _mol("CHEMBL_POLY", "DIRTYP38", phase=2.0),
            "CHEMBL_REG": _mol("CHEMBL_REG", "TIDEWNT", phase=2.0),
            "CHEMBL_GRK": _mol("CHEMBL_GRK", "GRKDRUG", phase=4.0),
            "CHEMBL_ONC": _mol("CHEMBL_ONC", "CANCERTOX", phase=4.0, atc=["L01EX01"]),
            "CHEMBL_ACT": _mol("CHEMBL_ACT", "AMPKACT", phase=4.0),
        },
        "indications_by_molecule": {
            "CHEMBL_IMM": [{"efo_term": "psoriasis", "max_phase_for_ind": "3.0"}],
            "CHEMBL_POLY": [{"efo_term": "rheumatoid arthritis", "max_phase_for_ind": "2.0"}],
            "CHEMBL_REG": [{"efo_term": "alopecia", "max_phase_for_ind": "2.0"}],
            "CHEMBL_GRK": [{"efo_term": "depression", "max_phase_for_ind": "4.0"}],
            "CHEMBL_ONC": [{"efo_term": "melanoma", "max_phase_for_ind": "4.0"}],
            "CHEMBL_ACT": [{"efo_term": "type 2 diabetes mellitus", "max_phase_for_ind": "4.0"}],
        },
    }

    arms = evaluate_kinome_repurposing(
        kinases, cache, trial_texts=[("NCT00001", "placebo vs tidewnt cream")]
    )
    r1 = arms["arm1_gate_r1_clinical_inventory"]
    r2 = arms["arm2_gate_r2_safety_topical_novelty"]
    r3 = arms["arm3_gate_r3_polypharmacology_selectivity"]

    assert r1["n_distinct_phase2_activators_excluded"] == 1
    assert r2["n_oncology_only_excluded"] == 1
    assert r2["n_non_oncology_derm_viable"] == 4
    assert r2["n_viable_already_in_vitiligo_trials"] == 1  # TIDEWNT matched trial text
    assert r3["n_viable_peak_immune_drugs"] == 2
    assert r3["n_peak_immune_reclassified_to_conflict"] == 1  # DIRTYP38 caught!
    assert r3["peak_immune_conflict_reclassification_pct"] == 50.0
    assert [d["pref_name"] for d in r3["clean_immune_topical_novel_candidates"]] == ["CLEANP38"]
    assert [d["pref_name"] for d in r3["vascular_grk_s1pr1_viable_candidates"]] == ["GRKDRUG"]

    md = render_repurposing_markdown(
        {
            "preregistration": {
                "prereg_id": "PREREG-TEST",
                "sealed_sha256": "b" * 64,
                "sealed_utc": "2026-12-13T00:00:00Z",
            },
            "upstream_versions": {
                "chembl_db_version": "ChEMBL_37",
                "chembl_release_date": "2026-05-01",
                "local_vitiligo_trials_count": 1,
            },
            **arms,
        }
    )
    assert LICENSE_SUMMARY in md
    assert "CLEANP38" in md
    assert "VASCULAR_GRK_S1PR1_PLEIOTROPY" in md


def test_committed_kinome_repurposing_artifact_contract() -> None:
    """Committed Seal #25 JSON carries strict license boundaries and passing R1/R2/R3 gates."""
    root = Path(__file__).resolve().parents[2]
    artifact = root / "docs" / "kinome" / "data" / "kinome-chembl-repurposing-validation.json"
    data = json.loads(artifact.read_text(encoding="utf-8"))

    assert data["preregistration"]["verified"] is True
    assert data["license"]["excluded_from_apache_kg"] is True
    assert data["license"]["causal_ladder_rung"] == "in_silico_repurposing_hypothesis"
    assert "CC BY-NC 4.0" in data["license"]["summary"]

    r1 = data["arm1_gate_r1_clinical_inventory"]
    assert r1["verdict"] == "KINOME_CLINICAL_REPURPOSING_GAP_CONFIRMED"
    assert r1["r1_pass"] is True
    assert r1["n_mapped_to_chembl_single_protein"] == 50
    assert r1["n_kinases_with_phase2_inhibitor"] >= 40

    r2 = data["arm2_gate_r2_safety_topical_novelty"]
    assert r2["verdict"] == "NON_ONCOLOGY_TOPICAL_CANDIDATES_IDENTIFIED"
    assert r2["r2_pass"] is True
    assert r2["n_oncology_only_excluded"] >= 30

    r3 = data["arm3_gate_r3_polypharmacology_selectivity"]
    assert r3["verdict"] == "CLEAN_AXIS_SELECTIVE_PORTFOLIO_FOUND"
    assert r3["r3_pass"] is True
    assert r3["n_clean_immune_strict_zero_oncology"] >= 5
    assert r3["n_clean_regen_strict_zero_oncology"] >= 5
    clean_imm_names = {d["pref_name"] for d in r3["clean_immune_topical_novel_candidates"]}
    assert {"BMS-582949", "LOSMAPIMOD", "ARRY-797"}.issubset(clean_imm_names)
    clean_reg_names = {d["pref_name"] for d in r3["clean_regen_topical_novel_candidates"]}
    assert {"NETARSUDIL", "RIPASUDIL", "TIDEGLUSIB", "INDIRUBIN"}.issubset(clean_reg_names)
    dual_names = {d["pref_name"] for d in r3["dual_conflict_viable_topical_candidates"]}
    assert {"SOTRASTAURIN", "RUBOXISTAURIN"}.issubset(dual_names)


def test_kinome_figure_svg_well_formed_and_matches_committed() -> None:
    """Pure-Python 3-panel kinome SVG parses as strict XML and matches the committed figure."""
    import importlib.util
    import xml.etree.ElementTree as ET

    root = Path(__file__).resolve().parents[2]
    script_path = root / "scripts" / "kinome" / "make_kinome_figure.py"
    spec = importlib.util.spec_from_file_location("make_kinome_figure", script_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    generated = mod.build_kinome_svg()
    committed_path = (
        root / "docs" / "kinome" / "figures" / "fig_kinome_signaling_and_repurposing.svg"
    )
    committed = committed_path.read_text(encoding="utf-8")
    assert generated == committed

    elem = ET.fromstring(committed)
    assert elem.tag.endswith("svg")
    assert "BMS-582949" in committed
    assert "Sotrastaurin" in committed
    assert "CC BY-NC 4.0" in committed
