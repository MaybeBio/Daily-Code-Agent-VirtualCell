"""Unit tests for the deterministic validation, seal, mechanism, and safety ledger."""

from __future__ import annotations

from pathlib import Path

from vitiligo.reports.validation_ledger import build_validation_ledger, verify_preregistration_seals


def test_verify_preregistration_seals_all_34_pass() -> None:
    seals = verify_preregistration_seals()
    assert len(seals) == 34
    assert all(s["verified"] is True for s in seals), [s for s in seals if not s["verified"]]


def test_build_validation_ledger_populates_all_sections() -> None:
    ledger = build_validation_ledger()
    assert ledger["seals"]["total"] == 34
    assert ledger["seals"]["verified"] == 34
    assert ledger["seals"]["all_verified"] is True
    assert ledger["mechanisms"]["total"] == 6
    by_mech = {m["id"]: m for m in ledger["mechanisms"]["records"]}
    assert by_mech["trm-il15-relapse"]["support_reaches"] == "perturbation_in_animal"
    assert by_mech["follicular-reservoir-limits-repigmentation"]["support_reaches"] == "association"
    assert by_mech["gamma-c-redundancy-il7-escape"]["support_reaches"] == "human_genetics"
    assert (
        by_mech["laminin332-melanocyte-dedifferentiation"]["support_reaches"]
        == "perturbation_in_vitro"
    )
    assert all(m["support_reaches_label"] != "—" for m in ledger["mechanisms"]["records"])

    audits = ledger["biomarker_and_perturbation_audits"]
    assert len(audits) == 23
    for audit in audits:
        assert audit["verdict"], f"missing verdict in {audit['id']}"
        assert "None" not in audit["summary"], f"None leaked into summary of {audit['id']}"
    by_audit = {a["id"]: a for a in audits}
    assert "69.4x" in by_audit["PREREG-MULTI-CONTEXT-HUMAN-2026-V1"]["summary"]
    assert "0/2160 public" in by_audit["PREREG-MULTI-CONTEXT-HUMAN-2026-V1"]["summary"]
    assert "AUROC=1.000" in by_audit["PREREG-MELANOCYTE-STAGING-PHENOL-2026-V1"]["summary"]
    assert "AUROC=1.000" in by_audit["PREREG-LINEAGE-BLISTER-TRM-SPECIFICITY-2026-V1"]["summary"]
    assert "10/12" in by_audit["PREREG-LINEAGE-BLISTER-TRM-SPECIFICITY-2026-V1"]["summary"]
    assert "12/12 up" in by_audit["PREREG-MITF-NICHE-UVB-VITILIGO-2026-V1"]["summary"]
    assert "+0.397" in by_audit["PREREG-MITF-NICHE-UVB-VITILIGO-2026-V1"]["summary"]
    assert "0.894" in by_audit["PREREG-HUMAN-TRM-SCRNA-FLUOXETINE-MICROBIOME-2026-V1"]["summary"]
    assert "+1.51" in by_audit["PREREG-HUMAN-TRM-SCRNA-FLUOXETINE-MICROBIOME-2026-V1"]["summary"]
    assert "10.8x" in by_audit["PREREG-PMEL-SCTRM-TOLERANCE-UVB-CANINE-2026-V1"]["summary"]
    assert "+2.03" in by_audit["PREREG-PMEL-SCTRM-TOLERANCE-UVB-CANINE-2026-V1"]["summary"]
    assert "12/12 core genes >=1 CPM" in by_audit["PREREG-MCSC-2026-V1"]["summary"]
    assert "+6.17" in by_audit["PREREG-MCSC-2026-V1"]["summary"]
    assert "3.50e-10" in by_audit["PREREG-MCSC-2026-V1"]["summary"]
    assert (
        by_audit["PREREG-TRM-SC-DECONV-2026-V1"]["verdict"]
        == "ENDOTHELIAL_CONFOUNDING_CONFIRMED_NO_RESCUE / MCSC_SC_REPLICATED"
    )
    assert (
        "0.944 whole-skin / 0.972 epi proxy" in by_audit["PREREG-TRM-SC-DECONV-2026-V1"]["summary"]
    )
    assert (
        by_audit["PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1"]["verdict"]
        == "AF_KINOME_VITILIGO_CALIBRATED / HUMAN_MOUSE_KINOME_CONSERVED"
    )
    assert by_audit["PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1"]["license"] == "CC BY-NC 4.0"
    assert (
        "CLEAN_AXIS_SELECTIVE_PORTFOLIO_FOUND"
        in by_audit["PREREG-KINOME-CHEMBL-REPURPOSING-2026-V1"]["verdict"]
    )
    assert (
        "SC1_VASCULAR_CONTROL_CAUGHT"
        in by_audit["PREREG-KINOME-SINGLECELL-SPATIAL-CORESIDENCY-2026-V1"]["verdict"]
    )
    assert (
        "3D_PHOSPHOSITE_EXPOSURE_ENRICHED"
        in by_audit["PREREG-KINOME-STRUCTURE-GENETICS-ESCAPE-2026-V1"]["verdict"]
    )
    assert "6/9 GATES PASS" in by_audit["PREREG-EMBEDDINGGEMMA-BIOMED-VITILIGO-2026-V1"]["verdict"]
    assert "HAI-DEF" in by_audit["PREREG-EMBEDDINGGEMMA-BIOMED-VITILIGO-2026-V1"]["license"]
    assert (
        "COMPUTATIONAL_RESCUE_INSUFFICIENT_SEPARATION_REQUIRED"
        in by_audit["PREREG-BIOPSY-COMPARTMENT-DECONV-GSE311770-2026-V1"]["verdict"]
    )
    assert (
        "5/6 PRIMARY PASS"
        in by_audit["PREREG-HUMAN-GENETICS-DRUGGABILITY-SAFETY-NICHE-2026-V1"]["verdict"]
    )
    assert (
        "0/6,350" in by_audit["PREREG-HUMAN-GENETICS-DRUGGABILITY-SAFETY-NICHE-2026-V1"]["summary"]
    )
    assert (
        "6/6 PRIMARY PASS"
        in by_audit["PREREG-TOPICAL-PERMEATION-POTENCY-KIT-SELECTIVITY-2026-V1"]["verdict"]
    )
    assert (
        "LINIFANIB"
        in by_audit["PREREG-TOPICAL-PERMEATION-POTENCY-KIT-SELECTIVITY-2026-V1"]["summary"]
    )
    assert "2/6 STRICT PASS" in by_audit["PREREG-TROPHIC-RECEPTOR-RESCUE-ACRAL-2026-V1"]["verdict"]
    assert "ROFLUMILAST" in by_audit["PREREG-TROPHIC-RECEPTOR-RESCUE-ACRAL-2026-V1"]["summary"]
    assert (
        "5/5 PRIMARY PASS"
        in by_audit["PREREG-TOPICAL-COFORMULATION-EXPOSURE-SAFETY-2026-V1"]["verdict"]
    )
    assert (
        "CES2 105.2" in by_audit["PREREG-TOPICAL-COFORMULATION-EXPOSURE-SAFETY-2026-V1"]["summary"]
    )

    assert ledger["outcome1_activity_audit"] is not None
    assert (
        ledger["outcome1_activity_audit"]["all_registries"]["activity_trials_interventional"] == 83
    )
    assert ledger["outcome4_safety_audit"] is not None
    assert ledger["outcome4_safety_audit"]["n_trials_with_posted_ae"] == 30
    assert ledger["retrieval_benchmark"] is not None


def test_build_validation_ledger_degrades_gracefully_on_empty_root(tmp_path: Path) -> None:
    ledger = build_validation_ledger(root=tmp_path)
    assert ledger["seals"]["total"] == 34
    assert ledger["seals"]["verified"] == 0
    assert ledger["seals"]["all_verified"] is False
    assert ledger["mechanisms"]["total"] == 0
    assert ledger["biomarker_and_perturbation_audits"] == []
    assert ledger["outcome1_activity_audit"] is None
    assert ledger["outcome4_safety_audit"] is None
