"""Unit tests for deterministic CT.gov vitiligo safety audit (Outcome 4)."""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from vitiligo.reports.safety_audit import (
    audit_vitiligo_safety_db,
    classify_aesi_term,
    classify_arm_role,
    classify_exposure_period,
    extract_trial_safety,
    is_total_group,
)


def test_total_group_detection_and_role_classification() -> None:
    assert is_total_group("Total")
    assert is_total_group("  Overall ")
    assert not is_total_group("Ruxolitinib Cream 1.5% BID")

    assert classify_arm_role("Vehicle Cream BID") == "control"
    assert classify_arm_role("Placebo Period 1") == "control"
    # Switch / re-exposure arms must classify as active, not pure placebo
    assert classify_arm_role("Placebo Period 1, Then Upa 11 mg Period 2") == "active"
    assert classify_arm_role("Placebo (Double-blind) / MK-6194 3 mg Q2W (Extension)") == "active"
    assert classify_arm_role("Ruxolitinib Cream 1.5% BID") == "active"


def test_exposure_period_separation() -> None:
    assert classify_exposure_period("NCT04052425", "Ruxolitinib Cream 1.5% BID") == (
        "primary_controlled"
    )
    assert classify_exposure_period("NCT04530344", "Ruxolitinib 1.5% Cream BID") == (
        "extension_or_uncontrolled"
    )
    assert classify_exposure_period("NCT05247489", "Ruxolitinib 1.5% Cream BID") == (
        "extension_or_uncontrolled"
    )
    assert classify_exposure_period("NCT03715829", "Extension (EXT) PF-06700841") == (
        "extension_or_uncontrolled"
    )
    assert classify_exposure_period("NCT03715829", "EX PF-06651600 200mg-50mg QD") == (
        "extension_or_uncontrolled"
    )
    assert classify_exposure_period("NCT04927975", "Upa 22 mg Period 1") == "primary_controlled"
    assert (
        classify_exposure_period("NCT04927975", "Upa 11 mg Period 1, Then Upa 11 mg Period 2")
        == "extension_or_uncontrolled"
    )


def test_aesi_term_classification() -> None:
    assert classify_aesi_term("DEATH") == ["death"]
    assert classify_aesi_term("ISCHAEMIC STROKE") == ["mace_or_cv"]
    assert classify_aesi_term("Acute myocardial infarction") == ["mace_or_cv"]
    assert classify_aesi_term("INVASIVE LOBULAR BREAST CARCINOMA") == ["malignancy"]
    assert classify_aesi_term("Disseminated varicella zoster virus infection") == [
        "serious_infection_or_zoster"
    ]
    assert classify_aesi_term("Pulmonary embolism") == ["vte_thromboembolism"]
    assert classify_aesi_term("Tibia fracture") == []


def test_extract_trial_safety_skips_total_and_extracts_aesi() -> None:
    study = {
        "protocolSection": {
            "identificationModule": {"briefTitle": "Synthetic Oral JAK Trial"},
            "statusModule": {"overallStatus": "COMPLETED"},
            "designModule": {"phases": ["PHASE2"]},
            "conditionsModule": {"conditions": ["Vitiligo"]},
        },
        "resultsSection": {
            "adverseEventsModule": {
                "frequencyThreshold": "5",
                "eventGroups": [
                    {
                        "id": "EG000",
                        "title": "Placebo Period 1",
                        "deathsNumAffected": 0,
                        "deathsNumAtRisk": 40,
                        "seriousNumAffected": 1,
                        "seriousNumAtRisk": 40,
                        "otherNumAffected": 10,
                        "otherNumAtRisk": 40,
                    },
                    {
                        "id": "EG001",
                        "title": "Upa 22 mg Period 1",
                        "deathsNumAffected": 1,
                        "deathsNumAtRisk": 43,
                        "seriousNumAffected": 3,
                        "seriousNumAtRisk": 43,
                        "otherNumAffected": 23,
                        "otherNumAtRisk": 43,
                    },
                    {
                        "id": "EG002",
                        "title": "Total",
                        "deathsNumAffected": 1,
                        "deathsNumAtRisk": 83,
                        "seriousNumAffected": 4,
                        "seriousNumAtRisk": 83,
                        "otherNumAffected": 33,
                        "otherNumAtRisk": 83,
                    },
                ],
                "seriousEvents": [
                    {
                        "term": "DEATH",
                        "stats": [
                            {"groupId": "EG001", "numAffected": 1, "numAtRisk": 43},
                            {"groupId": "EG002", "numAffected": 1, "numAtRisk": 83},
                        ],
                    },
                    {
                        "term": "COVID-19 PNEUMONIA",
                        "stats": [{"groupId": "EG001", "numAffected": 1, "numAtRisk": 43}],
                    },
                ],
                "otherEvents": [],
            }
        },
    }
    groups, hits, meta = extract_trial_safety("NCT04927975", study)
    assert len(groups) == 2  # Total row dropped
    assert meta["frequency_threshold_pct"] == 5.0
    assert len(hits) == 2  # Total row stats dropped automatically
    assert {h.category for h in hits} == {"death", "serious_infection_or_zoster"}


def test_audit_vitiligo_safety_db_end_to_end(tmp_path: Path) -> None:
    db = tmp_path / "test.db"
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE trials (source TEXT, source_id TEXT, raw_metadata TEXT)")
    payload = {
        "study": {
            "protocolSection": {
                "identificationModule": {"briefTitle": "Topical Ruxolitinib Test"},
                "statusModule": {"overallStatus": "COMPLETED"},
                "designModule": {"phases": ["PHASE3"]},
                "conditionsModule": {"conditions": ["Nonsegmental Vitiligo"]},
            },
            "resultsSection": {
                "adverseEventsModule": {
                    "frequencyThreshold": "5",
                    "eventGroups": [
                        {
                            "id": "EG000",
                            "title": "Vehicle Cream BID",
                            "deathsNumAffected": 0,
                            "deathsNumAtRisk": 100,
                            "seriousNumAffected": 0,
                            "seriousNumAtRisk": 100,
                            "otherNumAffected": 5,
                            "otherNumAtRisk": 100,
                        },
                        {
                            "id": "EG001",
                            "title": "Ruxolitinib Cream 1.5% BID",
                            "deathsNumAffected": 0,
                            "deathsNumAtRisk": 200,
                            "seriousNumAffected": 4,
                            "seriousNumAtRisk": 200,
                            "otherNumAffected": 15,
                            "otherNumAtRisk": 200,
                        },
                    ],
                    "seriousEvents": [
                        {
                            "term": "Prostate cancer",
                            "stats": [{"groupId": "EG001", "numAffected": 1, "numAtRisk": 200}],
                        }
                    ],
                    "otherEvents": [],
                }
            },
        }
    }
    non_vit = {
        "study": {
            "protocolSection": {"conditionsModule": {"conditions": ["Psoriasis"]}},
            "resultsSection": {
                "adverseEventsModule": {"eventGroups": [{"id": "EG0", "title": "A"}]}
            },
        }
    }
    con.execute(
        "INSERT INTO trials VALUES (?, ?, ?)", ("CTGOV", "NCT04052425", json.dumps(payload))
    )
    con.execute(
        "INSERT INTO trials VALUES (?, ?, ?)", ("CTGOV", "NCT99999999", json.dumps(non_vit))
    )
    con.commit()
    con.close()

    res = audit_vitiligo_safety_db(db)
    assert res["n_vitiligo_trials_with_posted_ae"] == 1
    assert res["n_targeted_immunomodulator_trials"] == 1
    assert res["aesi_counts_by_modality"] == {"topical_jak": {"malignancy": 1}}
    active_row = next(
        r
        for r in res["pooled_summary"]
        if r["modality"] == "topical_jak" and r["arm_role"] == "active"
    )
    assert active_row["sae_affected"] == 4
    assert active_row["sae_at_risk"] == 200
    assert active_row["sae_rate_pct"] == 2.0
