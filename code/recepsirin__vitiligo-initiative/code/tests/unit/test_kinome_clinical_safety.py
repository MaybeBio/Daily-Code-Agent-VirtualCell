"""Unit tests for deterministic ClinicalTrials.gov v2 AE safety audit across 18 Kinome leads."""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.kinome.clinical_safety_audit import (
    DRUG_QUERY_ALIASES,
    audit_drug_posted_aes,
    classify_kinome_event_group,
    is_aggregate_event_group,
)

ROOT = Path(__file__).resolve().parent.parent.parent
CLINICAL_AE_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-clinical-safety-audit.json"


def test_is_aggregate_event_group_detects_totals_and_combined_arms() -> None:
    assert is_aggregate_event_group("Total", "") is True
    assert is_aggregate_event_group("All Treated Subjects", "") is True
    assert (
        is_aggregate_event_group(
            "A and B Comb (C)",
            "A combined data for eligible participants from arm A and arm B were presented.",
        )
        is True
    )
    assert is_aggregate_event_group("Overall Study Population", "Single arm") is False
    assert is_aggregate_event_group("Losmapimod 7.5 mg (A)", "Oral losmapimod") is False


def test_classify_kinome_event_group_handles_real_ctgov_edge_cases() -> None:
    los_aliases = DRUG_QUERY_ALIASES["LOSMAPIMOD"]
    assert (
        classify_kinome_event_group(
            "Placebo (P)", "Placebo matching Losmapimod 7.5 mg", los_aliases
        )
        == "control"
    )
    assert (
        classify_kinome_event_group(
            "Part A: Placebo-controlled Treatment Period: Losmapimod",
            "Participants received Losmapimod 15 mg BID",
            los_aliases,
        )
        == "active"
    )
    assert (
        classify_kinome_event_group(
            "Part A: Placebo-controlled Treatment Period: Placebo",
            "Participants received matching placebo BID",
            los_aliases,
        )
        == "control"
    )

    net_aliases = DRUG_QUERY_ALIASES["NETARSUDIL"]
    assert (
        classify_kinome_event_group("AR-13324 Ophthalmic Solution Vehicle", "", net_aliases)
        == "control"
    )
    assert (
        classify_kinome_event_group(
            "AR-13324 Ophthalmic Solution 0.02% & Placebo",
            "1 drop AR-13324 PM and 1 drop placebo AM",
            net_aliases,
        )
        == "active"
    )
    assert (
        classify_kinome_event_group(
            "Netarsudil Ophthalmic Solution 0.02% and Netarsudil Ophthalmic Solution Vehicle",
            "1 drop netarsudil PM and 1 drop vehicle AM",
            net_aliases,
        )
        == "active"
    )
    assert (
        classify_kinome_event_group(
            "Ripasudil Hydrochloride Hydrate Ophthalmic Solution 0.4%", "", net_aliases
        )
        == "control"
    )
    assert (
        classify_kinome_event_group("PG324 Ophthalmic Solution 0.02%", "", net_aliases) == "active"
    )
    assert classify_kinome_event_group("Timolol 0.5%", "", net_aliases) == "control"

    ind_aliases = DRUG_QUERY_ALIASES["INDIRUBIN"]
    assert classify_kinome_event_group("Indigo Naturalis Oil Extract", "", ind_aliases) == "active"
    assert classify_kinome_event_group("Calcipotriol Solution", "", ind_aliases) == "control"

    bard_aliases = DRUG_QUERY_ALIASES["BARDOXOLONE METHYL"]
    assert (
        classify_kinome_event_group(
            "Part 1 Period of Part 1: Dose-Ranging Placebo 5 mg/Part 2: Bardoxolone Methyl 5 mg",
            "Part 1 placebo",
            bard_aliases,
        )
        == "control"
    )
    assert (
        classify_kinome_event_group(
            "Part 2 Period of Part 1: Dose-Ranging Placebo 5 mg/Part 2: Bardoxolone Methyl 5 mg",
            "Part 2 active",
            bard_aliases,
        )
        == "active"
    )
    assert (
        classify_kinome_event_group("Prior Placebo to Bardoxolone Methyl", "", bard_aliases)
        == "active"
    )


def test_audit_drug_flags_oncology_and_separates_ocular_from_cutaneous() -> None:
    fake_studies = [
        {
            "nct_id": "NCT99999999",
            "conditions": ["Uveal Melanoma"],
            "adverseEventsModule": {
                "eventGroups": [
                    {
                        "id": "EG000",
                        "title": "AEB071 + MEK162",
                        "description": "",
                        "seriousNumAtRisk": 20,
                        "seriousNumAffected": 10,
                        "deathsNumAffected": 0,
                    }
                ],
                "seriousEvents": [],
                "otherEvents": [
                    {
                        "term": "Instillation Site Erythema",
                        "stats": [{"groupId": "EG000", "numAffected": 5}],
                    },
                    {
                        "term": "Rash",
                        "stats": [{"groupId": "EG000", "numAffected": 12}],
                    },
                ],
            },
        }
    ]
    res = audit_drug_posted_aes(
        "SOTRASTAURIN",
        fake_studies,
        peak_kinase="PRKCD",
        seal25_axis="POLYPHARMACOLOGY_DUAL_AXIS_CONFLICT",
    )
    assert res["n_oncology_trials"] == 1
    assert any(f.startswith("ONCOLOGY_TRIAL_CONFOUNDED") for f in res["safety_flags"])
    assert res["active_ae_event_counts"]["ocular_local_tolerability"] == 5
    assert res["active_ae_event_counts"]["cutaneous_rash_dermatitis"] == 12


def test_committed_clinical_safety_json_contract() -> None:
    assert CLINICAL_AE_JSON.is_file()
    data = json.loads(CLINICAL_AE_JSON.read_text(encoding="utf-8"))
    assert data["license"]["excluded_from_apache_kg"] is True
    s = data["summary"]
    assert s["n_leads_audited"] == 18
    assert s["n_leads_with_posted_ctgov_ae"] == 13
    assert s["unique_posted_trials_audited"] == 69
    assert s["total_active_participants_at_risk"] >= 11000
    assert s["total_control_participants_at_risk"] >= 7000
    assert s["total_control_pigmentation_or_vitiligo_events"] == 0
    by_name = {r["pref_name"]: r for r in data["drug_safety_profiles"]}
    assert by_name["NETARSUDIL"]["active_ae_event_counts"]["hepatic_lft_elevation"] == 0
    assert by_name["NETARSUDIL"]["active_ae_event_counts"]["pigmentation_or_vitiligo"] == 0
    assert by_name["RIPASUDIL"]["active_ae_event_counts"]["hepatic_lft_elevation"] == 0
    assert by_name["INDIRUBIN"]["active_at_risk"] == 33
    assert by_name["INDIRUBIN"]["control_at_risk"] == 33
    assert by_name["SOTRASTAURIN"]["n_oncology_trials"] == 1
