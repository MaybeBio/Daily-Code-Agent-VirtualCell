"""Unit tests for vitiligo.trials.matcher (eligibility parsing, age bounds, dedup, geography)."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from vitiligo.trials.matcher import (
    format_age_range,
    match_trials,
    normalize_country,
    parse_age_bound,
    parse_eligibility_profile,
    parse_euctis_age_group,
    region_of_country,
)

ROOT = Path(__file__).resolve().parent.parent.parent


def test_parse_age_bound_handles_clinical_registry_traps() -> None:
    """Critical edge cases: '65+' as max_age and '0 N/A (No limit)' mean NO upper limit."""
    assert parse_age_bound("18 Years", is_max=False) == (18.0, "exact")
    assert parse_age_bound("6 Months", is_max=False) == (0.5, "exact")
    assert parse_age_bound(">= 12age old", is_max=False) == (12.0, "exact")
    assert parse_age_bound("15years-old", is_max=False) == (15.0, "exact")
    assert parse_age_bound("18 Year(s)", is_max=False) == (18.0, "exact")
    assert parse_age_bound("no limit", is_max=False) == (None, "no_limit")
    assert parse_age_bound(None, is_max=False) == (None, "unspecified")

    # CRITICAL: max_age "65+" and "0 N/A (No limit)" must NEVER cap adults at 65 or 0!
    assert parse_age_bound("65+", is_max=True) == (None, "no_limit")
    assert parse_age_bound("0 N/A (No limit)", is_max=True) == (None, "no_limit")
    assert parse_age_bound("N/A (No limit)", is_max=True) == (None, "no_limit")
    assert parse_age_bound("Not applicable", is_max=True) == (None, "no_limit")
    assert parse_age_bound("75 Years", is_max=True) == (75.0, "exact")
    assert parse_age_bound("11 Years", is_max=True) == (11.0, "exact")

    assert format_age_range(18.0, "exact", None, "no_limit") == "18+ years"
    assert format_age_range(6.0, "exact", 11.0, "exact") == "6\u201311 years"
    assert format_age_range(None, "unspecified", None, "unspecified") == (
        "Age not specified in registry"
    )


def test_parse_euctis_age_group_enum() -> None:
    assert parse_euctis_age_group("18-64 years, 65+ years") == (18.0, "exact", None, "no_limit")
    assert parse_euctis_age_group("18-64 years") == (18.0, "exact", 64.0, "exact")
    assert parse_euctis_age_group("0-17 years") == (0.0, "exact", 17.0, "exact")
    assert parse_euctis_age_group("0-17 years, 18-64 years, 65+ years") == (
        0.0,
        "exact",
        None,
        "no_limit",
    )


def test_eligibility_parser_avoids_exclusion_and_hyphen_traps() -> None:
    """Exclusion-criteria segmental mentions and 'non- segmental' spaces never cause false matches."""
    # Trap 1: Non-segmental trial explicitly EXCLUDING segmental vitiligo
    nsv_only = parse_eligibility_profile(
        "Phase 3 Study of Drug X in Non-Segmental Vitiligo",
        "Inclusion Criteria:\n1. Adults >= 18 years with non-segmental vitiligo.\n\n"
        "Exclusion Criteria:\n1. Segmental vitiligo or mixed vitiligo.\n2. Active infection.",
    )
    assert nsv_only["subtype"] == "non_segmental"
    assert nsv_only["has_exclusion_section"] is True

    # Trap 2: Space after hyphen ("non- segmental") must NOT match standalone "segmental"
    hyphen_space = parse_eligibility_profile(
        "Treatment of progressive non- segmental vitiligo",
        "1. Clinically diagnosed cases of progressive non- segmental vitiligo >= 5% BSA.",
    )
    assert hyphen_space["subtype"] == "non_segmental"
    assert hyphen_space["activity"] == "active_progressive"

    # Trap 3: Stable vitiligo excluding active/progressive vitiligo
    stable_only = parse_eligibility_profile(
        "Cell Suspension Grafting in Stable Vitiligo",
        "Inclusion Criteria:\n- Stable vitiligo for at least 6 months (no active progression).\n"
        "Exclusion Criteria:\n- Active vitiligo or unstable vitiligo.\n- Segmental vitiligo.",
    )
    assert stable_only["subtype"] == "non_segmental"
    assert stable_only["activity"] == "stable"

    # Both segmental and non-segmental explicitly enrolled
    both = parse_eligibility_profile(
        "Autologous Grafting in Vitiligo",
        "Inclusion Criteria:\n- Segmental and non-segmental vitiligo stable for 6 months.",
    )
    assert both["subtype"] == "both"
    assert both["activity"] == "stable"

    # Segmental-only study
    seg_only = parse_eligibility_profile(
        "Sensory Nerve Study in Segmental Vitiligo",
        "1. Patients who meet diagnostic criteria for segmental vitiligo.",
    )
    assert seg_only["subtype"] == "segmental"


def test_match_trials_never_silently_drops_unspecified_bounds() -> None:
    """Trials with unspecified age/subtype remain visible unless the user opts out."""
    sample: list[dict[str, Any]] = [
        {
            "id": "NCT1",
            "countries": ["United States"],
            "open_sites": [
                {
                    "facility": "Mayo Clinic",
                    "city": "Rochester",
                    "state": "Minnesota",
                    "country": "United States",
                    "status": "Recruiting",
                }
            ],
            "min_age_years": 6.0,
            "min_age_kind": "exact",
            "max_age_years": 11.0,
            "max_age_kind": "exact",
            "subtype": "non_segmental",
            "activity": "unspecified",
            "study_kind": "Interventional",
            "freshness": "recent",
            "status": "Recruiting",
            "groups": ["JAK inhibitor"],
        },
        {
            "id": "NCT2",
            "countries": ["United States"],
            "open_sites": [],
            "min_age_years": None,
            "min_age_kind": "unspecified",
            "max_age_years": None,
            "max_age_kind": "unspecified",
            "subtype": "unspecified",
            "activity": "unspecified",
            "study_kind": "Interventional",
            "freshness": "recent",
            "status": "Recruiting",
            "groups": ["Phototherapy & laser"],
        },
    ]

    # Age 10 matches NCT1 (confirmed) AND NCT2 (unspecified) when include_unspecified_age=True
    res = match_trials(sample, country="United States", age=10)
    assert [(r["id"], r["match_meta"]["age_match"]) for r in res] == [
        ("NCT1", "confirmed"),
        ("NCT2", "unspecified"),
    ]

    # Age 35 excludes NCT1 (max 11) but retains NCT2 (unspecified)
    res_35 = match_trials(sample, country="United States", age=35)
    assert [r["id"] for r in res_35] == ["NCT2"]

    # Strict mode excludes unspecified age
    res_35_strict = match_trials(
        sample, country="United States", age=35, include_unspecified_age=False
    )
    assert res_35_strict == []

    # City search finds Mayo Clinic Rochester site
    res_city = match_trials(sample, location_query="rochester")
    assert len(res_city) == 1 and res_city[0]["id"] == "NCT1"
    assert len(res_city[0]["match_meta"]["matching_open_sites"]) == 1


def test_country_normalization_and_committed_audit_artifacts() -> None:
    assert normalize_country("Turkey (Türkiye)") == "Turkey"
    assert region_of_country("Turkey") == "Middle East & North Africa"
    assert region_of_country("United States") == "North America"

    audit_path = ROOT / "docs" / "safety-access" / "data" / "trial-access-geography-audit.json"
    svg_path = ROOT / "docs" / "safety-access" / "figures" / "fig_trial_access_geography.svg"
    assert audit_path.is_file()
    assert svg_path.is_file()

    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    sm = audit["summary"]
    assert sm["total_open_enrollment"] >= 200
    assert sm["non_ctgov_open"] > sm["ctgov_open"]
    assert all(c["region"] != "Other / Unmapped" for c in audit["by_country"])

    root_svg = ET.parse(svg_path).getroot()
    assert root_svg.tag.endswith("svg")


def test_build_trial_finder_payload_from_local_db() -> None:
    """When populated data/vitiligo.db is present locally, full export matches invariants."""
    db_path = ROOT / "data" / "vitiligo.db"
    if not db_path.is_file() or db_path.stat().st_size < 1_000_000:
        import pytest

        pytest.skip("populated data/vitiligo.db not present in lightweight CI environment")

    from sqlmodel import Session, select

    from vitiligo.storage import Trial, get_engine
    from vitiligo.trials.matcher import build_trial_finder_payload

    with Session(get_engine(), expire_on_commit=False) as session:
        trials = list(session.exec(select(Trial)))

    payload = build_trial_finder_payload(trials)
    sm = payload["summary"]
    assert sm["total_open_enrollment"] == sm["recruiting"] + sm["not_yet_recruiting"]
    assert sm["total_open_enrollment"] == sm["recent_2024_plus"] + sm["verify_stale_pre_2024"]
    assert sm["total_open_enrollment"] == sm["ctgov_open"] + sm["non_ctgov_open"]
    assert all(c["region"] != "Other / Unmapped" for c in payload["geography_audit"]["by_country"])
    # Verify EU CTIS MitOxyVit twin merged cleanly onto NCT07557693
    mito = [r for r in payload["trials"] if r["id"] == "NCT07557693"]
    assert len(mito) == 1
    assert any(lr["id"] == "2025-524709-34-00" for lr in mito[0]["linked_records"])
    assert not any(r["id"] == "2025-524709-34-00" for r in payload["trials"])
    # Verify zero closed sites leak into open_sites
    for r in payload["trials"]:
        for site in r["open_sites"]:
            assert site["status"] in {"Recruiting", "Not yet recruiting", "Unspecified"}
