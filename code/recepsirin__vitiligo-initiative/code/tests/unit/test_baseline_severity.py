"""Unit tests for ClinicalTrials.gov arm-level baseline severity extraction."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from vitiligo.reports.baseline_severity import (
    ArmBaselineSeverity,
    classify_baseline_metric,
    parse_ctgov_baseline_severity,
    resolve_baseline_severity,
    summarize_baseline_severity,
    write_baseline_severity_csv,
)


def _study(
    *,
    nct_id: str = "NCT00000001",
    conditions: list[str] | None = None,
    interventions: list[dict[str, Any]] | None = None,
    bm_groups: list[dict[str, Any]] | None = None,
    bm_measures: list[dict[str, Any]] | None = None,
    bm_denoms: list[dict[str, Any]] | None = None,
    outcomes: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    protocol: dict[str, Any] = {
        "identificationModule": {"nctId": nct_id, "briefTitle": "Vitiligo Study"},
        "armsInterventionsModule": {
            "interventions": interventions
            or [{"type": "DRUG", "name": "Ruxolitinib Cream", "description": "Topical cream"}]
        },
    }
    if conditions is not None:
        protocol["conditionsModule"] = {"conditions": conditions}
    results: dict[str, Any] = {}
    if bm_groups is not None or bm_measures is not None:
        results["baselineCharacteristicsModule"] = {
            "groups": bm_groups or [],
            "denoms": bm_denoms or [],
            "measures": bm_measures or [],
        }
    if outcomes is not None:
        results["outcomeMeasuresModule"] = {"outcomeMeasures": outcomes}
    return {"protocolSection": protocol, "resultsSection": results}


@pytest.mark.parametrize(
    ("title", "unit", "allow_change", "expected"),
    [
        ("Face Vitiligo Area Scoring Index (F-VASI)", "scores on a scale", False, "F-VASI"),
        ("Facial Vitiligo Area Scoring Index (F-VASI) Baseline Score", "units", False, "F-VASI"),
        ("Total Body Vitiligo Area Scoring Index (T-VASI)", "scores on a scale", False, "T-VASI"),
        ("Total Vitiligo Area Scoring Index (T-VASI)", "units on a scale", False, "T-VASI"),
        (
            "Facial Body Surface Area (F-BSA) Involvement",
            "percentage of facial surface area",
            False,
            "F-BSA",
        ),
        (
            "Total Body Surface Area (T-BSA) Involvement",
            "percentage of total body surface area",
            False,
            "T-BSA",
        ),
        # Exclusions: site-excluded subgroup, genital BSA, m^2 BSA, percent change, psoriasis
        ("F-VASI, without Noncompliant Site", "scores on a scale", False, None),
        (
            "Change From Baseline in Affected Body Surface Area (BSA) in the Genital Region",
            "BSA percentage",
            True,
            None,
        ),
        ("Total Body Surface Area (T-BSA)", "m^2", False, None),
        ("Percent Body Surface Area (BSA) Affected by Psoriasis", "percentage", False, None),
        ("Change From Baseline in F-VASI at Each Post-Baseline Visit", "scores", False, None),
        ("Change From Baseline in F-VASI at Each Post-Baseline Visit", "scores", True, "F-VASI"),
        (
            "Percentage Change From Baseline in F-VASI at Each Post-Baseline Visit",
            "percentage",
            True,
            None,
        ),
    ],
)
def test_classify_baseline_metric(
    title: str, unit: str | None, allow_change: bool, expected: str | None
) -> None:
    assert classify_baseline_metric(title, unit, allow_change_title=allow_change) == expected


def test_parse_baseline_module_and_exclude_noncompliant_and_total() -> None:
    study = _study(
        nct_id="NCT04057573",
        conditions=["Vitiligo"],
        bm_groups=[
            {"id": "BG000", "title": "Double-Blind Period: Ruxolitinib Cream 1.5% BID"},
            {"id": "BG001", "title": "Double-Blind Period: Vehicle Cream BID"},
            {"id": "BG002", "title": "Total"},
        ],
        bm_denoms=[
            {
                "units": "Participants",
                "counts": [
                    {"groupId": "BG000", "value": "228"},
                    {"groupId": "BG001", "value": "115"},
                    {"groupId": "BG002", "value": "343"},
                ],
            }
        ],
        bm_measures=[
            {
                "title": "Face Vitiligo Area Scoring Index (F-VASI)",
                "paramType": "MEAN",
                "dispersionType": "STANDARD_DEVIATION",
                "unitOfMeasure": "scores on a scale",
                "classes": [
                    {
                        "categories": [
                            {
                                "measurements": [
                                    {"groupId": "BG000", "value": "0.900", "spread": "0.5248"},
                                    {"groupId": "BG001", "value": "0.834", "spread": "0.5233"},
                                    {"groupId": "BG002", "value": "0.878", "spread": "0.5245"},
                                ]
                            }
                        ]
                    }
                ],
            },
            {
                "title": "F-VASI, without Noncompliant Site",
                "paramType": "MEAN",
                "dispersionType": "STANDARD_DEVIATION",
                "unitOfMeasure": "scores on a scale",
                "classes": [
                    {
                        "categories": [
                            {
                                "measurements": [
                                    {"groupId": "BG000", "value": "0.898", "spread": "0.5256"},
                                ]
                            }
                        ]
                    }
                ],
            },
        ],
    )
    recs = parse_ctgov_baseline_severity(study)
    assert len(recs) == 2
    active = next(r for r in recs if r.arm_role == "active")
    placebo = next(r for r in recs if r.arm_role == "placebo")
    assert active.value == pytest.approx(0.900)
    assert active.spread == pytest.approx(0.5248)
    assert active.n_analyzed == 228
    assert active.arm_agent == "ruxolitinib"
    assert active.daily_dose == pytest.approx(3.0)
    assert active.dose_unit == "%"
    assert active.source == "baseline_module"
    assert placebo.value == pytest.approx(0.834)
    assert placebo.n_analyzed == 115

    with_total = parse_ctgov_baseline_severity(study, include_total=True)
    assert len(with_total) == 3
    assert any(r.arm_role == "total" and r.value == pytest.approx(0.878) for r in with_total)


def test_parse_outcome_baseline_fallback_only_when_baseline_module_absent() -> None:
    # Trial with NO baseline module F-VASI, only outcomeMeasuresModule class="Baseline"
    study = _study(
        nct_id="NCT05247489",
        conditions=["Vitiligo"],
        bm_groups=[
            {"id": "BG000", "title": "Ruxolitinib 1.5% Cream BID"},
            {"id": "BG001", "title": "Ruxolitinib 1.5% Cream BID + NB-UVB"},
        ],
        bm_measures=[],
        outcomes=[
            {
                "title": "Change From Baseline in F-VASI at Each Post-Baseline Visit",
                "paramType": "MEAN",
                "dispersionType": "STANDARD_DEVIATION",
                "unitOfMeasure": "scores on a scale",
                "groups": [
                    {"id": "OG000", "title": "Ruxolitinib 1.5% Cream BID"},
                    {"id": "OG001", "title": "Ruxolitinib 1.5% Cream BID + NB-UVB"},
                ],
                "classes": [
                    {
                        "title": "Baseline",
                        "denoms": [
                            {
                                "units": "Participants",
                                "counts": [
                                    {"groupId": "OG000", "value": "20"},
                                    {"groupId": "OG001", "value": "35"},
                                ],
                            }
                        ],
                        "categories": [
                            {
                                "measurements": [
                                    {"groupId": "OG000", "value": "1.00", "spread": "0.446"},
                                    {"groupId": "OG001", "value": "0.91", "spread": "0.522"},
                                ]
                            }
                        ],
                    },
                    {
                        "title": "Week 24",
                        "categories": [{"measurements": [{"groupId": "OG000", "value": "-0.45"}]}],
                    },
                ],
            }
        ],
    )
    recs = parse_ctgov_baseline_severity(study)
    assert len(recs) == 2
    assert all(r.source == "outcome_baseline" for r in recs)
    mono = next(r for r in recs if not r.phototherapy)
    combo = next(r for r in recs if r.phototherapy)
    assert mono.value == pytest.approx(1.00)
    assert combo.value == pytest.approx(0.91)

    # When baseline module DOES provide F-VASI, outcome_baseline must be ignored
    study["resultsSection"]["baselineCharacteristicsModule"]["measures"] = [
        {
            "title": "Face Vitiligo Area Scoring Index (F-VASI)",
            "paramType": "MEAN",
            "unitOfMeasure": "scores on a scale",
            "classes": [
                {
                    "categories": [
                        {
                            "measurements": [
                                {"groupId": "BG000", "value": "1.25"},
                                {"groupId": "BG001", "value": "1.30"},
                            ]
                        }
                    ]
                }
            ],
        }
    ]
    recs_primary = parse_ctgov_baseline_severity(study)
    assert all(r.source == "baseline_module" for r in recs_primary)
    assert {r.value for r in recs_primary} == {1.25, 1.30}


def test_parse_skips_non_vitiligo_condition_and_extension_outcomes() -> None:
    psoriasis = _study(
        nct_id="NCT03384745",
        conditions=["Psoriasis"],
        bm_groups=[{"id": "BG000", "title": "Placebo"}],
        bm_measures=[
            {
                "title": "Total Body Surface Area (T-BSA)",
                "paramType": "MEAN",
                "unitOfMeasure": "percentage",
                "classes": [
                    {"categories": [{"measurements": [{"groupId": "BG000", "value": "26.0"}]}]}
                ],
            }
        ],
    )
    assert parse_ctgov_baseline_severity(psoriasis) == []

    extension_only = _study(
        nct_id="NCT04530344",
        conditions=["Vitiligo"],
        outcomes=[
            {
                "title": "Mean F-VASI Scores During the Extension Treatment Period",
                "paramType": "MEAN",
                "unitOfMeasure": "scores on a scale",
                "groups": [{"id": "OG000", "title": "Cohort A: Ruxolitinib 1.5% Cream BID"}],
                "classes": [
                    {
                        "title": "Baseline",
                        "categories": [{"measurements": [{"groupId": "OG000", "value": "0.99"}]}],
                    }
                ],
            }
        ],
    )
    assert parse_ctgov_baseline_severity(extension_only) == []


def test_resolve_summary_and_csv(tmp_path: Path) -> None:
    records = [
        ArmBaselineSeverity(
            source_id="NCT04052425",
            group_id="BG000",
            arm_label="Double-Blind Period: Ruxolitinib Cream 1.5% BID",
            arm_role="active",
            arm_agent="ruxolitinib",
            daily_dose=3.0,
            dose_unit="%",
            loading_dose_value=None,
            phototherapy=False,
            metric="F-VASI",
            value=0.932,
            param_type="MEAN",
            spread=0.5813,
            dispersion_type="STANDARD_DEVIATION",
            n_analyzed=221,
            unit="scores on a scale",
            measure_title="Face Vitiligo Area Scoring Index (F-VASI)",
            source="baseline_module",
        ),
        ArmBaselineSeverity(
            source_id="NCT04052425",
            group_id="BG001",
            arm_label="Double-Blind Period: Vehicle Cream BID",
            arm_role="placebo",
            arm_agent=None,
            daily_dose=None,
            dose_unit=None,
            loading_dose_value=None,
            phototherapy=False,
            metric="F-VASI",
            value=0.999,
            param_type="MEAN",
            spread=0.5942,
            dispersion_type="STANDARD_DEVIATION",
            n_analyzed=109,
            unit="scores on a scale",
            measure_title="Face Vitiligo Area Scoring Index (F-VASI)",
            source="baseline_module",
        ),
    ]
    # Matches exact label AND different label with identical canonical regimen
    assert resolve_baseline_severity(
        records,
        "F-VASI",
        source_id="NCT04052425",
        arm_label="Treatment-Extension Period: Ruxolitinib Cream 1.5% BID",
        active=True,
        agent="ruxolitinib",
        daily_dose=3.0,
        dose_unit="%",
        loading_dose=None,
        phototherapy=False,
    ) == pytest.approx(0.932)
    assert resolve_baseline_severity(
        records,
        "F-VASI",
        source_id="NCT04052425",
        arm_label="Vehicle",
        active=False,
        agent=None,
        daily_dose=None,
        dose_unit=None,
        loading_dose=None,
        phototherapy=False,
    ) == pytest.approx(0.999)
    assert (
        resolve_baseline_severity(
            records,
            "T-VASI",
            source_id="NCT04052425",
            arm_label="Vehicle",
            active=False,
            agent=None,
            daily_dose=None,
            dose_unit=None,
            loading_dose=None,
            phototherapy=False,
        )
        is None
    )

    summary = summarize_baseline_severity(records)
    assert summary["records"] == 2
    assert summary["by_metric"]["F-VASI"]["arms"] == 2

    out = tmp_path / "baseline.csv"
    write_baseline_severity_csv(records, out)
    text = out.read_text(encoding="utf-8")
    assert "NCT04052425" in text and "0.932" in text
