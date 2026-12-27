"""Unit tests for vitiligo spread/disease-activity endpoint auditing."""

from __future__ import annotations

from vitiligo.reports.spread_endpoints import (
    classify_trial_activity,
    is_interventional_trial,
    summarize_activity_records,
)
from vitiligo.storage import Trial, TrialSourceKind


def test_classify_trial_activity_matches_instruments_and_guards_mrna_stability() -> None:
    ritle = Trial(
        source=TrialSourceKind.CTGOV,
        source_id="NCT06072183",
        brief_title="Tranquillo 2",
        study_type="INTERVENTIONAL",
        conditions=["Vitiligo"],
        primary_outcomes=[{"measure": "F-VASI75 at Week 52"}],
        secondary_outcomes=[
            {"measure": "Proportion of participants achieving disease stabilization"}
        ],
    )
    rec = classify_trial_activity(ritle)
    assert rec is not None
    assert rec.interventional is True
    assert rec.primary_categories == ()
    assert rec.secondary_categories == ("stabilization_arrest",)

    vsas = Trial(
        source=TrialSourceKind.CTGOV,
        source_id="NCT07353801",
        brief_title="Oral Mini Pulse Dexamethasone in Pediatric Vitiligo",
        study_type="INTERVENTIONAL",
        conditions=["Vitiligo"],
        primary_outcomes=[{"measure": "Vitiligo Signs of Activity Score (VSAS) change at Week 24"}],
        secondary_outcomes=[],
    )
    rec_vsas = classify_trial_activity(vsas)
    assert rec_vsas is not None
    assert rec_vsas.primary_categories == ("VSAS",)

    # Guard: mRNA stabilization biomarker study must not match clinical disease stabilization
    biomarker = Trial(
        source=TrialSourceKind.CTGOV,
        source_id="NCT05990309",
        brief_title="Tristetraprolin expression in vitiligo",
        study_type="INTERVENTIONAL",
        conditions=["Vitiligo"],
        primary_outcomes=[{"measure": "Tristetraprolin mRNA stabilization assay"}],
        secondary_outcomes=[],
    )
    assert classify_trial_activity(biomarker) is None

    summary = summarize_activity_records(100, 80, [rec, rec_vsas])
    assert summary["activity_trials_interventional"] == 2
    assert summary["interventional_primary"] == 1
    assert summary["interventional_secondary"] == 1
    assert is_interventional_trial("OBSERVATIONAL") is False
    assert is_interventional_trial("INTERVENTIONAL") is True
