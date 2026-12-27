"""Tests for the JAK scenario model (dataset shaping always; fitting only with PyMC)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from vitiligo.models.jak_mbma import (
    DESIGN_ANNOTATIONS,
    Scenario,
    build_dataset,
    daily_dose,
    freeze,
)
from vitiligo.reports.jak_arms import ArmEndpointRow


def _row(**kwargs: Any) -> ArmEndpointRow:
    base: dict[str, Any] = {
        "study_id": "NCT1",
        "source_id": "NCT1",
        "trial_agents": "ritlecitinib",
        "arm_label": "Ritlecitinib 50 mg QD",
        "period": None,
        "arm_role": "active",
        "arm_agent": "ritlecitinib",
        "dose_value": 50.0,
        "dose_unit": "mg",
        "loading_dose_value": None,
        "frequency": "QD",
        "route": "oral",
        "phototherapy": False,
        "endpoint": "F-VASI75",
        "instrument": "F-VASI",
        "threshold": 75,
        "body_region": "face",
        "assessor": None,
        "week": 24,
        "week_source": "outcome_title",
        "outcome_type": "SECONDARY",
        "n_analyzed": 100,
        "percent": 20.0,
        "responders": 20,
        "responders_derived": True,
        "value_raw": "20",
        "outcome_title": "F-VASI75 at Week 24",
        "row_label": None,
        "flags": [],
    }
    base.update(kwargs)
    return ArmEndpointRow(**base)


def _placebo(**kwargs: Any) -> ArmEndpointRow:
    return _row(
        arm_label="Placebo",
        arm_role="placebo",
        arm_agent=None,
        dose_value=None,
        dose_unit=None,
        frequency=None,
        **kwargs,
    )


def test_daily_dose_scales_by_frequency() -> None:
    assert daily_dose(1.5, "BID") == 3.0
    assert daily_dose(50.0, "QD") == 50.0
    assert daily_dose(50.0, None) == 50.0
    assert daily_dose(None, "BID") is None


def test_build_dataset_nests_thresholds_and_clips() -> None:
    rows = [
        _row(threshold=50, responders=40),
        _row(threshold=75, responders=20),
        _row(threshold=90, responders=25),  # rounding artefact above F-VASI75: clipped
        _placebo(threshold=50, responders=5),
    ]
    data = build_dataset(rows, "F-VASI")
    active = next(o for o in data.observations if data.arms[o.arm].active)
    assert active.thresholds == (50, 75, 90)
    assert active.responders == (40, 20, 20)
    assert data.reference_dose == {"ritlecitinib": 50.0}


def test_build_dataset_prefers_central_reads_and_applies_exclusions() -> None:
    rows = [
        _row(assessor="central", responders=20),
        _row(assessor="local", responders=30),
        _row(source_id="NCT2", flags=["treatment_changes_within_arm"]),
        _row(source_id="NCT3", flags=["extension_study"]),
        _row(source_id="NCT4", flags=["extension_period"]),  # continuation: kept
        _row(source_id="NCT5", arm_role="sequence"),
        _row(source_id="NCT6", week=None),
    ]
    data = build_dataset(rows, "F-VASI")
    assert sorted(data.trials) == ["NCT1", "NCT4"]
    nct1 = next(o for o in data.observations if data.arms[o.arm].source_id == "NCT1")
    assert nct1.responders == (20,)
    assert data.excluded == {
        "local read where central exists": 1,
        "treatment switch or extension study": 2,
        "arm role": 1,
        "week, n or responders missing": 1,
    }


def test_build_dataset_keeps_loading_regimens_apart() -> None:
    rows = [
        _row(arm_label="200 mg - 50 mg", loading_dose_value=200.0, responders=12),
        _row(arm_label="100 mg - 50 mg", loading_dose_value=100.0, responders=8),
        _row(arm_label="50 mg", responders=7),
    ]
    data = build_dataset(rows, "F-VASI")
    assert sorted((a.loading_dose or 0.0) for a in data.arms) == [0.0, 100.0, 200.0]
    assert len(data.observations) == 3


def test_build_dataset_design_annotation_and_holdout() -> None:
    annotated = next(iter(DESIGN_ANNOTATIONS))
    cap = DESIGN_ANNOTATIONS[annotated]["max_week"]
    rows = [
        _row(source_id=annotated, week=cap),
        _row(source_id=annotated, week=cap + 28),
        _placebo(source_id="NCT9"),
        _row(source_id="NCT9"),
    ]
    data = build_dataset(rows, "F-VASI", drop=[("NCT9", True)])
    weeks = {
        (data.arms[o.arm].source_id, data.arms[o.arm].active, o.week) for o in data.observations
    }
    assert weeks == {(annotated, True, cap), ("NCT9", False, 24)}
    assert data.excluded["design annotation: post-randomization selection"] == 1
    assert data.excluded["held out"] == 1


def test_freeze_seals_content() -> None:
    import hashlib
    import json

    record = freeze({"label": "x", "value": 1})
    body = {k: v for k, v in record.items() if k != "sha256"}
    canonical = json.dumps(body, sort_keys=True, separators=(",", ":"), default=str)
    assert record["sha256"] == hashlib.sha256(canonical.encode()).hexdigest()
    assert record["frozen_at"]


@pytest.mark.model
def test_fit_recovers_simulated_parameters() -> None:
    """Simulation check: data generated from known parameters are recovered."""
    pytest.importorskip("pymc")
    from scipy.special import ndtr

    from vitiligo.models.jak_mbma import FitSettings, fit, predict

    rng = np.random.default_rng(3)
    cuts = {50: 0.0, 75: 0.7, 90: 1.4}
    alpha, beta, t50, mu0 = 1.2, 0.4, 16.0, -1.4
    rows: list[ArmEndpointRow] = []
    for t in range(4):
        mu = mu0 + 0.3 * rng.standard_normal()
        for week in (12, 24):
            h = (week / (week + t50)) * ((24 + t50) / 24)
            for dose in (None, 10.0, 30.0):  # placebo, two active doses
                effect = 0.0 if dose is None else (alpha + beta * np.log(dose / 30.0)) * h
                n, prev = 400, None
                for k, c in cuts.items():
                    p = float(ndtr(mu + effect - c))
                    r = (
                        int(rng.binomial(n, p))
                        if prev is None
                        else min(prev, int(rng.binomial(n, p)))
                    )
                    prev = r
                    kw = {
                        "source_id": f"SIM{t}",
                        "week": week,
                        "threshold": k,
                        "responders": r,
                        "n_analyzed": n,
                        "percent": 100 * r / n,
                    }
                    rows.append(_placebo(**kw) if dose is None else _row(dose_value=dose, **kw))
    posterior = fit(build_dataset(rows, "F-VASI"), FitSettings(draws=500, tune=800, chains=2))
    d = posterior.draws
    lo, hi = np.quantile(d["alpha"][:, 0], [0.025, 0.975])
    assert lo <= alpha <= hi
    lo, hi = np.quantile(d["cut"][:, posterior.data.thresholds.index(75)], [0.025, 0.975])
    assert lo <= cuts[75] <= hi

    truth = float(ndtr(mu0 + alpha - cuts[75]))  # new trial, 30 mg, week 24, threshold 75
    pred = predict(posterior, Scenario("ritlecitinib", 30.0, "mg", "QD", 24, 75))
    assert pred["p_active"]["lo95"] <= truth <= pred["p_active"]["hi95"]
    assert pred["extrapolation"] == []


# ----------------------------------------------------------------- v0.3


def test_v03_data_rules_for_paper_rows() -> None:
    """A population the trial does not anchor on is excluded; paper rows pass the week cap."""
    trial = next(iter(DESIGN_ANNOTATIONS))
    cap = DESIGN_ANNOTATIONS[trial]["max_week"]
    rows = [
        _row(source_id=trial, study_id=trial, week=cap),
        _placebo(source_id=trial, study_id=trial, week=cap),
        _row(source_id=trial, study_id=trial, week=cap + 28),  # registry, past the cap
        _row(source_id=trial, study_id=trial, week=cap + 28, threshold=90, endpoint="F-VASI90",
             responders=5, flags=["from_publication", "population:nri"]),
        _row(source_id=trial, study_id=trial, week=cap + 80,
             flags=["from_publication", "population:as_observed"]),
    ]  # fmt: skip
    data = build_dataset(rows, "F-VASI", trial_phase3={trial: True})
    weeks = sorted({o.week for o in data.observations})
    assert weeks == [cap, cap + 28]  # only the paper row survives past the cap
    later = next(o for o in data.observations if o.week == cap + 28)
    assert later.thresholds == (90,)
    # The trial anchors on the non-responder-imputed row nearer week 24, so the
    # as-observed one at week 104 cannot sit beside it.
    assert (
        sum(n for reason, n in data.excluded.items() if "analysis population differs" in reason)
        == 1
    )
    assert data.trial_phase3 == {trial: True}


def _v03_posterior(*, version: str) -> Any:
    from vitiligo.models.jak_mbma import MBMAData, Posterior

    n = 2000
    data = MBMAData(
        instrument="F-VASI", thresholds=[50], trials=["P2", "P3"], arms=[], agents=["nib"],
        reference_dose={"nib": 50.0}, observations=[], agent_route={"nib": "oral"},
        trial_phase3={"P2": False, "P3": True},
    )  # fmt: skip
    draws: dict[str, Any] = {
        "mu0": np.full(n, -1.5), "sigma_mu": np.full(n, 0.0), "mu": np.full((n, 2), -1.5),
        "pi": np.zeros(n), "cut": np.zeros((n, 1)), "T50": np.full((n, 1), 20.0),
        "routes": np.array(["oral"]), "trial_route": np.array([0, 0]),
        "trial_phase3": np.array([0.0, 1.0]), "alpha": np.full((n, 1), 1.0),
        "beta": np.full((n, 1), 0.0), "lambda": np.zeros(n), "phi": np.zeros(n),
        "tau": np.zeros(n), "eps_z": np.zeros((n, 0)), "arm_eps_position": np.array([], dtype=int),
    }  # fmt: skip
    if version == "v0.3":
        draws |= {"sigma_gamma": np.full(n, 0.4), "gamma": np.tile([0.2, -0.3], (n, 1)),
                  "kappa": np.full((n, 1), -0.8)}  # fmt: skip
    return Posterior(data=data, draws=draws, diagnostics={})


def test_v03_trial_effect_and_phase_shift() -> None:
    from vitiligo.models.jak_mbma import _trial_effect

    sc = Scenario(agent="nib", dose=50, dose_unit="mg", week=24, threshold=50)
    rng = np.random.default_rng(0)
    state = rng.bit_generator.state
    assert _trial_effect(_v03_posterior(version="v0.2"), sc, None, rng) == 0.0
    assert rng.bit_generator.state == state  # v0.2 predictions stay reproducible
    v03 = _v03_posterior(version="v0.3")
    assert np.allclose(_trial_effect(v03, sc, "P2", rng), 0.2)  # fitted gamma, phase 2
    assert np.allclose(_trial_effect(v03, sc, "P3", rng), -0.3 - 0.8)  # gamma + phase 3 shift
    new_p3 = _trial_effect(v03, Scenario(**{**sc.__dict__, "phase3": True}), None, rng)
    assert abs(float(np.mean(new_p3)) + 0.8) < 0.05 and abs(float(np.std(new_p3)) - 0.4) < 0.03


def test_toplines_load_with_derived_responders() -> None:
    from pathlib import Path

    from vitiligo.reports.paper_results import load_toplines

    rows = load_toplines(Path("curation/topline-results.json"))
    assert len(rows) == 16
    tranquillo = next(r for r in rows if r.source_id == "NCT05583526" and r.arm_role == "active"
                      and r.instrument == "F-VASI")  # fmt: skip
    assert (tranquillo.responders, tranquillo.n_analyzed) == (50, 401)  # 12.5% of 401
    assert all("from_topline" in r.flags and r.responders_derived for r in rows)


def test_v05_new_trial_baseline_follows_its_route() -> None:
    from vitiligo.models.jak_mbma import _new_baseline

    post = _v03_posterior(version="v0.3")
    post.data.agent_route["cream"] = "topical"
    post.draws["routes"] = np.array(["oral", "topical"])
    post.draws["mu0_route"] = np.tile([-2.5, -1.0], (2000, 1))
    oral = _new_baseline(
        post, Scenario(agent="nib", dose=50, dose_unit="mg"), np.random.default_rng(0)
    )
    topical = _new_baseline(
        post, Scenario(agent="cream", dose=3, dose_unit="%"), np.random.default_rng(0)
    )
    assert np.allclose(oral, -2.5) and np.allclose(topical, -1.0)  # sigma_mu is 0 in the stub
    del post.draws["mu0_route"]  # earlier versions: the shared mean, same random stream
    assert np.allclose(
        _new_baseline(
            post, Scenario(agent="cream", dose=3, dose_unit="%"), np.random.default_rng(0)
        ),
        -1.5,
    )


def test_a_trial_contributes_one_analysis_population() -> None:
    """TRuE-V imputes missing results at week 24 and does not at week 52.

    30.9% of 222 rising to 48.0% of 177 is partly the denominator moving, so
    fitting both as one arm's time course mis-estimates how fast response builds.
    """
    rows = [
        _row(
            source_id="NCT04057573",
            arm_label="Double-Blind Period: Ruxolitinib Cream 1.5% BID",
            arm_agent="ruxolitinib",
            dose_value=1.5,
            dose_unit="%",
            frequency="BID",
            route="topical",
            week=24,
            outcome_type="PRIMARY",
            n_analyzed=222,
            percent=30.9,
            responders=69,
            flags=["population:multiple_imputation"],
        ),
        _row(
            source_id="NCT04057573",
            arm_label="Treatment-Extension Period: Ruxolitinib Cream 1.5% BID",
            arm_agent="ruxolitinib",
            dose_value=1.5,
            dose_unit="%",
            frequency="BID",
            route="topical",
            week=52,
            n_analyzed=177,
            percent=48.0,
            responders=85,
            flags=["population:as_observed"],
        ),
    ]
    data = build_dataset(rows, "F-VASI")
    assert [o.week for o in data.observations] == [24]
    assert any("analysis population differs" in reason for reason in data.excluded)


def test_a_consistent_population_keeps_its_whole_time_course() -> None:
    """Ritlecitinib reports every visit the same way, so none of it is dropped."""
    rows = [
        _row(week=week, n_analyzed=60, percent=10.0, responders=6, flags=["population:as_observed"])
        for week in (4, 8, 16, 24)
    ]
    data = build_dataset(rows, "F-VASI")
    assert sorted(o.week for o in data.observations) == [4, 8, 16, 24]


def test_an_arm_that_lost_its_group_is_not_fitted() -> None:
    """NCT05247489 reports 16 patients at week 4 and 6 at week 48, reaching 100%.

    Fitting that estimates how fast the patients who stayed were improving.
    """
    counts = {4: 16, 8: 14, 12: 11, 24: 7, 48: 6}
    rows = [
        _row(
            source_id="NCT05247489",
            arm_label="Ruxolitinib 1.5% Cream BID",
            arm_agent="ruxolitinib",
            dose_value=1.5,
            dose_unit="%",
            frequency="BID",
            route="topical",
            week=week,
            n_analyzed=n,
            percent=100.0 * (week / 48),
            responders=max(1, round(n * week / 48)),
            flags=["population:as_observed"],
        )
        for week, n in counts.items()
    ]
    data = build_dataset(rows, "F-VASI")
    # 14 of 16 is 87.5% and stays; 11 of 16 is 69% and does not.
    assert sorted(o.week for o in data.observations) == [4, 8]
    assert any("no longer reports the group it enrolled" in r for r in data.excluded)


def test_a_subgroup_is_never_fitted() -> None:
    rows = [_row(flags=["population:subgroup"])]
    assert build_dataset(rows, "F-VASI").observations == []


def _notes_for(rows: list[ArmEndpointRow], scenario: Scenario) -> list[str]:
    from vitiligo.models.jak_mbma import Posterior, _extrapolation_notes

    posterior = Posterior.__new__(Posterior)
    posterior.data = build_dataset(rows, "F-VASI")
    return _extrapolation_notes(posterior, scenario)


def test_a_time_course_borrowed_from_phototherapy_arms_says_so() -> None:
    """Excluding TRuE-V week 52 leaves every late F-VASI arm on NB-UVB as well.

    "Relies on its route's time course" would imply the corpus holds long-week
    data for the drug alone, which after the correction it does not.
    """
    plain = _row(
        arm_label="Ruxolitinib 1.5% Cream BID",
        arm_agent="ruxolitinib",
        dose_value=1.5,
        dose_unit="%",
        frequency="BID",
        route="topical",
        week=24,
        flags=["population:as_observed"],
    )
    with_uvb = _row(
        source_id="NCT05247489",
        arm_label="Ruxolitinib 1.5% Cream BID + NB-UVB",
        arm_agent="ruxolitinib",
        dose_value=1.5,
        dose_unit="%",
        frequency="BID",
        route="topical",
        phototherapy=True,
        week=40,
        flags=["population:as_observed"],
    )
    scenario = Scenario("ruxolitinib", 1.5, "%", "BID", 52, 75)
    notes = _notes_for([plain, with_uvb], scenario)
    assert any("also received phototherapy" in note for note in notes)

    # A single late arm without phototherapy is enough for the note to go away.
    clean_late = _row(
        source_id="NCT05750823",
        arm_label="Ruxolitinib 1.5% Cream BID",
        arm_agent="ruxolitinib",
        dose_value=1.5,
        dose_unit="%",
        frequency="BID",
        route="topical",
        week=48,
        flags=["population:as_observed"],
    )
    notes = _notes_for([plain, with_uvb, clean_late], scenario)
    assert not any("also received phototherapy" in note for note in notes)


def test_bounds_check_scores_the_rows_it_refuses_to_fit(monkeypatch: pytest.MonkeyPatch) -> None:
    """TRuE-V2 week 52 cannot have exceeded 58.6%, so a higher prediction fails.

    The fit itself is stubbed: what is under test is which rows get checked,
    which group brackets them, and how a prediction is judged against it.
    """
    from vitiligo.models import jak_mbma as model

    anchor = _row(
        source_id="NCT04057573",
        arm_label="Double-Blind Period: Ruxolitinib Cream 1.5% BID",
        arm_agent="ruxolitinib",
        dose_value=1.5,
        dose_unit="%",
        frequency="BID",
        route="topical",
        week=24,
        outcome_type="PRIMARY",
        n_analyzed=222,
        responders=69,
        percent=30.9,
        flags=["population:multiple_imputation"],
    )
    later = _row(
        source_id="NCT04057573",
        arm_label="Treatment-Extension Period: Ruxolitinib Cream 1.5% BID",
        arm_agent="ruxolitinib",
        dose_value=1.5,
        dose_unit="%",
        frequency="BID",
        route="topical",
        week=52,
        n_analyzed=177,
        responders=85,
        percent=48.0,
        flags=["extension_period", "population:as_observed"],
    )
    rows = [anchor, later]
    data = build_dataset(rows, "F-VASI")
    assert [o.week for o in data.observations] == [24]  # the week-52 row is not fitted

    posterior = model.Posterior.__new__(model.Posterior)
    posterior.data = data
    monkeypatch.setattr(
        model, "predict_draws", lambda *a, **k: (np.full(200, 0.753), np.full(200, 0.1))
    )

    checks = model.check_against_bounds(posterior, rows, "F-VASI")
    assert len(checks) == 1
    check = checks[0]
    assert (check.week, check.threshold, check.group) == (52, 75, 222)
    assert (check.floor, check.ceiling, check.reported) == (38.3, 58.6, 48.0)
    assert check.predicted.mean == pytest.approx(75.3, abs=0.1)
    assert not check.inside  # 75.3% is above anything the group could have produced

    monkeypatch.setattr(
        model, "predict_draws", lambda *a, **k: (np.full(200, 0.45), np.full(200, 0.1))
    )
    assert model.check_against_bounds(posterior, rows, "F-VASI")[0].inside


def test_bounds_check_skips_rows_the_model_does_fit() -> None:
    """A trial reporting one population throughout is scored by the back-tests."""
    from vitiligo.models import jak_mbma as model

    rows = [
        _row(week=week, n_analyzed=60, responders=6, percent=10.0, flags=["population:as_observed"])
        for week in (24, 52)
    ]
    data = build_dataset(rows, "F-VASI")
    posterior = model.Posterior.__new__(model.Posterior)
    posterior.data = data
    assert model.check_against_bounds(posterior, rows, "F-VASI") == []


# ----------------------------------------------------------------- v0.6


def test_v06_severity_covariate_and_dataset_attachment() -> None:
    from vitiligo.models.jak_mbma import severity_covariate
    from vitiligo.reports.baseline_severity import ArmBaselineSeverity

    assert severity_covariate(None, "F-VASI") == 0.0
    assert severity_covariate(0.0, "F-VASI") == 0.0
    assert severity_covariate(1.0, "F-VASI") == pytest.approx(0.0)
    assert severity_covariate(2.0, "F-VASI") == pytest.approx(1.0)
    assert severity_covariate(10.0, "T-VASI") == pytest.approx(0.0)
    assert severity_covariate(20.0, "T-VASI") == pytest.approx(1.0)

    sev = [
        ArmBaselineSeverity(
            source_id="NCT1",
            group_id="BG000",
            arm_label="Ritlecitinib 50 mg QD",
            arm_role="active",
            arm_agent="ritlecitinib",
            daily_dose=50.0,
            dose_unit="mg",
            loading_dose_value=None,
            phototherapy=False,
            metric="F-VASI",
            value=1.25,
            param_type="MEAN",
            spread=0.5,
            dispersion_type="STANDARD_DEVIATION",
            n_analyzed=100,
            unit="scores",
            measure_title="F-VASI",
            source="baseline_module",
        ),
        ArmBaselineSeverity(
            source_id="NCT1",
            group_id="BG001",
            arm_label="Placebo",
            arm_role="placebo",
            arm_agent=None,
            daily_dose=None,
            dose_unit=None,
            loading_dose_value=None,
            phototherapy=False,
            metric="F-VASI",
            value=1.05,
            param_type="MEAN",
            spread=0.4,
            dispersion_type="STANDARD_DEVIATION",
            n_analyzed=100,
            unit="scores",
            measure_title="F-VASI",
            source="baseline_module",
        ),
    ]
    data = build_dataset([_row(), _placebo()], "F-VASI", arm_baseline_severity=sev)
    active = next(a for a in data.arms if a.active)
    placebo = next(a for a in data.arms if not a.active)
    assert active.baseline_severity == pytest.approx(1.25)
    assert placebo.baseline_severity == pytest.approx(1.05)


def test_v06_prediction_shifts_with_baseline_severity_and_preserves_v02() -> None:
    from scipy.special import ndtr

    from vitiligo.models.jak_mbma import ArmInfo, predict_draws, predict_observation_draws

    v02 = _v03_posterior(version="v0.2")
    sc_ref = Scenario(agent="nib", dose=50, dose_unit="mg", week=24, threshold=50)
    sc_high = Scenario(
        agent="nib",
        dose=50,
        dose_unit="mg",
        week=24,
        threshold=50,
        baseline_severity=2.0,
        control_baseline_severity=0.5,
    )
    # v0.2 ignores baseline_severity identically
    a0, c0 = predict_draws(v02, sc_ref, seed=11)
    a1, c1 = predict_draws(v02, sc_high, seed=11)
    assert np.allclose(a0, a1) and np.allclose(c0, c1)

    # v0.6 shifts active by (psi_base + psi_tx) * log2(2/1) and control by psi_base * log2(0.5/1)
    v06 = _v03_posterior(version="v0.2")
    n = v06.draws["mu0"].shape[0]
    v06.draws["psi_base"] = np.full(n, 0.3)
    v06.draws["psi_tx"] = np.full(n, -0.4)
    pa, pc = predict_draws(v06, sc_high, seed=11)
    assert np.allclose(pa, ndtr(-1.5 + 0.3 * 1.0 + (1.0 - 0.4 * 1.0)))
    assert np.allclose(pc, ndtr(-1.5 + 0.3 * (-1.0)))

    # predict_observation_draws agrees exactly with predict_draws for active & control arms
    active_arm = ArmInfo(
        source_id="NEW",
        label="nib 50",
        active=True,
        agent="nib",
        daily_dose=50.0,
        dose_unit="mg",
        loading=False,
        phototherapy=False,
        baseline_severity=2.0,
    )
    ctrl_arm = ArmInfo(
        source_id="NEW",
        label="Placebo",
        active=False,
        agent=None,
        daily_dose=None,
        dose_unit=None,
        loading=False,
        phototherapy=False,
        baseline_severity=0.5,
    )
    obs_a = predict_observation_draws(v06, active_arm, 24, (50,), route="oral", seed=11)
    obs_c = predict_observation_draws(v06, ctrl_arm, 24, (50,), route="oral", seed=11)
    assert np.allclose(obs_a[:, 0], pa)
    assert np.allclose(obs_c[:, 0], pc)


def test_observation_log_score_exact_nested_multinomial() -> None:
    import math

    from vitiligo.models.jak_mbma import observation_log_score

    # 10 patients: 6 >= 50, 3 >= 75, 1 >= 90 -> band counts (4, 3, 2, 1)
    # Fixed probabilities p50=0.6, p75=0.3, p90=0.1 -> band probs (0.4, 0.3, 0.2, 0.1)
    p = np.tile([0.6, 0.3, 0.1], (50, 1))
    got = observation_log_score(10, (6, 3, 1), p)
    expected = (
        math.lgamma(11)
        - math.lgamma(5)
        - math.lgamma(4)
        - math.lgamma(3)
        - math.lgamma(2)
        + 4 * math.log(0.4)
        + 3 * math.log(0.3)
        + 2 * math.log(0.2)
        + 1 * math.log(0.1)
    )
    assert got == pytest.approx(expected, abs=1e-10)


# ----------------------------------------------------------------- v0.7


def test_v07_phototherapy_uses_separate_t50_and_preserves_v02() -> None:
    from scipy.special import ndtr

    from vitiligo.models.jak_mbma import _h, predict_draws

    v02 = _v03_posterior(version="v0.2")
    sc_mono = Scenario(agent="nib", dose=50, dose_unit="mg", week=52, threshold=50)
    sc_photo = Scenario(
        agent="nib", dose=50, dose_unit="mg", week=52, threshold=50, phototherapy=True
    )
    # v0.2 uses shared route T50=20 for both
    a_v02, c_v02 = predict_draws(v02, sc_photo, seed=5)
    assert np.allclose(a_v02, ndtr(-1.5 + 1.0 * _h(52.0, 20.0)))
    assert np.allclose(c_v02, ndtr(-1.5))

    # v0.7 uses T50_photo=40 for phototherapy active arm and route T50=20 for monotherapy & control
    v07 = _v03_posterior(version="v0.2")
    n = v07.draws["mu0"].shape[0]
    v07.draws["T50_photo"] = np.full(n, 40.0)
    v07.draws["pi"] = np.full(n, 0.5)
    pa_mono, pc_mono = predict_draws(v07, sc_mono, seed=5)
    pa_photo, pc_photo = predict_draws(v07, sc_photo, seed=5)
    h_route = _h(52.0, 20.0)
    h_photo = _h(52.0, 40.0)
    assert np.allclose(pa_mono, ndtr(-1.5 + 0.5 * (h_route - 1.0) + 1.0 * h_route))
    assert np.allclose(pc_mono, ndtr(-1.5 + 0.5 * (h_route - 1.0)))
    assert np.allclose(pa_photo, ndtr(-1.5 + 0.5 * (h_photo - 1.0) + 1.0 * h_photo))
    assert np.allclose(pc_photo, ndtr(-1.5 + 0.5 * (h_route - 1.0)))


# ----------------------------------------------------------------- v0.8


def test_v08_saturates_placebo_drift_at_week_24_and_separates_photo_t50() -> None:
    from scipy.special import ndtr

    from vitiligo.models.jak_mbma import ArmInfo, _h, predict_draws, predict_observation_draws

    v08 = _v03_posterior(version="v0.2")
    n = v08.draws["mu0"].shape[0]
    v08.draws["T50_photo"] = np.full(n, 40.0)
    v08.draws["pi"] = np.full(n, 1.5)
    v08.draws["saturated_placebo_drift"] = np.array([1])

    # Week 12 (< 24): placebo drift uses route T50=20 even for phototherapy active arm
    sc12 = Scenario(agent="nib", dose=50, dose_unit="mg", week=12, threshold=50, phototherapy=True)
    pa12, pc12 = predict_draws(v08, sc12, seed=3)
    h_r12, h_p12 = _h(12.0, 20.0), _h(12.0, 40.0)
    assert np.allclose(pa12, ndtr(-1.5 + 1.5 * (h_r12 - 1.0) + 1.0 * h_p12))
    assert np.allclose(pc12, ndtr(-1.5 + 1.5 * (h_r12 - 1.0)))

    # Week 52 (>= 24): placebo drift saturates at 0; active arm still grows via h(52, T50)
    sc52_mono = Scenario(agent="nib", dose=50, dose_unit="mg", week=52, threshold=50)
    sc52_photo = Scenario(
        agent="nib", dose=50, dose_unit="mg", week=52, threshold=50, phototherapy=True
    )
    pa52_m, pc52_m = predict_draws(v08, sc52_mono, seed=3)
    pa52_p, pc52_p = predict_draws(v08, sc52_photo, seed=3)
    assert np.allclose(pc52_m, ndtr(-1.5))
    assert np.allclose(pc52_p, ndtr(-1.5))
    assert np.allclose(pa52_m, ndtr(-1.5 + 1.0 * _h(52.0, 20.0)))
    assert np.allclose(pa52_p, ndtr(-1.5 + 1.0 * _h(52.0, 40.0)))

    # predict_observation_draws agrees identically
    arm_photo = ArmInfo(
        source_id="NEW",
        label="nib + UVB",
        active=True,
        agent="nib",
        daily_dose=50.0,
        dose_unit="mg",
        loading=False,
        phototherapy=True,
    )
    obs52 = predict_observation_draws(v08, arm_photo, 52, (50,), route="oral", seed=3)
    assert np.allclose(obs52[:, 0], pa52_p)
