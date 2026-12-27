"""P4.2 — the thin env-outcome renderer reuses report.py's R6 discipline.

These are the implementer's own unit tests (never the sealed suite). They pin
the three Verify conditions from PLAN P4.2:

* a result whose limitation does not state the intestinal->lung gap raises,
* the null path renders a complete report framed as a method-validation
  contribution rather than an absence, and
* U1 is labelled *within-ensemble*, never "the epistemic uncertainty".
"""

from __future__ import annotations

import pytest

from chipsim_transport.env.outcome import EnsemblePrediction, TransportOutcome
from chipsim_transport.eval.harness import ArmScore, Delta
from chipsim_transport.eval.nullbar import (
    LOWER_IS_BETTER,
    VERDICT_NULL,
    NullBar,
    content_hash,
)
from chipsim_transport.report import ReportError, render_env_outcome

_LIMITATION = (
    "Intestinal source domain, not the lung: the Caco-2 corpus is an intestinal "
    "epithelial line and nothing here transfers to lung tissue without evidence "
    "this study does not contain."
)


def _prediction() -> EnsemblePrediction:
    return EnsemblePrediction(
        log_papp_mean=-5.2,
        log_papp_sd=0.3,
        papp_cm_s_mean=10.0**-5.2,
        efflux_propensity_mean=0.4,
        efflux_propensity_sd=0.1,
        n_members=5,
    )


def _outcome(
    *, limitation: str = _LIMITATION, anchor_delta: Delta | None = None
) -> TransportOutcome:
    return TransportOutcome(
        prediction=_prediction(),
        equilibrium_fraction=0.37,
        basolateral_exposure=1234.5,
        limitation=limitation,
        seed=42,
        config_digest="abc123",
        anchor_delta=anchor_delta,
    )


def _null_delta() -> Delta:
    metrics = {"rmse": LOWER_IS_BETTER}
    bar = NullBar(
        sd_multiple=1.0,
        registered_sha256=content_hash(1.0, metrics),
        metrics=metrics,
    )
    lbm = ArmScore(arm="lbm", metric="rmse", per_seed=(1.00, 1.01, 0.99, 1.02, 0.98))
    fallback = ArmScore(arm="fallback", metric="rmse", per_seed=(1.00, 1.00, 1.01, 0.99, 1.00))
    value = lbm.mean - fallback.mean
    spread = max(lbm.spread, fallback.spread)
    return Delta(
        metric="rmse",
        lbm=lbm,
        fallback=fallback,
        value=value,
        spread=spread,
        null_bar=bar,
        verdict=bar.verdict(value, spread, "rmse"),
    )


def test_renders_u1_labelled_within_ensemble() -> None:
    text = render_env_outcome(_outcome())
    low = text.lower()
    assert "within-ensemble" in low
    # the pinned U1 literal appears
    assert "within_ensemble" in low
    # the spread is shown as a between-member SD
    assert "0.3" in text


def test_limitation_without_intestinal_lung_gap_raises() -> None:
    # a non-empty but vacuous limitation satisfies TransportOutcome.__post_init__
    # yet must not satisfy the renderer's R6 self-check.
    outcome = _outcome(limitation="The sample size is modest.")
    with pytest.raises(ReportError):
        render_env_outcome(outcome)


def test_null_path_renders_complete_method_validation_report() -> None:
    delta = _null_delta()
    assert delta.verdict == VERDICT_NULL
    text = render_env_outcome(_outcome(anchor_delta=delta))
    low = text.lower()
    assert "null" in low
    # framed as a contribution, not an absence
    assert "method-validation" in low or "did not improve" in low
    # the mandatory limitation survives
    assert "## limitations" in low
    assert "lung" in low


def test_unavailable_anchor_renders_without_fabricating_a_delta() -> None:
    text = render_env_outcome(_outcome(anchor_delta=None))
    low = text.lower()
    assert "unavailable" in low or "not available" in low
    # no fabricated verdict words when the arm did not run
    assert "→ **positive**" not in text and "→ **negative**" not in text


def test_forbidden_claim_in_limitation_raises() -> None:
    bad = _LIMITATION + " This predicts lung permeability in patients."
    with pytest.raises(ReportError):
        render_env_outcome(_outcome(limitation=bad))
