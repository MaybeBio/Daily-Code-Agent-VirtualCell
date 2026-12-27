"""P1.2 — outcome and state types (A&D §2.1, §2.3).

The implementer's own unit tests for the typed surfaces. They pin the three
Verify points P1.2 names (empty-limitation raises; `uncertainty_kind` is the
within-ensemble literal; `TokenRenewalRequired` carries no token) plus the
construction guards that make an invalid result unrepresentable.
"""

from __future__ import annotations

import pytest

from chipsim_transport.env.outcome import (
    UNCERTAINTY_WITHIN_ENSEMBLE,
    EnsemblePrediction,
    EnvError,
    MalformedCompoundError,
    TokenRenewalRequired,
    TransportOutcome,
)
from chipsim_transport.env.state import FOLD_NOVEL, EpisodeState
from chipsim_transport.runners.base import GpuLeg


def _prediction() -> EnsemblePrediction:
    return EnsemblePrediction(
        log_papp_mean=-5.0,
        log_papp_sd=0.3,
        papp_cm_s_mean=10.0**-5.0,
        efflux_propensity_mean=0.2,
        efflux_propensity_sd=0.05,
        n_members=5,
    )


def test_ensemble_prediction_is_within_ensemble() -> None:
    pred = _prediction()
    assert pred.uncertainty_kind == UNCERTAINTY_WITHIN_ENSEMBLE == "within_ensemble"


def test_ensemble_prediction_papp_is_linear_of_log_mean() -> None:
    pred = _prediction()
    assert pred.papp_cm_s_mean == pytest.approx(10.0**-5.0)


def test_ensemble_prediction_accepts_papp_as_settable_field() -> None:
    # A&D §2.1 lists `papp_cm_s_mean: float` (`10**log_papp_mean`) among the
    # frozen-dataclass fields, so it is supplied at construction, not a derived
    # read-only property. The one place the conversion happens is the ensemble's
    # `predict`, which passes `10**log_papp_mean`.
    pred = EnsemblePrediction(
        log_papp_mean=-5.0,
        log_papp_sd=0.3,
        papp_cm_s_mean=10.0**-5.0,
        efflux_propensity_mean=0.2,
        efflux_propensity_sd=0.05,
        n_members=5,
    )
    assert pred.papp_cm_s_mean == pytest.approx(10.0**-5.0)


def test_ensemble_prediction_rejects_relabelled_uncertainty() -> None:
    with pytest.raises(EnvError):
        EnsemblePrediction(
            log_papp_mean=-5.0,
            log_papp_sd=0.3,
            papp_cm_s_mean=10.0**-5.0,
            efflux_propensity_mean=0.2,
            efflux_propensity_sd=0.05,
            n_members=5,
            uncertainty_kind="epistemic",
        )


def test_ensemble_prediction_rejects_negative_sd() -> None:
    with pytest.raises(EnvError):
        EnsemblePrediction(
            log_papp_mean=-5.0,
            log_papp_sd=-0.1,
            papp_cm_s_mean=10.0**-5.0,
            efflux_propensity_mean=0.2,
            efflux_propensity_sd=0.05,
            n_members=5,
        )


def test_ensemble_prediction_rejects_single_member() -> None:
    with pytest.raises(EnvError):
        EnsemblePrediction(
            log_papp_mean=-5.0,
            log_papp_sd=0.0,
            papp_cm_s_mean=10.0**-5.0,
            efflux_propensity_mean=0.2,
            efflux_propensity_sd=0.0,
            n_members=1,
        )


def test_transport_outcome_requires_non_empty_limitation() -> None:
    with pytest.raises(EnvError):
        TransportOutcome(
            prediction=_prediction(),
            equilibrium_fraction=0.5,
            basolateral_exposure=1.0,
            limitation="   ",
            seed=0,
            config_digest="abc",
        )


def test_transport_outcome_defaults_anchor_delta_none() -> None:
    outcome = TransportOutcome(
        prediction=_prediction(),
        equilibrium_fraction=0.5,
        basolateral_exposure=1.0,
        limitation="Intestinal Caco-2 surrogate; not a lung model.",
        seed=0,
        config_digest="abc",
    )
    assert outcome.anchor_delta is None


def test_token_renewal_required_carries_host_and_leg_never_token() -> None:
    exc = TokenRenewalRequired(host="sandbox.sb.molab.run", leg=GpuLeg.CORPUS_PASS)
    assert exc.host == "sandbox.sb.molab.run"
    assert exc.leg is GpuLeg.CORPUS_PASS
    # No token attribute at all, and the rendered message quotes neither a token
    # nor a bearer header.
    assert not hasattr(exc, "token")
    assert "Bearer" not in str(exc)
    assert "token" not in str(exc).lower() or "renewed" in str(exc).lower()


def test_malformed_compound_error_is_an_env_error() -> None:
    assert issubclass(MalformedCompoundError, EnvError)


def test_episode_state_requires_non_empty_limitation() -> None:
    with pytest.raises(EnvError):
        EpisodeState(
            compound_id="c1",
            smiles="CCO",
            dose_uM=10.0,
            prediction=_prediction(),
            limitation="",
            fold_status=FOLD_NOVEL,
            seed=0,
            config_digest="abc",
            n_steps=0,
            times_s=(0.0,),
            c_apical=(10.0,),
            c_basolateral=(0.0,),
        )


def test_episode_state_rejects_unknown_fold_status() -> None:
    with pytest.raises(EnvError):
        EpisodeState(
            compound_id="c1",
            smiles="CCO",
            dose_uM=10.0,
            prediction=_prediction(),
            limitation="Intestinal surrogate; not a lung model.",
            fold_status="made_up",
            seed=0,
            config_digest="abc",
            n_steps=0,
            times_s=(0.0,),
            c_apical=(10.0,),
            c_basolateral=(0.0,),
        )


def test_episode_state_rejects_misaligned_trajectory() -> None:
    with pytest.raises(EnvError):
        EpisodeState(
            compound_id="c1",
            smiles="CCO",
            dose_uM=10.0,
            prediction=_prediction(),
            limitation="Intestinal surrogate; not a lung model.",
            fold_status=FOLD_NOVEL,
            seed=0,
            config_digest="abc",
            n_steps=1,
            times_s=(0.0, 1.0),
            c_apical=(10.0,),
            c_basolateral=(0.0,),
        )
