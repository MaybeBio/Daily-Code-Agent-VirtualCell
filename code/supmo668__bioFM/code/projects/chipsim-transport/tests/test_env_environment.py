"""P2.* — the five verbs over the fallback arm (A&D §2.3, §3).

The implementer's own unit tests for `TransportEnv`. Offline: the corpus and
arms are injected, the LBM arm is absent (UNAVAILABLE), no network, no GPU.
Grouped by verb as the plan's P2.1-P2.5 tasks land.
"""

from __future__ import annotations

import dataclasses
import os
from pathlib import Path

import numpy as np
import pytest

from chipsim_transport.corpus.ingest import canonical_id
from chipsim_transport.corpus.scaffold import assign_scaffolds
from chipsim_transport.corpus.split import scaffold_split
from chipsim_transport.env.config import EnvConfig
from chipsim_transport.env.environment import TransportEnv
from chipsim_transport.env.outcome import EnvError, MalformedCompoundError
from chipsim_transport.env.state import FOLD_HELD_OUT, FOLD_NOVEL, FOLD_TRAIN, FOLD_VAL
from chipsim_transport.features.base import ARM_FALLBACK, FeatureBlock
from chipsim_transport.features.fallback import FallbackArm
from chipsim_transport.sandbox.transport import TransportTrace

MODULE_ROOT = Path(__file__).resolve().parents[1]

# A novel candidate not in the fixture corpus (aspirin), and a malformed string.
NOVEL_SMILES = "CC(=O)Oc1ccccc1C(=O)O"
MALFORMED_SMILES = "C(C)(C)(C)(C)(C)C"  # pentavalent carbon: rdkit refuses it


def _config() -> EnvConfig:
    # K is small to keep the ensemble fit fast in unit tests.
    return EnvConfig.build(
        module_root=MODULE_ROOT,
        overrides={"ensemble_size": 4, "subsample": 0.7},
        fetch=lambda a: "MELEEACDEFGHIK",
    )


@pytest.fixture
def corpus(permeability_records, efflux_records):
    return assign_scaffolds([*permeability_records, *efflux_records])


def _env(corpus):
    return TransportEnv.configure(_config(), corpus=corpus)


# ------------------------------------------------------------------ P2.1 configure+reset


def test_configure_sets_the_weave_project() -> None:
    TransportEnv.configure(_config())
    assert os.environ["CHIPSIM_WANDB_PROJECT"] == "organ-chip-sim"


def test_reset_returns_state_with_finite_mean_and_within_ensemble_sd(corpus) -> None:
    state = _env(corpus).reset(smiles=NOVEL_SMILES)
    assert np.isfinite(state.prediction.log_papp_mean)
    assert np.isfinite(state.prediction.log_papp_sd)
    assert state.prediction.uncertainty_kind == "within_ensemble"
    assert state.fold_status == FOLD_NOVEL
    assert state.limitation.strip()
    # reset has not stepped: the trajectory is just the initial apical dose.
    assert state.c_basolateral == (0.0,)
    assert state.c_apical[0] == pytest.approx(state.dose_uM)


def test_reset_bagged_sd_is_strictly_positive_on_the_production_path(corpus) -> None:
    """K-3b on the real reset path: driven by env.yaml knobs (not a hand-wired
    fixture), the within-ensemble SD must be a genuine non-zero spread, so a
    vacuous zero-spread uncertainty cannot slip through the production config."""
    state = _env(corpus).reset(smiles=NOVEL_SMILES)
    assert state.prediction.log_papp_sd > 0.0


def test_reset_is_a_stage() -> None:
    assert getattr(TransportEnv.reset, "stage_name", None) == "env.reset"


def test_malformed_smiles_raises_and_emits_no_prediction(corpus) -> None:
    env = _env(corpus)
    with pytest.raises(MalformedCompoundError):
        env.reset(smiles=MALFORMED_SMILES)
    # No episode was recorded, so observe-style access is unavailable: a verb
    # that needs an episode raises rather than returning a stale/empty one.
    with pytest.raises(EnvError):
        env._require_episode()


def test_reset_refuses_a_synthetic_block(corpus) -> None:
    class _SyntheticArm:
        name = ARM_FALLBACK

        def featurize(self, records):
            real = FallbackArm().featurize(records)
            return FeatureBlock(
                arm=real.arm,
                compound_ids=real.compound_ids,
                matrix=real.matrix,
                feature_names=real.feature_names,
                synthetic=True,
            )

    env = TransportEnv.configure(_config(), corpus=corpus, fallback_arm=_SyntheticArm())
    with pytest.raises(EnvError):
        env.reset(smiles=NOVEL_SMILES)


def test_reset_is_deterministic_in_config_seed(corpus) -> None:
    a = _env(corpus).reset(smiles=NOVEL_SMILES)
    b = _env(corpus).reset(smiles=NOVEL_SMILES)
    assert a.prediction.log_papp_mean == b.prediction.log_papp_mean
    assert a.prediction.log_papp_sd == b.prediction.log_papp_sd
    assert a.config_digest == b.config_digest


# -------------------------------------------------------------------------- P2.2 step


def test_step_before_reset_raises(corpus) -> None:
    env = TransportEnv.configure(_config(), corpus=corpus)
    with pytest.raises(EnvError):
        env.step()


def test_reset_refuses_non_positive_dose(corpus) -> None:
    # The per-call override bypasses the config's own default validation, so the
    # reset guard (environment.py) is what refuses a non-positive dose here.
    env = _env(corpus)
    with pytest.raises(EnvError):
        env.reset(smiles=NOVEL_SMILES, dose_uM=0.0)


def test_step_refuses_non_positive_dt(corpus) -> None:
    env = _env(corpus)
    env.reset(smiles=NOVEL_SMILES)
    with pytest.raises(EnvError):
        env.step(dt_s=0.0)
    with pytest.raises(EnvError):
        env.step(dt_s=-1.0)


def test_step_is_a_stage() -> None:
    assert getattr(TransportEnv.step, "stage_name", None) == "env.step"


def test_step_conserves_mass_and_stays_non_negative(corpus) -> None:
    env = _env(corpus)
    env.reset(smiles=NOVEL_SMILES)
    state = env.step()
    for _ in range(5):
        state = env.step()
    trace = TransportTrace(
        times_s=state.times_s,
        c_apical=state.c_apical,
        c_basolateral=state.c_basolateral,
        barrier=env.config.barrier,
    )
    trace.assert_mass_conserved()
    assert all(c >= 0 for c in state.c_apical)
    assert all(c >= 0 for c in state.c_basolateral)
    # Passive transport moves some mass to the basolateral side over time.
    assert state.c_basolateral[-1] > 0.0
    assert state.n_steps == 6


# ----------------------------------------------------------------------- P2.3 observe


def test_observe_returns_state_u1_and_limitation(corpus) -> None:
    env = _env(corpus)
    env.reset(smiles=NOVEL_SMILES)
    obs = env.observe()
    assert obs.prediction.uncertainty_kind == "within_ensemble"
    assert obs.limitation.strip()
    assert np.isfinite(obs.prediction.log_papp_sd)


def test_observe_twice_without_step_is_identical(corpus) -> None:
    env = _env(corpus)
    env.reset(smiles=NOVEL_SMILES)
    assert env.observe() == env.observe()


def test_observe_is_not_a_stage() -> None:
    # A pure read must not trace or checkpoint (A&D §2.3).
    assert not hasattr(TransportEnv.observe, "stage_name")


# ------------------------------------------------------------------------- P2.4 score


def test_score_returns_finite_outcome_with_u1_and_limitation(corpus) -> None:
    env = _env(corpus)
    env.reset(smiles=NOVEL_SMILES)
    env.step()
    outcome = env.score()
    assert np.isfinite(outcome.equilibrium_fraction)
    assert np.isfinite(outcome.basolateral_exposure)
    assert outcome.prediction.uncertainty_kind == "within_ensemble"
    assert outcome.limitation.strip()


def test_score_is_a_stage() -> None:
    assert getattr(TransportEnv.score, "stage_name", None) == "env.score"


def test_score_is_exactly_reproducible_at_fixed_config_seed(corpus) -> None:
    def run():
        env = TransportEnv.configure(_config(), corpus=corpus)
        env.reset(smiles=NOVEL_SMILES)
        env.step()
        env.step()
        return env.score()

    a, b = run(), run()
    assert a.prediction.log_papp_mean == b.prediction.log_papp_mean
    assert a.equilibrium_fraction == b.equilibrium_fraction
    assert a.basolateral_exposure == b.basolateral_exposure
    assert a.config_digest == b.config_digest


# --------------------------------------------- P2.5 five-verb sanity case + Weave scope


def test_five_verb_sanity_case_runs_on_cpu_with_lbm_unavailable(corpus) -> None:
    env = TransportEnv.configure(_config(), corpus=corpus)  # configure
    env.reset(smiles=NOVEL_SMILES)  # reset
    env.step()  # step
    env.observe()  # observe
    outcome = env.score()  # score
    assert np.isfinite(outcome.prediction.log_papp_mean)
    assert outcome.limitation.strip()
    # Pre-Phase-5 the LBM arm is UNAVAILABLE, so there is no anchor delta -- an
    # honest None, never a fabricated number.
    assert outcome.anchor_delta is None


def test_resolved_weave_target_is_organ_chip_sim() -> None:
    from chipsim_transport.obs.weave import TracingConfig

    TransportEnv.configure(_config())
    assert TracingConfig.from_env().target == "wildcard-ml/organ-chip-sim"


def test_unreachable_weave_backend_fails_closed(monkeypatch) -> None:
    from chipsim_transport.obs.weave import (
        TracingError,
        init_tracing,
        reset_tracing_for_tests,
    )

    monkeypatch.delenv("WANDB_API_KEY", raising=False)
    monkeypatch.setenv("CHIPSIM_TRACING", "on")
    monkeypatch.setenv("CHIPSIM_WANDB_PROJECT", "organ-chip-sim")
    reset_tracing_for_tests()
    try:
        with pytest.raises(TracingError):
            init_tracing()
    finally:
        reset_tracing_for_tests()


# ------------------------------------------------------------------ QG coverage adds


def _linear_config() -> EnvConfig:
    return EnvConfig.build(
        module_root=MODULE_ROOT,
        overrides={"ensemble_size": 4, "subsample": 0.7, "surrogate_model": "linear"},
        fetch=lambda a: "MELEEACDEFGHIK",
    )


def test_reset_bagged_sd_is_strictly_positive_on_the_linear_path(corpus) -> None:
    """F-COV-LINEAR: the `linear` surrogate members get real between-member spread.

    Ridge/LogReg ignore `subsample`/`max_features`, so the spread on the linear
    path comes solely from the record-level bootstrap (A&D §5.1, D-2). The
    strict-SD seal must hold on `linear` too, not just the shipped `gbt` default.
    """
    state = TransportEnv.configure(_linear_config(), corpus=corpus).reset(smiles=NOVEL_SMILES)
    assert state.prediction.log_papp_sd > 0.0


def test_fold_status_reports_non_novel_branches_via_reset(permeability_records) -> None:
    """F-COV-FOLD: an in-sample compound is reported train/val/held_out, not novel.

    The A&D §2.3 step-3 guarantee (an in-sample read is never silently presented
    as out-of-sample) rests on the non-novel `_fold_status` branches, which the
    name-keyed fixture corpus never reaches. Here the corpus ids ARE the canonical
    SMILES, so a reset on a corpus compound's SMILES lands in its frozen fold.
    """
    canon = [
        dataclasses.replace(r, compound_id=canonical_id(r.smiles)) for r in permeability_records
    ]
    corpus = assign_scaffolds(canon)
    config = _config()
    split = scaffold_split(corpus, seed=config.seed)
    env = TransportEnv.configure(config, corpus=corpus)
    smiles_by_id = {r.compound_id: r.smiles for r in canon}

    checked = []
    for fold_ids, expected in (
        (split.train, FOLD_TRAIN),
        (split.val, FOLD_VAL),
        (split.held_out, FOLD_HELD_OUT),
    ):
        if not fold_ids:
            continue
        cid = fold_ids[0]
        state = env.reset(smiles=smiles_by_id[cid])
        assert state.fold_status == expected
        checked.append(expected)
    # train is always populated; assert we actually exercised a non-novel branch.
    assert FOLD_TRAIN in checked


def test_score_before_any_step_is_a_valid_zero_step_outcome(corpus) -> None:
    """F-COV-ZEROSTEP: scoring right after reset (no step) is a legal call.

    The single-point trajectory must give a finite exposure (0.0) and a finite
    equilibrium fraction without a divide-by-zero, and the outcome still carries
    U1 and the mandatory limitation.
    """
    env = _env(corpus)
    env.reset(smiles=NOVEL_SMILES)
    outcome = env.score()
    assert outcome.basolateral_exposure == pytest.approx(0.0)
    assert np.isfinite(outcome.equilibrium_fraction)
    assert outcome.prediction.uncertainty_kind == "within_ensemble"
    assert outcome.limitation.strip()
    assert outcome.anchor_delta is None


def test_observe_and_score_before_reset_raise(corpus) -> None:
    """F-COV-NOEP: observe() and score() share the no-episode guard with step()."""
    env = _env(corpus)
    with pytest.raises(EnvError):
        env.observe()
    with pytest.raises(EnvError):
        env.score()


def test_step_explicit_dt_matches_simulate_and_varying_dt_rescales(corpus) -> None:
    """F-COV-DT: pin the documented dt contract (A&D §3).

    `step` recomputes `simulate(..., duration=n_steps*dt)` with the CURRENT call's
    dt. A single explicit dt lands the endpoint at that dt; a SECOND step at a
    different dt rescales the whole timeline to `n_steps * dt_last` (40 s, not the
    30 s a mixed-resolution accumulation would give) — the documented behaviour,
    pinned so a silent change to it is caught.
    """
    env = _env(corpus)
    env.reset(smiles=NOVEL_SMILES)
    s1 = env.step(dt_s=10.0)
    assert s1.n_steps == 1
    assert s1.times_s[-1] == pytest.approx(10.0)
    s2 = env.step(dt_s=20.0)
    assert s2.n_steps == 2
    assert s2.times_s[-1] == pytest.approx(40.0)
