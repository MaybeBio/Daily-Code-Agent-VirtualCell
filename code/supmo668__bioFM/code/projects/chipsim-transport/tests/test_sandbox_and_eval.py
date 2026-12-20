"""T10/T11/T12 — sandbox invariants, the pre-registered null bar, the harness."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from chipsim_transport.corpus.scaffold import assign_scaffolds
from chipsim_transport.corpus.split import LeakageError
from chipsim_transport.eval.harness import (
    METRIC_RMSE,
    METRIC_SPEARMAN,
    ArmScore,
    ArmUnavailableError,
    EvalHarness,
    SeedError,
    SyntheticDataError,
)
from chipsim_transport.eval.nullbar import (
    VERDICT_NEGATIVE,
    VERDICT_NULL,
    VERDICT_POSITIVE,
    NullBar,
    NullBarError,
    content_hash,
    load_null_bar,
)
from chipsim_transport.features.base import ARM_FALLBACK, ARM_LBM, FeatureBlock
from chipsim_transport.features.fallback import FallbackArm
from chipsim_transport.provenance import ProvenanceError, assumed
from chipsim_transport.sandbox.barrier import BarrierParams, load_barrier
from chipsim_transport.sandbox.transport import SandboxError, simulate

CONFIGS = Path(__file__).resolve().parents[1] / "configs"
SEEDS = (0, 1, 2, 3, 4)


@pytest.fixture
def barrier() -> BarrierParams:
    return BarrierParams(
        area_cm2=1.0,
        volume_apical_ml=0.5,
        volume_basolateral_ml=1.5,
        provenance={
            "area_cm2": assumed("test", width="w"),
            "volume_apical_ml": assumed("test", width="w"),
            "volume_basolateral_ml": assumed("test", width="w"),
        },
    )


# ----------------------------------------------------------------- T10 barrier


def test_barrier_refuses_an_untagged_parameter() -> None:
    with pytest.raises(ProvenanceError, match="no provenance"):
        BarrierParams(
            area_cm2=1.0,
            volume_apical_ml=0.5,
            volume_basolateral_ml=1.5,
            provenance={"area_cm2": assumed("test", width="w")},
        )


def test_barrier_refuses_a_non_positive_value() -> None:
    with pytest.raises(ValueError, match="must be positive"):
        BarrierParams(
            area_cm2=0.0,
            volume_apical_ml=0.5,
            volume_basolateral_ml=1.5,
            provenance={
                k: assumed("t", width="w")
                for k in ("area_cm2", "volume_apical_ml", "volume_basolateral_ml")
            },
        )


def test_shipped_barrier_config_loads_with_provenance() -> None:
    b = load_barrier(CONFIGS / "barrier.yaml")
    assert set(b.provenance) >= {"area_cm2", "volume_apical_ml", "volume_basolateral_ml"}


# ---------------------------------------------------------------- T10 sandbox


def test_mass_is_conserved_as_amount(barrier: BarrierParams) -> None:
    # Amount, not concentration: with unequal volumes concentration is NOT
    # conserved, so asserting on it would assert something false.
    trace = simulate(1e-5, 0.0, barrier, dose_uM=100.0, duration_s=600.0, dt_s=1.0)
    trace.assert_mass_conserved()


def test_concentration_sum_is_not_conserved_with_unequal_volumes(
    barrier: BarrierParams,
) -> None:
    # Guards the reason the trace carries the barrier at all.
    trace = simulate(1e-5, 0.0, barrier, dose_uM=100.0, duration_s=600.0, dt_s=1.0)
    csum = [a + b for a, b in zip(trace.c_apical, trace.c_basolateral, strict=True)]
    assert abs(csum[-1] - csum[0]) > 1e-9


def test_system_relaxes_toward_equilibrium(barrier: BarrierParams) -> None:
    trace = simulate(1e-4, 0.0, barrier, dose_uM=100.0, duration_s=3600.0, dt_s=1.0)
    assert trace.c_basolateral[-1] > trace.c_basolateral[0]
    assert trace.c_apical[-1] < trace.c_apical[0]
    assert 0.0 <= trace.equilibrium_fraction <= 1.0


def test_higher_permeability_equilibrates_sooner(barrier: BarrierParams) -> None:
    slow = simulate(1e-6, 0.0, barrier, dose_uM=100.0, duration_s=600.0, dt_s=1.0)
    fast = simulate(1e-4, 0.0, barrier, dose_uM=100.0, duration_s=600.0, dt_s=1.0)
    assert fast.c_basolateral[-1] > slow.c_basolateral[-1]


def test_zero_permeability_means_no_transport(barrier: BarrierParams) -> None:
    trace = simulate(0.0, 0.0, barrier, dose_uM=100.0, duration_s=600.0, dt_s=1.0)
    assert all(c == 0.0 for c in trace.c_basolateral)
    assert all(c == 100.0 for c in trace.c_apical)


def test_total_efflux_abolishes_transport(barrier: BarrierParams) -> None:
    trace = simulate(1e-4, 1.0, barrier, dose_uM=100.0, duration_s=600.0, dt_s=1.0)
    assert all(c == 0.0 for c in trace.c_basolateral)


def test_efflux_reduces_transport(barrier: BarrierParams) -> None:
    none = simulate(1e-4, 0.0, barrier, dose_uM=100.0, duration_s=600.0, dt_s=1.0)
    some = simulate(1e-4, 0.5, barrier, dose_uM=100.0, duration_s=600.0, dt_s=1.0)
    assert some.c_basolateral[-1] < none.c_basolateral[-1]


def test_unstable_step_is_refused_rather_than_returned(barrier: BarrierParams) -> None:
    # A too-large step yields an oscillating, possibly negative curve that still
    # looks like a transport result.
    with pytest.raises(SandboxError, match="too large to integrate stably"):
        simulate(1.0, 0.0, barrier, dose_uM=100.0, duration_s=600.0, dt_s=60.0)


def test_concentrations_never_go_negative(barrier: BarrierParams) -> None:
    trace = simulate(1e-4, 0.0, barrier, dose_uM=100.0, duration_s=3600.0, dt_s=1.0)
    assert min(trace.c_apical) >= 0.0
    assert min(trace.c_basolateral) >= 0.0


@pytest.mark.parametrize(
    ("papp", "efflux", "dose"),
    [(-1.0, 0.0, 10.0), (1e-6, 1.5, 10.0), (1e-6, -0.1, 10.0), (1e-6, 0.0, -1.0)],
)
def test_invalid_inputs_are_refused(barrier, papp, efflux, dose) -> None:
    with pytest.raises(SandboxError):
        simulate(papp, efflux, barrier, dose_uM=dose, duration_s=60.0, dt_s=1.0)


# ---------------------------------------------------------------- T11 null bar


def bar(sd_multiple: float = 2.0) -> NullBar:
    metrics = {"rmse": "lower_is_better", "spearman": "higher_is_better"}
    return NullBar(
        sd_multiple=sd_multiple,
        registered_sha256=content_hash(sd_multiple, metrics),
        metrics=metrics,
    )


def test_delta_inside_the_band_is_a_null() -> None:
    assert bar().verdict(value=-0.1, spread=1.0, metric="rmse") == VERDICT_NULL


def test_clear_improvement_on_a_lower_is_better_metric_is_positive() -> None:
    # RMSE down by 3 SD is an improvement.
    assert bar().verdict(value=-3.0, spread=1.0, metric="rmse") == VERDICT_POSITIVE


def test_clear_regression_on_a_lower_is_better_metric_is_negative() -> None:
    assert bar().verdict(value=3.0, spread=1.0, metric="rmse") == VERDICT_NEGATIVE


def test_direction_is_respected_for_higher_is_better() -> None:
    assert bar().verdict(value=3.0, spread=1.0, metric="spearman") == VERDICT_POSITIVE
    assert bar().verdict(value=-3.0, spread=1.0, metric="spearman") == VERDICT_NEGATIVE


def test_zero_spread_does_not_manufacture_significance() -> None:
    # Every seed agreeing exactly much more often means a degenerate setup than
    # a real effect.
    assert bar().verdict(value=5.0, spread=0.0, metric="spearman") == VERDICT_NULL


def test_unregistered_metric_has_no_verdict() -> None:
    with pytest.raises(NullBarError, match="no pre-registered direction"):
        bar().verdict(value=1.0, spread=1.0, metric="roc_auc")


def test_shipped_null_bar_is_stamped_and_loads() -> None:
    loaded = load_null_bar(CONFIGS / "nullbar.yaml")
    assert loaded.sd_multiple == 2.0


def test_a_moved_bar_is_refused(tmp_path: Path) -> None:
    # The whole point: after the fact nobody can tell a bar set in advance from
    # one nudged once the delta came in. So the hash, not the promise.
    import yaml

    raw = yaml.safe_load((CONFIGS / "nullbar.yaml").read_text())
    raw["sd_multiple"] = 1.0  # moved, stamp untouched
    p = tmp_path / "nullbar.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(NullBarError, match="changed since it was registered"):
        load_null_bar(p)


def test_missing_bar_is_refused(tmp_path: Path) -> None:
    with pytest.raises(NullBarError, match="no pre-registered null bar"):
        load_null_bar(tmp_path / "nope.yaml")


# ----------------------------------------------------------------- T12 harness


@pytest.fixture
def scored(permeability_records, efflux_records):
    # AM-6: the harness derives the scaffold split per seed, so the fixture no
    # longer builds one -- it hands the harness the records and a real arm.
    records = assign_scaffolds([*permeability_records, *efflux_records])
    block = FallbackArm().featurize(records)
    return records, block


def test_fewer_than_five_seeds_is_refused(scored) -> None:
    records, block = scored
    h = EvalHarness(bar())
    with pytest.raises(SeedError, match="5 required"):
        h.score_arm(block, records, seeds=(0, 1), metric=METRIC_RMSE)


def test_duplicate_seeds_are_refused(scored) -> None:
    records, block = scored
    h = EvalHarness(bar())
    with pytest.raises(SeedError, match="duplicate seeds"):
        h.score_arm(block, records, seeds=(0, 0, 1, 2, 3), metric=METRIC_RMSE)


def test_synthetic_block_cannot_be_scored(scored) -> None:
    # The integrity rule: synthetic may reach a test, never a result.
    records, block = scored
    fake = FeatureBlock(
        arm=ARM_LBM,
        compound_ids=block.compound_ids,
        matrix=np.zeros_like(block.matrix),
        feature_names=block.feature_names,
        synthetic=True,
    )
    h = EvalHarness(bar())
    with pytest.raises(SyntheticDataError, match="synthetic"):
        h.score_arm(fake, records, seeds=SEEDS, metric=METRIC_RMSE)


def test_unavailable_arm_cannot_be_scored_directly(scored) -> None:
    records, _ = scored
    h = EvalHarness(bar())
    with pytest.raises(ArmUnavailableError, match="did not run"):
        h.score_arm(
            FeatureBlock.unavailable(ARM_LBM, "molab terminated"),
            records,
            seeds=SEEDS,
            metric=METRIC_RMSE,
        )


def test_leakage_is_rechecked_at_score_time(scored, monkeypatch) -> None:
    # AM-6: the split is derived per seed from the scored records, so the old
    # "corpus drifts between split time and score time" path is no longer
    # constructible through the public API. The score-time re-check (M7) still
    # exists as defence in depth; force a corrupted split to prove the harness
    # surfaces LeakageError at score time rather than scoring through it.
    records, block = scored
    import chipsim_transport.eval.harness as harness_mod

    class _BadSplit:
        def assert_scaffold_disjoint(self, records) -> None:
            raise LeakageError("forced: a scaffold spans two folds")

    monkeypatch.setattr(harness_mod, "scaffold_split", lambda *a, **k: _BadSplit())
    h = EvalHarness(bar())
    with pytest.raises(LeakageError):
        h.score_arm(block, records, seeds=SEEDS, metric=METRIC_RMSE)


def test_score_arm_reports_every_seed(scored) -> None:
    records, block = scored
    h = EvalHarness(bar())
    s = h.score_arm(block, records, seeds=SEEDS, metric=METRIC_RMSE)
    assert len(s.per_seed) == len(SEEDS)
    assert s.mean >= 0.0


def test_spread_is_the_sample_sd() -> None:
    import statistics

    s = ArmScore(arm="x", metric="rmse", per_seed=(1.0, 2.0, 3.0, 4.0, 5.0))
    assert s.spread == pytest.approx(statistics.stdev([1, 2, 3, 4, 5]))


def test_single_value_spread_is_zero_not_an_error() -> None:
    assert ArmScore(arm="x", metric="rmse", per_seed=(1.0,)).spread == 0.0


def test_score_completes_with_an_unavailable_arm(scored) -> None:
    """The normal state of this branch: molab terminated, LBM arm absent.

    score() must neither raise nor invent the arm.
    """
    records, block = scored
    h = EvalHarness(bar())
    report = h.score(
        {
            ARM_FALLBACK: block,
            ARM_LBM: FeatureBlock.unavailable(ARM_LBM, "molab sandbox terminated"),
        },
        records,
        seeds=SEEDS,
        metrics=(METRIC_RMSE,),
    )
    assert not report.complete
    assert ARM_LBM in report.unavailable
    assert "terminated" in report.unavailable[ARM_LBM]
    assert ARM_FALLBACK in report.arms  # the arm that ran was still scored
    assert report.deltas == ()  # and no delta was invented across the gap


def test_score_emits_a_delta_when_both_arms_ran(scored) -> None:
    records, block = scored
    # A second real arm: a deterministic linear projection of the same features.
    other = FeatureBlock(
        arm=ARM_LBM,
        compound_ids=block.compound_ids,
        matrix=block.matrix * 1.5,
        feature_names=block.feature_names,
    )
    h = EvalHarness(bar())
    report = h.score(
        {ARM_FALLBACK: block, ARM_LBM: other},
        records,
        seeds=SEEDS,
        metrics=(METRIC_RMSE,),
    )
    assert report.complete
    assert len(report.deltas) == 1
    d = report.deltas[0]
    assert d.verdict in {VERDICT_POSITIVE, VERDICT_NULL, VERDICT_NEGATIVE}
    assert d.spread >= 0.0


def test_delta_refuses_to_compare_different_metrics() -> None:
    h = EvalHarness(bar())
    a = ArmScore(arm=ARM_LBM, metric=METRIC_RMSE, per_seed=(1.0, 1.0, 1.0, 1.0, 1.0))
    b = ArmScore(arm=ARM_FALLBACK, metric=METRIC_SPEARMAN, per_seed=(1.0, 1.0, 1.0, 1.0, 1.0))
    with pytest.raises(ValueError, match="cannot compare"):
        h.delta(a, b)


def test_delta_pools_both_arms_spread() -> None:
    h = EvalHarness(bar())
    a = ArmScore(arm=ARM_LBM, metric=METRIC_RMSE, per_seed=(1.0, 2.0, 3.0, 4.0, 5.0))
    b = ArmScore(arm=ARM_FALLBACK, metric=METRIC_RMSE, per_seed=(2.0, 3.0, 4.0, 5.0, 6.0))
    d = h.delta(a, b)
    assert d.spread == pytest.approx(np.sqrt(a.spread**2 + b.spread**2))
    assert d.value == pytest.approx(a.mean - b.mean)
