"""P3.1 — score(include_anchor=True) over the frozen anchor (A&D §6, §A5).

No GPU: the LBM arm is UNAVAILABLE, so the harness emits no `Delta` and the env
reports `anchor_delta=None` with the arm recorded unavailable (honest, R3). The
fallback arm is scored over the pinned >=5 seeds; the null bar refuses a moved
bar; and the positive|null|negative verdict logic is exercised directly on
fabricated `ArmScore`s (already-landed code).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from chipsim_transport.corpus.scaffold import assign_scaffolds
from chipsim_transport.env.config import EnvConfig
from chipsim_transport.env.environment import TransportEnv
from chipsim_transport.eval.harness import METRIC_RMSE, ArmScore, EvalHarness, SeedError
from chipsim_transport.eval.nullbar import (
    VERDICT_NEGATIVE,
    VERDICT_NULL,
    VERDICT_POSITIVE,
    NullBarError,
    load_null_bar,
)
from chipsim_transport.features.base import ARM_FALLBACK, ARM_LBM, FeatureBlock
from chipsim_transport.features.fallback import FallbackArm

MODULE_ROOT = Path(__file__).resolve().parents[1]
NOVEL_SMILES = "CC(=O)Oc1ccccc1C(=O)O"


def _config() -> EnvConfig:
    return EnvConfig.build(
        module_root=MODULE_ROOT,
        overrides={"ensemble_size": 4},
        fetch=lambda a: "MELEEACDEFGHIK",
    )


@pytest.fixture
def corpus(permeability_records, efflux_records):
    return assign_scaffolds([*permeability_records, *efflux_records])


def test_anchor_has_no_delta_while_lbm_unavailable(corpus) -> None:
    env = TransportEnv.configure(_config(), corpus=corpus)  # no LBM arm
    env.reset(smiles=NOVEL_SMILES)
    outcome = env.score(include_anchor=True)
    # LBM UNAVAILABLE -> harness emits no Delta -> None, never fabricated.
    assert outcome.anchor_delta is None


def test_summary_only_score_never_runs_the_anchor(corpus) -> None:
    env = TransportEnv.configure(_config(), corpus=corpus)
    env.reset(smiles=NOVEL_SMILES)
    assert env.score(include_anchor=False).anchor_delta is None


class _StubLbmArm:
    """A fake LBM arm that re-badges the fallback features under ARM_LBM.

    With a non-None lbm_arm, BOTH arms score and the harness emits a real
    `Delta` through `env.score(include_anchor=True)` -- the only code path that
    produces a non-None `anchor_delta`, which the UNAVAILABLE-only tests never
    reach. Identical features make the delta exactly zero (an honest NULL),
    which keeps the test deterministic while still exercising the branch.
    """

    name = ARM_LBM

    def featurize(self, records):
        block = FallbackArm().featurize(records)
        return FeatureBlock(
            arm=ARM_LBM,
            compound_ids=block.compound_ids,
            matrix=block.matrix,
            feature_names=block.feature_names,
        )


def test_anchor_delta_present_when_both_arms_score(corpus) -> None:
    env = TransportEnv.configure(_config(), corpus=corpus, lbm_arm=_StubLbmArm())
    env.reset(smiles=NOVEL_SMILES)
    outcome = env.score(include_anchor=True)
    # Both arms scored -> a real Delta attaches (not None), on the RMSE metric.
    assert outcome.anchor_delta is not None
    assert outcome.anchor_delta.metric == METRIC_RMSE
    # Identical arm features -> identical per-seed RMSE -> zero delta, honest NULL.
    assert outcome.anchor_delta.value == pytest.approx(0.0, abs=1e-9)
    assert outcome.anchor_delta.verdict == VERDICT_NULL


class _SyntheticLbmArm:
    """A fake LBM arm whose features are marked `synthetic=True`.

    The integrity spine (§A3) must refuse synthetic data on every path that
    produces a result -- including the anchor-evaluation leg that
    `score(include_anchor=True)` opens, not only `reset`/`fit`. reset still fits
    on the (non-synthetic) fallback arm and succeeds; the synthetic LBM block is
    reached only when the harness scores both arms for the delta.
    """

    name = ARM_LBM

    def featurize(self, records):
        block = FallbackArm().featurize(records)
        return FeatureBlock(
            arm=ARM_LBM,
            compound_ids=block.compound_ids,
            matrix=block.matrix,
            feature_names=block.feature_names,
            synthetic=True,
        )


def test_anchor_refuses_a_synthetic_lbm_arm(corpus) -> None:
    from chipsim_transport.eval.harness import SyntheticDataError

    env = TransportEnv.configure(_config(), corpus=corpus, lbm_arm=_SyntheticLbmArm())
    env.reset(smiles=NOVEL_SMILES)  # fits on the non-synthetic fallback arm, ok
    with pytest.raises(SyntheticDataError):
        env.score(include_anchor=True)  # the harness leg must refuse the synthetic arm


def test_fallback_arm_is_scored_over_the_pinned_anchor_seeds(corpus) -> None:
    cfg = _config()
    harness = EvalHarness(load_null_bar(MODULE_ROOT / "configs" / "nullbar.yaml"))
    fallback = FallbackArm().featurize(corpus)
    lbm = FeatureBlock.unavailable(ARM_LBM, "no runner (pre-Phase-5)")
    report = harness.score(
        {ARM_FALLBACK: fallback, ARM_LBM: lbm},
        corpus,
        seeds=cfg.anchor_seeds,
        metrics=(METRIC_RMSE,),
    )
    assert len(report.arms[ARM_FALLBACK][METRIC_RMSE].per_seed) == len(cfg.anchor_seeds)
    assert len(cfg.anchor_seeds) >= 5
    assert ARM_LBM in report.unavailable
    assert report.deltas == ()  # no delta without both arms


def test_harness_refuses_fewer_than_five_seeds(corpus) -> None:
    harness = EvalHarness(load_null_bar(MODULE_ROOT / "configs" / "nullbar.yaml"))
    fallback = FallbackArm().featurize(corpus)
    with pytest.raises(SeedError):
        harness.score({ARM_FALLBACK: fallback}, corpus, seeds=(1, 2, 3), metrics=(METRIC_RMSE,))


def test_moved_null_bar_is_refused(tmp_path) -> None:
    src = (MODULE_ROOT / "configs" / "nullbar.yaml").read_text(encoding="utf-8")
    moved = src.replace("sd_multiple: 2.0", "sd_multiple: 1.5")
    assert "sd_multiple: 1.5" in moved  # the nudge happened, stamp unchanged
    doctored = tmp_path / "nullbar.yaml"
    doctored.write_text(moved, encoding="utf-8")
    with pytest.raises(NullBarError):
        load_null_bar(doctored)


def test_verdict_logic_positive_null_negative() -> None:
    harness = EvalHarness(load_null_bar(MODULE_ROOT / "configs" / "nullbar.yaml"))
    # rmse is lower_is_better; sd_multiple = 2.0. Pooled spread ~0.021, bar ~0.042.
    low = ArmScore(ARM_LBM, METRIC_RMSE, (0.10, 0.12, 0.11, 0.09, 0.13))
    high = ArmScore(ARM_FALLBACK, METRIC_RMSE, (0.50, 0.52, 0.48, 0.51, 0.49))
    mid = ArmScore(ARM_FALLBACK, METRIC_RMSE, (0.11, 0.13, 0.10, 0.12, 0.09))

    assert harness.delta(low, high).verdict == VERDICT_POSITIVE  # big improvement
    assert harness.delta(low, mid).verdict == VERDICT_NULL  # within the band
    assert harness.delta(high, low).verdict == VERDICT_NEGATIVE  # worse than fallback
