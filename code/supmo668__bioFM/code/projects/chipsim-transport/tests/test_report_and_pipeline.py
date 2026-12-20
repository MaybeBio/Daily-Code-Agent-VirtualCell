"""Phase 4: the report, the pipeline wiring and the CLI.

The theme of this file is that the *reporting* layer is the last place a
fabricated or absent number could get published as a finding, so most of these
tests are about what the code refuses to say rather than what it says.
"""

from __future__ import annotations

from datetime import date

import numpy as np
import pytest

from chipsim_transport.corpus.ingest import CompoundRecord
from chipsim_transport.corpus.split import Split
from chipsim_transport.eval.harness import (
    METRIC_RMSE,
    METRIC_SPEARMAN,
    ArmScore,
    ArmUnavailableError,
    Delta,
    EvalReport,
    SyntheticDataError,
)
from chipsim_transport.eval.nullbar import VERDICT_NULL, VERDICT_POSITIVE, NullBar
from chipsim_transport.features.base import ARM_FALLBACK, ARM_LBM, FeatureBlock
from chipsim_transport.provenance import cited
from chipsim_transport.report import (
    FORBIDDEN_CLAIMS,
    REQUIRED_SECTIONS,
    ReportError,
    render_report,
)
from chipsim_transport.surrogate.model import TASK_PERMEABILITY

# ── helpers ──────────────────────────────────────────────────────────────────


def _score(arm: str, metric: str, values: tuple[float, ...]) -> ArmScore:
    return ArmScore(arm=arm, metric=metric, per_seed=values)


def _bar() -> NullBar:
    return NullBar(
        sd_multiple=2.0,
        registered_sha256="0" * 64,
        metrics=(METRIC_RMSE, METRIC_SPEARMAN),
    )


def _block(arm: str, ids: tuple[str, ...], *, synthetic: bool = False) -> FeatureBlock:
    rng = np.random.default_rng(0)
    return FeatureBlock(
        arm=arm,
        compound_ids=ids,
        matrix=rng.normal(size=(len(ids), 2)),
        feature_names=("a", "b"),
        synthetic=synthetic,
    )


def _split(ids: tuple[str, ...]) -> Split:
    return Split(train=(ids[0],), val=(ids[1],), held_out=(ids[2],))


def _complete_report() -> EvalReport:
    lbm = _score(ARM_LBM, METRIC_RMSE, (1.0, 1.1, 0.9, 1.05, 0.95))
    fb = _score(ARM_FALLBACK, METRIC_RMSE, (1.2, 1.3, 1.1, 1.25, 1.15))
    delta = Delta(
        metric=METRIC_RMSE,
        lbm=lbm,
        fallback=fb,
        value=-0.2,
        spread=0.05,
        null_bar=_bar(),
        verdict=VERDICT_POSITIVE,
    )
    return EvalReport(
        arms={ARM_LBM: {METRIC_RMSE: lbm}, ARM_FALLBACK: {METRIC_RMSE: fb}},
        deltas=(delta,),
        unavailable={},
        seeds=(0, 1, 2, 3, 4),
    )


def _incomplete_report() -> EvalReport:
    fb = _score(ARM_FALLBACK, METRIC_RMSE, (1.2, 1.3, 1.1, 1.25, 1.15))
    return EvalReport(
        arms={ARM_FALLBACK: {METRIC_RMSE: fb}},
        deltas=(),
        unavailable={ARM_LBM: "runner 'molab' is not usable [terminated]"},
        seeds=(0, 1, 2, 3, 4),
    )


IDS = ("c1", "c2", "c3")

#: Three scaffold-distinct compounds, one per fold, so the M7 re-check at
#: score time passes and the test is about the guard under it.
_SMILES = ("c1ccc2ccccc2c1O", "c1ccc2ncccc2c1", "c1ccc(-c2ccccc2)cc1")


def _records(ids: tuple[str, ...]) -> list[CompoundRecord]:
    from chipsim_transport.corpus.scaffold import assign_scaffolds

    return assign_scaffolds(
        [
            CompoundRecord(
                compound_id=cid,
                smiles=smi,
                source_id=cid,
                source="Caco2_Wang",
                target=-6.0 - i * 0.5,
                task=TASK_PERMEABILITY,
                provenance=cited(
                    source="TDC ADME(name='Caco2_Wang')",
                    quote=f"Drug_ID={cid!r}, Drug={smi!r}",
                    retrieved=date(2026, 12, 19),
                ),
            )
            for i, (cid, smi) in enumerate(zip(ids, _SMILES, strict=True))
        ]
    )


# ── the NaN regression ───────────────────────────────────────────────────────
# These two exist because the unit suite passed while the real run died: the
# tests fed plain Python floats, and the pipeline feeds numpy scalars.


def test_spread_accepts_numpy_scalars() -> None:
    """The real harness produces numpy scalars, so the SD must accept them.

    statistics.stdev raises "'float' object has no attribute 'numerator'" on
    these, which is an error message that sends you to entirely the wrong
    place. Feeding plain floats here -- as the first version of this test did
    -- is exactly how the bug survived to the first end-to-end run.
    """
    values = tuple(np.float64(v) for v in (1.0, 1.5, 2.0, 2.5, 3.0))
    score = ArmScore(arm=ARM_FALLBACK, metric=METRIC_RMSE, per_seed=values)
    assert score.spread == pytest.approx(0.7905694, rel=1e-6)
    assert score.mean == pytest.approx(2.0)


def test_spread_matches_numpy_ddof_one() -> None:
    values = (0.3, 0.9, 0.1, 0.7, 0.44)
    score = ArmScore(arm=ARM_FALLBACK, metric=METRIC_RMSE, per_seed=values)
    assert score.spread == pytest.approx(float(np.std(np.asarray(values), ddof=1)))


# ── the report refuses ───────────────────────────────────────────────────────


def test_synthetic_block_is_refused() -> None:
    """A synthetic feature may reach a test and may never reach a result."""
    blocks = {ARM_FALLBACK: _block(ARM_FALLBACK, IDS, synthetic=True)}
    with pytest.raises(SyntheticDataError, match="synthetic"):
        render_report(_complete_report(), blocks=blocks, corpus_size=3, split=_split(IDS))


def test_every_required_section_is_present() -> None:
    text = render_report(
        _complete_report(),
        blocks={ARM_FALLBACK: _block(ARM_FALLBACK, IDS)},
        corpus_size=3,
        split=_split(IDS),
    )
    for section in REQUIRED_SECTIONS:
        assert section in text


def test_the_lung_gap_is_stated_not_implied() -> None:
    """R6: the intestinal->lung gap is explicit, and no claim may erase it."""
    text = render_report(
        _complete_report(),
        blocks={ARM_FALLBACK: _block(ARM_FALLBACK, IDS)},
        corpus_size=3,
        split=_split(IDS),
    ).lower()
    assert "caco-2" in text
    assert "lung" in text
    assert "intestinal" in text
    for claim in FORBIDDEN_CLAIMS:
        assert claim not in text


def test_a_claim_beyond_the_source_domain_is_refused() -> None:
    """The limitations section is worth nothing if the title contradicts it."""
    with pytest.raises(ReportError, match="beyond the intestinal source domain"):
        render_report(
            _complete_report(),
            blocks={ARM_FALLBACK: _block(ARM_FALLBACK, IDS)},
            corpus_size=3,
            split=_split(IDS),
            title="Boltz-2 predicts lung permeability",
        )


def test_an_incomplete_run_says_so_and_reports_no_delta() -> None:
    """An absent arm is not a small effect. It must not be reported as one."""
    text = render_report(
        _incomplete_report(),
        blocks={ARM_FALLBACK: _block(ARM_FALLBACK, IDS)},
        corpus_size=3,
        split=_split(IDS),
    )
    assert "incomplete" in text.lower()
    assert "terminated" in text
    assert "no delta" in text.lower()
    # the fallback arm's own score is still reported -- it did run
    assert "rmse" in text.lower()


def test_a_null_verdict_is_reported_as_a_finding() -> None:
    """R6: a null is an accepted, publishable outcome, not a failure."""
    base = _complete_report()
    null_delta = Delta(
        metric=METRIC_RMSE,
        lbm=base.arms[ARM_LBM][METRIC_RMSE],
        fallback=base.arms[ARM_FALLBACK][METRIC_RMSE],
        value=0.001,
        spread=0.05,
        null_bar=_bar(),
        verdict=VERDICT_NULL,
    )
    report = EvalReport(arms=base.arms, deltas=(null_delta,), unavailable={}, seeds=base.seeds)
    text = render_report(
        report,
        blocks={ARM_FALLBACK: _block(ARM_FALLBACK, IDS)},
        corpus_size=3,
        split=_split(IDS),
    ).lower()
    assert "null" in text
    # R6: framed as a finding. The report says so in as many words rather than
    # leaving a reader to infer that a null means the run went wrong.
    assert "not a failed experiment" in text
    assert "not tuned toward a positive delta" in text


# ── pipeline wiring ──────────────────────────────────────────────────────────


def test_config_key_is_stably_serialisable() -> None:
    """The checkpoint key must digest the config without a memory address."""
    from chipsim_transport.obs.checkpoint import digest
    from chipsim_transport.pipeline import PipelineConfig

    config = PipelineConfig.default()
    assert digest(config.key) == digest(PipelineConfig.default().key)


def test_a_config_change_changes_the_key() -> None:
    """A knob the key cannot see is a knob that serves a stale result."""
    import dataclasses

    from chipsim_transport.obs.checkpoint import digest
    from chipsim_transport.pipeline import PipelineConfig

    base = PipelineConfig.default()
    for field, value in (
        ("held_out_frac", 0.3),
        ("seeds", (0, 1, 2, 3, 4, 5)),
        ("metrics", (METRIC_RMSE,)),
        ("limit", 5),
    ):
        changed = dataclasses.replace(base, **{field: value})
        assert digest(changed.key) != digest(base.key), field


def test_evaluate_is_not_checkpointed() -> None:
    """A cached verdict is a stale scientific conclusion.

    Scoring is seconds of CPU, and the null bar is hash-verified on every
    load; caching the verdict would route around that check.
    """
    from chipsim_transport import pipeline

    assert not hasattr(pipeline.evaluate, "stage_name")
    for stage_fn in (pipeline.ingest, pipeline.build_split, pipeline.featurize):
        assert hasattr(stage_fn, "stage_name")


def test_unavailable_arm_reports_rather_than_fabricates() -> None:
    from chipsim_transport.pipeline import _UnavailableArm

    arm = _UnavailableArm("panel could not be resolved: no network")
    block = arm.featurize([])
    assert not block.synthetic
    assert not block.available
    assert block.compound_ids == ()
    assert "no network" in (block.reason or "")


def test_non_finite_metric_is_refused_not_reported(monkeypatch) -> None:
    """A NaN metric is a non-result, not a result that happens to be NaN."""
    import chipsim_transport.eval.harness as harness_mod
    from chipsim_transport.eval.harness import EvalHarness

    harness = EvalHarness(_bar())
    block = _block(ARM_FALLBACK, IDS)
    records = _records(IDS)
    # AM-6: the harness derives the split per seed. Pin that derivation to a
    # known one-per-fold split so the test stays about the NaN guard, not about
    # how three compounds happen to split. Stand in for the one place a NaN is
    # actually born: a held-out fold too small for the metric.
    monkeypatch.setattr(harness_mod, "scaffold_split", lambda *a, **k: _split(IDS))
    harness._one_seed = lambda *a, **k: float("nan")  # type: ignore[method-assign]
    with pytest.raises(ArmUnavailableError, match="non-finite"):
        harness.score_arm(
            block,
            records,
            seeds=(0, 1, 2, 3, 4),
            metric=METRIC_RMSE,
        )
