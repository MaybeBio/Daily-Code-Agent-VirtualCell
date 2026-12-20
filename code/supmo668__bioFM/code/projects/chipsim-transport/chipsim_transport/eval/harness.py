"""R5 / ml-lens M6-M8 — the evaluation harness.

The harness is the only thing in the pipeline that touches the held-out fold, and
it is the last gate before a number becomes a claim. So its refusals are the
point of the module, and all four of them are structural rather than advisory:

* **`SeedError`** — `score_arm` takes a *sequence* of seeds and raises below
  `MIN_SEEDS` (5). There is no single-seed code path to fall into, so M8's
  "never one seed" cannot be violated by forgetting.
* **`SyntheticDataError`** — a block marked `synthetic` cannot be scored. Test
  fixtures need synthetic features; results must never contain them (A&D §A3).
* **`LeakageError`** — scaffold disjointness is re-asserted here, at score time,
  not only at split time. A split can be correct when made and corrupted later
  by a re-ingest or a stale cache, and the place that matters is the place the
  number is produced.
* **`ArmUnavailableError`** — `score_arm` refuses a block whose status is
  UNAVAILABLE, or a metric that came back non-finite for a seed (AM-4, gap 3).
  An unavailable arm never becomes an `ArmScore`, so `delta()` never has to
  detect one — a non-result is caught where it arises, not where it is compared.

**What `score()` does when an arm is unavailable, and why.** It scores the arms
that ran, emits no delta for the missing pair, and records the reason. It does
*not* raise. This is the normal state of this branch (A&D M-4, K-1): the molab
sandbox is terminated, so the LBM arm has no runner. Raising would make a
credential outage fail the whole pipeline; fabricating the arm would be the
integrity failure §A3 exists to prevent. Completing and saying exactly what is
missing is the only honest third option -- and per R6 it is the publishable one.
"""

from __future__ import annotations

import math
import statistics
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from chipsim_transport.corpus.ingest import TASK_EFFLUX, TASK_PERMEABILITY
from chipsim_transport.corpus.split import scaffold_split
from chipsim_transport.eval.nullbar import HIGHER_IS_BETTER, LOWER_IS_BETTER
from chipsim_transport.features.base import ARM_FALLBACK, ARM_LBM
from chipsim_transport.surrogate.model import Head, TransportSurrogate

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from chipsim_transport.corpus.ingest import CompoundRecord
    from chipsim_transport.corpus.split import Split
    from chipsim_transport.eval.nullbar import NullBar
    from chipsim_transport.features.base import FeatureBlock


class SeedError(ValueError):
    """Fewer seeds than the harness will report a delta over."""


class SyntheticDataError(RuntimeError):
    """Synthetic feature data reached a path that produces a result."""


class ArmUnavailableError(RuntimeError):
    """`score_arm` was asked for a non-result: an UNAVAILABLE block, or a metric
    that came back non-finite for a seed (AM-4 gap 3).

    Raised at `score_arm`, where the non-result arises -- never from `delta()`,
    which carries no status and sees only `ArmScore`s that already ran. An
    unavailable arm therefore never becomes an `ArmScore` to compare.
    """


METRIC_RMSE = "rmse"
METRIC_SPEARMAN = "spearman"
METRIC_ROC_AUC = "roc_auc"

#: Which direction counts as better. Must agree with the registered null bar.
METRIC_DIRECTION: Mapping[str, str] = {
    METRIC_RMSE: LOWER_IS_BETTER,
    METRIC_SPEARMAN: HIGHER_IS_BETTER,
    METRIC_ROC_AUC: HIGHER_IS_BETTER,
}


@dataclass(frozen=True)
class ArmScore:
    """One arm's held-out score on one metric, across seeds."""

    arm: str
    metric: str
    per_seed: tuple[float, ...]

    @property
    def mean(self) -> float:
        return float(statistics.fmean(self.per_seed))

    @property
    def spread(self) -> float:
        """Sample standard deviation across seeds, ddof=1.

        Stated explicitly because an unstated ddof is a number nobody can
        reproduce. ddof=1 because the seeds are a sample of the run-to-run
        variation, not the population of it.
        """
        if len(self.per_seed) < 2:
            return 0.0
        # numpy rather than statistics.stdev: the latter raises an opaque
        # "'float' object has no attribute 'numerator'" on a NaN input, which
        # sends you looking in entirely the wrong place.
        return float(np.std(np.asarray(self.per_seed, dtype=float), ddof=1))


@dataclass(frozen=True)
class Delta:
    """The LBM-vs-fallback comparison on one metric, with its verdict."""

    metric: str
    lbm: ArmScore
    fallback: ArmScore
    value: float
    spread: float
    null_bar: NullBar
    verdict: str

    @property
    def is_null(self) -> bool:
        return self.verdict == "null"


@dataclass(frozen=True)
class EvalReport:
    """What a run produces, including what it could not produce."""

    arms: Mapping[str, Mapping[str, ArmScore]]
    deltas: tuple[Delta, ...]
    unavailable: Mapping[str, str]
    seeds: tuple[int, ...]

    @property
    def complete(self) -> bool:
        """True when both arms ran. False is a legitimate, reportable state."""
        return not self.unavailable


class EvalHarness:
    MIN_SEEDS: int = 5

    def __init__(self, null_bar: NullBar) -> None:
        self.null_bar = null_bar

    # ---------------------------------------------------------------- guards

    def _check_seeds(self, seeds: Sequence[int]) -> None:
        if len(seeds) < self.MIN_SEEDS:
            raise SeedError(
                f"{len(seeds)} seed(s) given, {self.MIN_SEEDS} required. A delta from "
                "fewer seeds cannot be separated from run-to-run noise, and ml-lens "
                "M8 requires every reported delta to carry its spread"
            )
        if len(set(seeds)) != len(seeds):
            raise SeedError(f"duplicate seeds {sorted(seeds)}: repeats understate the spread")

    @staticmethod
    def _check_synthetic(block: FeatureBlock) -> None:
        if block.synthetic:
            raise SyntheticDataError(
                f"arm {block.arm!r} carries synthetic features. Synthetic data may "
                "reach a test and may never reach a result: scoring it would put an "
                "agent-invented biological number into a reported delta"
            )

    # ----------------------------------------------------------------- score

    def score_arm(
        self,
        block: FeatureBlock,
        records: Sequence[CompoundRecord],
        *,
        seeds: Sequence[int],
        metric: str,
    ) -> ArmScore:
        """Held-out score for one arm, one metric, over `seeds`.

        AM-6: the split is seed-driven, not passed in. For each eval seed the
        harness derives `scaffold_split(records, seed=<eval seed>)`, so the
        scaffold split is *resampled* for every seed and the across-seed spread
        measures split variance together with surrogate variance -- the sampling
        distribution the §6.3 null bar is calibrated against. A single fixed
        split shared across seeds collapses that SD to model tie-break noise.
        """
        self._check_seeds(seeds)
        self._check_synthetic(block)
        if not block.available:
            raise ArmUnavailableError(f"arm {block.arm!r} did not run: {block.reason}")
        if metric not in METRIC_DIRECTION:
            raise ValueError(f"unknown metric {metric!r}")

        values: list[float] = []
        for seed in seeds:
            # The split is resampled per seed (AM-6). M7 disjointness is
            # re-asserted at score time for every seed's split -- the place the
            # number is made, not only the place the split was built.
            split = scaffold_split(records, seed=seed)
            split.assert_scaffold_disjoint(records)
            value = self._one_seed(block, records, split, seed=seed, metric=metric)
            if not math.isfinite(value):
                # A NaN metric is a non-result, not a result that happens to be
                # NaN. Reporting it would put "nan" into a results table and let
                # a mean, a spread and a verdict be computed from it. Most often
                # it means the held-out fold is too small or too degenerate for
                # this metric -- Spearman needs several points and some variance
                # -- which is a fact about the run, not a measurement.
                raise ArmUnavailableError(
                    f"metric {metric!r} came back non-finite for arm {block.arm!r} at "
                    f"seed {seed}. Most often the held-out fold is too small or too "
                    f"degenerate for this metric (held-out n={len(split.held_out)}); "
                    "refusing to report a NaN as a score"
                )
            values.append(value)
        return ArmScore(arm=block.arm, metric=metric, per_seed=tuple(values))

    def _one_seed(
        self,
        block: FeatureBlock,
        records: Sequence[CompoundRecord],
        split: Split,
        *,
        seed: int,
        metric: str,
    ) -> float:
        trained = TransportSurrogate(seed=seed).fit(block, records, split)

        task = TASK_EFFLUX if metric == METRIC_ROC_AUC else TASK_PERMEABILITY
        head = Head.EFFLUX if task == TASK_EFFLUX else Head.PERMEABILITY
        if not trained.has(head):
            raise ArmUnavailableError(
                f"no {head.value} head was trained, so metric {metric!r} cannot be scored"
            )

        wanted = set(split.held_out) & set(block.compound_ids)
        rows = [r for r in records if r.task == task and r.compound_id in wanted]
        if not rows:
            raise ArmUnavailableError(
                f"no held-out rows for task {task!r}; the metric would be undefined"
            )

        preds = trained.predict(block, [r.compound_id for r in rows])
        y_true = np.asarray([r.target for r in rows], dtype=float)

        if metric == METRIC_RMSE:
            y_pred = np.asarray([p.log_papp for p in preds], dtype=float)
            return float(np.sqrt(((y_pred - y_true) ** 2).mean()))
        if metric == METRIC_SPEARMAN:
            from scipy.stats import spearmanr

            y_pred = np.asarray([p.log_papp for p in preds], dtype=float)
            return float(spearmanr(y_pred, y_true).statistic)
        from sklearn.metrics import roc_auc_score

        y_pred = np.asarray([p.efflux_propensity for p in preds], dtype=float)
        return float(roc_auc_score(y_true, y_pred))

    def delta(self, lbm: ArmScore, fallback: ArmScore) -> Delta:
        """Compare two arm scores against the pre-registered bar."""
        if lbm.metric != fallback.metric:
            raise ValueError(f"cannot compare {lbm.metric!r} with {fallback.metric!r}")

        # delta() raises ONLY ValueError (A&D §2, AM-4 gap 3): an ArmScore
        # carries no status, so delta() cannot know an arm was unavailable, and
        # a score that exists was produced by score_arm, which already refused
        # an unavailable block and enforced MIN_SEEDS. Re-checking here would
        # claim a detection delta() cannot make.
        value = lbm.mean - fallback.mean
        # Pooled spread: both arms' seed variation contributes to the
        # uncertainty of their difference. This pools the two arms' per-seed
        # spreads as INDEPENDENT, although the design is paired (the same seed
        # drives both arms' split). Independence over-states the variance of the
        # difference -- it ignores the positive across-arm correlation a paired
        # design induces -- so the null band comes out WIDER than a paired
        # estimate would. That is a deliberate conservative choice: it can only
        # make a positive verdict harder to reach, never easier, so it carries no
        # false-positive risk, and it is moot while the LBM arm is unavailable.
        # The sealed suite encodes this formula; narrowing it to a paired
        # estimate is a sealed/spec question, not an implementation change.
        spread = float(np.sqrt(lbm.spread**2 + fallback.spread**2))
        verdict = self.null_bar.verdict(value, spread, lbm.metric)

        return Delta(
            metric=lbm.metric,
            lbm=lbm,
            fallback=fallback,
            value=value,
            spread=spread,
            null_bar=self.null_bar,
            verdict=verdict,
        )

    def score(
        self,
        blocks: Mapping[str, FeatureBlock],
        records: Sequence[CompoundRecord],
        *,
        seeds: Sequence[int],
        metrics: Sequence[str] = (METRIC_RMSE, METRIC_SPEARMAN),
    ) -> EvalReport:
        """Score every available arm and produce deltas where both arms ran.

        AM-6: no `split` is passed in; `score_arm` derives the scaffold split
        per seed from `records`, so every arm is scored on the same per-seed
        resampled splits (the derivation is deterministic in the seed).
        """
        self._check_seeds(seeds)
        for block in blocks.values():
            self._check_synthetic(block)

        unavailable = {
            name: (block.reason or "no reason given")
            for name, block in blocks.items()
            if not block.available
        }

        scores: dict[str, dict[str, ArmScore]] = {}
        for name, block in blocks.items():
            if not block.available:
                continue
            scores[name] = {
                metric: self.score_arm(block, records, seeds=seeds, metric=metric)
                for metric in metrics
            }

        deltas: list[Delta] = []
        if ARM_LBM in scores and ARM_FALLBACK in scores:
            for metric in metrics:
                deltas.append(self.delta(scores[ARM_LBM][metric], scores[ARM_FALLBACK][metric]))

        return EvalReport(
            arms=scores,
            deltas=tuple(deltas),
            unavailable=unavailable,
            seeds=tuple(seeds),
        )
