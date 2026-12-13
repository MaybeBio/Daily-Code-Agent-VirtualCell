"""Evaluation metrics and uncertainty.

The unit of analysis is the *run* (one prompt / perturbation / donor group), never the gene.
Gene-level units are pseudoreplicated: thousands of correlated genes from one run look like
thousands of independent observations and will make almost anything significant.

Every public function here returns point estimates only. Uncertainty comes from
`bootstrap_ci` and `paired_bootstrap`, which resample runs.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np
from scipy import stats

__all__ = [
    "pearson_delta",
    "sign_accuracy",
    "precision_at_k",
    "normalised_signal_recovery",
    "rank_stability",
    "bootstrap_ci",
    "paired_bootstrap",
    "mcnemar",
    "holm",
    "Interval",
]


@dataclass(frozen=True)
class Interval:
    """A point estimate with a confidence interval."""

    estimate: float
    low: float
    high: float
    n: int

    @property
    def crosses_zero(self) -> bool:
        return self.low <= 0.0 <= self.high

    def __str__(self) -> str:
        return f"{self.estimate:+.4f} (95% CI {self.low:+.4f} to {self.high:+.4f}, n={self.n})"


# --------------------------------------------------------------------------------------
# Per-run metrics. Each takes one run's predicted and observed deltas and returns a scalar.
# --------------------------------------------------------------------------------------


def pearson_delta(predicted: np.ndarray, observed: np.ndarray) -> float:
    """Pearson correlation between predicted and observed expression deltas.

    This is the primary metric, chosen to match CellGemma's own reported benchmark so that
    numbers here are comparable to the published table.

    Returns NaN when either vector is constant, which happens for runs where the model
    predicted no change. Callers should count NaNs rather than silently dropping them:
    a method that declines to predict is not the same as a method that predicts badly.
    """
    predicted = np.asarray(predicted, dtype=float)
    observed = np.asarray(observed, dtype=float)
    if predicted.shape != observed.shape:
        raise ValueError(f"shape mismatch: {predicted.shape} vs {observed.shape}")
    if predicted.size < 2:
        return float("nan")
    if np.ptp(predicted) == 0 or np.ptp(observed) == 0:
        return float("nan")
    return float(np.corrcoef(predicted, observed)[0, 1])


def sign_accuracy(
    predicted: np.ndarray, observed: np.ndarray, *, min_magnitude: float = 0.0
) -> float:
    """Fraction of genes whose predicted direction of change matches the observed direction.

    This is the metric on which the model-versus-prior question is cleanest, and the one a
    clinician can interpret. `min_magnitude` drops observed changes smaller than a threshold,
    where the sign is mostly noise; with the default of 0.0 nothing is dropped.

    Genes with an observed delta of exactly zero are excluded from the denominator.
    """
    predicted = np.asarray(predicted, dtype=float)
    observed = np.asarray(observed, dtype=float)
    keep = np.abs(observed) > min_magnitude
    if not keep.any():
        return float("nan")
    return float(np.mean(np.sign(predicted[keep]) == np.sign(observed[keep])))


def precision_at_k(
    predicted: np.ndarray, observed: np.ndarray, k: int = 50, *, by_magnitude: bool = True
) -> float:
    """Overlap between the top-k predicted and top-k observed differentially expressed genes.

    With `by_magnitude`, ranks by absolute change (up and down together), which is what
    "top-50 DEG" usually means. Set it False to rank by signed value instead.
    """
    predicted = np.asarray(predicted, dtype=float)
    observed = np.asarray(observed, dtype=float)
    k = min(k, predicted.size)
    if k == 0:
        return float("nan")
    p = np.abs(predicted) if by_magnitude else predicted
    o = np.abs(observed) if by_magnitude else observed
    top_p = set(np.argsort(p)[-k:].tolist())
    top_o = set(np.argsort(o)[-k:].tolist())
    return len(top_p & top_o) / k


def normalised_signal_recovery(
    predicted: np.ndarray, observed: np.ndarray, baseline: np.ndarray
) -> float:
    """How much of the recoverable signal a prediction captures, relative to a baseline.

    1.0 means the prediction is perfect; 0.0 means it is no better than `baseline`;
    negative means it is worse than doing nothing.

    `baseline` is normally the mean-shift prior, which is exactly the comparison this
    project exists to make.
    """
    predicted = np.asarray(predicted, dtype=float)
    observed = np.asarray(observed, dtype=float)
    baseline = np.asarray(baseline, dtype=float)
    err_model = float(np.sum((observed - predicted) ** 2))
    err_base = float(np.sum((observed - baseline) ** 2))
    if err_base == 0:
        return float("nan")
    return 1.0 - err_model / err_base


def rank_stability(samples: Sequence[np.ndarray], k: int = 50) -> float:
    """Mean pairwise Jaccard overlap of the top-k across repeated samples of one prompt.

    Stage 1 generates at temperature 0.7, so one run is one draw from a distribution.
    A low value here means a reported difference between arms may be sampling noise.
    """
    tops = []
    for s in samples:
        s = np.asarray(s, dtype=float)
        kk = min(k, s.size)
        tops.append(set(np.argsort(np.abs(s))[-kk:].tolist()))
    if len(tops) < 2:
        return float("nan")
    scores = []
    for i in range(len(tops)):
        for j in range(i + 1, len(tops)):
            union = tops[i] | tops[j]
            scores.append(len(tops[i] & tops[j]) / len(union) if union else float("nan"))
    return float(np.nanmean(scores))


# --------------------------------------------------------------------------------------
# Uncertainty. These resample runs, which is the unit of analysis.
# --------------------------------------------------------------------------------------


def bootstrap_ci(
    values: Sequence[float],
    *,
    n_resamples: int = 10_000,
    alpha: float = 0.05,
    seed: int = 20261208,
    statistic: Callable[[np.ndarray], float] = np.nanmean,
) -> Interval:
    """Percentile bootstrap confidence interval over runs."""
    arr = np.asarray(values, dtype=float)
    arr = arr[~np.isnan(arr)]
    if arr.size == 0:
        return Interval(float("nan"), float("nan"), float("nan"), 0)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, arr.size, size=(n_resamples, arr.size))
    draws = statistic(arr[idx], axis=1) if statistic is np.nanmean else np.array(
        [statistic(arr[i]) for i in idx]
    )
    low, high = np.percentile(draws, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return Interval(float(statistic(arr)), float(low), float(high), int(arr.size))


def paired_bootstrap(
    a: Sequence[float],
    b: Sequence[float],
    *,
    n_resamples: int = 10_000,
    alpha: float = 0.05,
    seed: int = 20261208,
) -> tuple[Interval, float]:
    """Paired bootstrap of the contrast a - b over matched runs.

    Returns the interval for the difference and a two-sided p-value estimated by the
    proportion of resamples on the wrong side of zero. Runs must be aligned: element i of
    `a` and element i of `b` are the same prompt under two arms.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        raise ValueError(f"arms must be aligned run-for-run: {a.shape} vs {b.shape}")
    diff = a - b
    keep = ~np.isnan(diff)
    diff = diff[keep]
    if diff.size == 0:
        return Interval(float("nan"), float("nan"), float("nan"), 0), float("nan")
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, diff.size, size=(n_resamples, diff.size))
    draws = diff[idx].mean(axis=1)
    low, high = np.percentile(draws, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    tail = min((draws <= 0).mean(), (draws >= 0).mean())
    p = float(min(1.0, 2 * tail))
    return Interval(float(diff.mean()), float(low), float(high), int(diff.size)), p


def mcnemar(correct_a: Sequence[bool], correct_b: Sequence[bool]) -> tuple[int, int, float]:
    """Exact McNemar test for a paired difference in accuracy.

    Use for sign accuracy, where each item is right or wrong under both arms.
    Returns (b, c, p): b = right under A only, c = right under B only.
    """
    a = np.asarray(correct_a, dtype=bool)
    b_ = np.asarray(correct_b, dtype=bool)
    if a.shape != b_.shape:
        raise ValueError("arms must be aligned item-for-item")
    b = int(np.sum(a & ~b_))
    c = int(np.sum(~a & b_))
    n = b + c
    if n == 0:
        return b, c, 1.0
    p = float(stats.binomtest(b, n, 0.5).pvalue)
    return b, c, p


def holm(pvalues: Sequence[float]) -> list[float]:
    """Holm-Bonferroni correction. Returns adjusted p-values in the input order."""
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    m = p.size
    adjusted = np.empty(m, dtype=float)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * p[i])
        adjusted[i] = min(1.0, running)
    return adjusted.tolist()
