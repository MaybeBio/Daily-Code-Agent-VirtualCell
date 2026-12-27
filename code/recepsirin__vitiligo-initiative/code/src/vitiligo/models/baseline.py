"""Simple baselines the scenario model has to beat.

A Bayesian model-based meta-analysis is only worth its complexity if it
predicts better than the obvious thing. The obvious thing here is: take the
held-out trial's own control arm, add the effect the same route of drug has
had in other trials, and stop. These baselines make that comparison possible.

Three of them, in rising order of what they assume:

``pooled_rate``
    Ignore the trial's control arm. Pool the response rates other trials
    reported for the same route and threshold. This is what you would guess
    knowing only the drug class.
``placebo_anchored``
    Anchor on the held-out trial's own control arm at that week and
    threshold, and add the pooled log-odds difference between active and
    control arms in other trials. No time course: an effect seen at week 12
    counts the same as one seen at week 52.
``placebo_anchored_time``
    The same, with the pooled difference regressed on log(week), so the
    effect is allowed to grow with time.

Everything is on the **log-odds** scale, which keeps rates inside (0, 1) and
needs nothing beyond NumPy (the scenario model works on the probit scale and
needs SciPy and PyMC). Observed proportions use the Jeffreys correction
``(r + 0.5) / (n + 1)``, because control arms at week 24 are often zero and
``logit(0)`` is undefined.

Each prediction is an interval for the *observed* rate in an arm of the given
size, formed exactly as the scenario model forms its own: quantiles of
binomial draws around the predicted probability. A baseline **abstains**
(returns ``None``) rather than guessing when it has too little to pool from,
so a comparison must be read together with how many points each method could
predict at all.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from vitiligo.models.jak_mbma import (
    _EXCLUDING_FLAGS,
    DESIGN_ANNOTATIONS,
    anchor_populations,
    arm_peaks,
    population_is_comparable,
    retention_is_adequate,
)
from vitiligo.reports.jak_arms import ArmEndpointRow

DRAWS = 20_000

# Pooling needs a spread, so one observation is never enough; the time
# variant also has to estimate a slope.
MIN_POOL = 2
MIN_POOL_TIME = 3


def jeffreys_rate(responders: int, n: int) -> float:
    """``(r + 0.5) / (n + 1)``: a proportion that is never exactly 0 or 1."""
    if n <= 0:
        raise ValueError("n must be positive")
    return (responders + 0.5) / (n + 1)


def logit(p: float) -> float:
    return math.log(p / (1.0 - p))


def expit(x: np.ndarray) -> np.ndarray:
    """Logistic function, computed so that large |x| cannot overflow."""
    values = np.asarray(x, dtype=float)
    out = np.empty_like(values)
    positive = values >= 0
    out[positive] = 1.0 / (1.0 + np.exp(-values[positive]))
    below = np.exp(values[~positive])
    out[~positive] = below / (1.0 + below)
    return out


@dataclass(frozen=True)
class Observed:
    """One arm's reported result at a week and threshold."""

    responders: int
    n: int

    @property
    def rate(self) -> float:
        return jeffreys_rate(self.responders, self.n)


@dataclass(frozen=True)
class EffectSample:
    """One trial's log-odds difference between an active arm and its own control."""

    trial: str
    week: int
    delta: float


@dataclass(frozen=True)
class Prediction:
    """Predicted observed rate, in the same shape as the scenario model's interval."""

    method: str
    mean: float
    median: float
    lo80: float
    hi80: float
    lo95: float
    hi95: float
    pooled_from: int
    pool_level: str = "route"  # route | any_route (the fallback that was needed)

    def covers80(self, observed: float) -> bool:
        return self.lo80 <= observed <= self.hi80

    def covers95(self, observed: float) -> bool:
        return self.lo95 <= observed <= self.hi95


def _interval(
    method: str, draws: np.ndarray, pooled_from: int, pool_level: str = "route"
) -> Prediction:
    median, lo80, hi80, lo95, hi95 = np.quantile(draws, [0.5, 0.1, 0.9, 0.025, 0.975])
    return Prediction(
        method=method,
        mean=float(np.mean(draws)),
        median=float(median),
        lo80=float(lo80),
        hi80=float(hi80),
        lo95=float(lo95),
        hi95=float(hi95),
        pooled_from=pooled_from,
        pool_level=pool_level,
    )


@dataclass(frozen=True)
class ModelFilters:
    """What the model's row rules need to know about the table as a whole.

    Built once per table: both rules are properties of a row *relative to its
    trial and arm*, so neither can be decided from the row alone. Passing this
    is required rather than optional, because a filter that quietly does
    nothing when an argument is omitted is how the original bug survived — the
    model had a rule against mixing analysis populations and no registry row
    ever carried the flag it tested.
    """

    anchors: dict[str, str]
    peaks: dict[tuple[str, str, str, str | None], int]

    @classmethod
    def of(cls, rows: Sequence[ArmEndpointRow], instrument: str) -> ModelFilters:
        return cls(anchor_populations(rows, instrument), arm_peaks(rows))


def usable(row: ArmEndpointRow, instrument: str, filters: ModelFilters) -> bool:
    """Rows the scenario model fits, by the same rules, so the comparison is fair.

    Mirrors ``build_dataset`` and ``_held_out_points``: no switched-treatment or
    extension arms, nothing measured on a population other than the one its
    trial anchors its time course to, no arm that has stopped reporting the
    group it enrolled, nothing past a trial's annotated maximum week, and
    counts present.
    """
    if row.instrument != instrument or row.week is None or row.threshold is None:
        return False
    if _EXCLUDING_FLAGS.intersection(row.flags):
        return False
    if not population_is_comparable(row, filters.anchors):
        return False
    if not retention_is_adequate(row, filters.peaks):
        return False
    if row.responders is None or not row.n_analyzed:
        return False
    annotation = DESIGN_ANNOTATIONS.get(row.source_id)
    return not (
        annotation and row.week > annotation["max_week"] and "from_publication" not in row.flags
    )


def control_rates(
    rows: Sequence[ArmEndpointRow], instrument: str
) -> dict[tuple[str, int, int], Observed]:
    """Each trial's control arm by (trial, threshold, week).

    A trial with several control rows for one cell (different assessors) keeps
    the largest, which is the fullest analysis population.
    """
    filters = ModelFilters.of(rows, instrument)
    out: dict[tuple[str, int, int], Observed] = {}
    for row in rows:
        if row.arm_role != "placebo" or not usable(row, instrument, filters):
            continue
        assert row.threshold is not None and row.week is not None and row.responders is not None
        assert row.n_analyzed is not None
        key = (row.source_id, row.threshold, row.week)
        current = out.get(key)
        if current is None or row.n_analyzed > current.n:
            out[key] = Observed(row.responders, row.n_analyzed)
    return out


def _route_of(row: ArmEndpointRow, agent_routes: dict[str, str]) -> str | None:
    return agent_routes.get(row.arm_agent or "", row.route)


def effect_samples(
    rows: Sequence[ArmEndpointRow],
    controls: dict[tuple[str, int, int], Observed],
    *,
    instrument: str,
    route: str | None,
    threshold: int,
    exclude_trial: str,
    agent_routes: dict[str, str],
) -> list[EffectSample]:
    """Active-vs-own-control log-odds differences from every *other* trial.

    One sample per active arm that has a control arm in its own trial at the
    same week and threshold.
    """
    filters = ModelFilters.of(rows, instrument)
    samples: list[EffectSample] = []
    for row in rows:
        if row.arm_role != "active" or row.source_id == exclude_trial:
            continue
        if not usable(row, instrument, filters) or row.threshold != threshold:
            continue
        if route is not None and _route_of(row, agent_routes) != route:
            continue
        assert row.week is not None and row.responders is not None and row.n_analyzed is not None
        control = controls.get((row.source_id, threshold, row.week))
        if control is None:
            continue
        active = jeffreys_rate(row.responders, row.n_analyzed)
        samples.append(
            EffectSample(
                trial=row.source_id,
                week=row.week,
                delta=logit(active) - logit(control.rate),
            )
        )
    return samples


def active_rates(
    rows: Sequence[ArmEndpointRow],
    *,
    instrument: str,
    route: str | None,
    threshold: int,
    week: int,
    exclude_trial: str,
    agent_routes: dict[str, str],
) -> list[float]:
    """Log-odds of the rates other trials reported for this route, threshold and week."""
    filters = ModelFilters.of(rows, instrument)
    out = []
    for row in rows:
        if row.arm_role != "active" or row.source_id == exclude_trial:
            continue
        if not usable(row, instrument, filters) or row.threshold != threshold or row.week != week:
            continue
        if route is not None and _route_of(row, agent_routes) != route:
            continue
        assert row.responders is not None and row.n_analyzed is not None
        out.append(logit(jeffreys_rate(row.responders, row.n_analyzed)))
    return out


def _t_draws(mean: float, scale: float, df: int, rng: np.random.Generator) -> np.ndarray:
    """Predictive draws for a new observation: mean + scale * t_df."""
    return mean + scale * rng.standard_t(df, size=DRAWS)


def _observed_rate_draws(p: np.ndarray, n: int, rng: np.random.Generator) -> np.ndarray:
    """Binomial sampling noise around predicted probabilities, as the model does."""
    return np.asarray(rng.binomial(n, np.clip(p, 0.0, 1.0)), dtype=float) / n


def predict_pooled_rate(
    rates_logit: Sequence[float], n: int, rng: np.random.Generator, pool_level: str = "route"
) -> Prediction | None:
    """Pool other trials' rates for this route, threshold and week. No trial anchor."""
    m = len(rates_logit)
    if m < MIN_POOL:
        return None
    values = np.asarray(rates_logit, dtype=float)
    spread = float(np.std(values, ddof=1)) * math.sqrt(1 + 1 / m)
    draws = _observed_rate_draws(
        expit(_t_draws(float(np.mean(values)), spread, m - 1, rng)), n, rng
    )
    return _interval("pooled_rate", draws, m, pool_level)


def predict_placebo_anchored(
    control: Observed,
    effects: Sequence[EffectSample],
    n: int,
    rng: np.random.Generator,
    pool_level: str = "route",
) -> Prediction | None:
    """The trial's own control arm plus the pooled effect of this route."""
    m = len(effects)
    if m < MIN_POOL:
        return None
    deltas = np.asarray([e.delta for e in effects], dtype=float)
    spread = float(np.std(deltas, ddof=1)) * math.sqrt(1 + 1 / m)
    effect = _t_draws(float(np.mean(deltas)), spread, m - 1, rng)
    draws = _observed_rate_draws(expit(logit(control.rate) + effect), n, rng)
    return _interval("placebo_anchored", draws, m, pool_level)


def fits_a_time_trend(effects: Sequence[EffectSample]) -> bool:
    """Whether a slope in log(week) can be estimated: enough arms, over enough weeks."""
    return len(effects) >= MIN_POOL_TIME and len({e.week for e in effects}) >= 2


def predict_placebo_anchored_time(
    control: Observed,
    effects: Sequence[EffectSample],
    week: int,
    n: int,
    rng: np.random.Generator,
    pool_level: str = "route",
) -> Prediction | None:
    """As ``placebo_anchored``, with the pooled effect regressed on log(week)."""
    if not fits_a_time_trend(effects):
        return None
    m = len(effects)
    x = np.log(np.asarray([e.week for e in effects], dtype=float))
    y = np.asarray([e.delta for e in effects], dtype=float)
    x_bar = float(np.mean(x))
    sxx = float(np.sum((x - x_bar) ** 2))
    slope = float(np.sum((x - x_bar) * (y - np.mean(y))) / sxx)
    intercept = float(np.mean(y) - slope * x_bar)
    residual_var = float(np.sum((y - (intercept + slope * x)) ** 2) / (m - 2))
    x0 = math.log(week)
    scale = math.sqrt(max(residual_var, 0.0) * (1 + 1 / m + (x0 - x_bar) ** 2 / sxx))
    effect = _t_draws(intercept + slope * x0, scale, m - 2, rng)
    draws = _observed_rate_draws(expit(logit(control.rate) + effect), n, rng)
    return _interval("placebo_anchored_time", draws, m, pool_level)


def metrics(scored: Sequence[tuple[Prediction, float]]) -> dict[str, Any]:
    """Coverage and mean absolute error, as the scenario model's back-tests report them."""
    if not scored:
        return {"points": 0}
    return {
        "points": len(scored),
        "coverage80": round(sum(p.covers80(o) for p, o in scored) / len(scored), 3),
        "coverage95": round(sum(p.covers95(o) for p, o in scored) / len(scored), 3),
        "mean_abs_error_pp": round(100 * float(np.mean([abs(p.median - o) for p, o in scored])), 2),
    }


def paired_error_difference(
    errors: Sequence[tuple[str, float, float]],
    rng: np.random.Generator,
    *,
    resamples: int = 4000,
) -> dict[str, Any]:
    """Mean of (baseline error - model error) in points, with a bootstrap interval.

    ``errors`` holds ``(trial, baseline_abs_error, model_abs_error)`` per point.
    Points from one trial share its patients and design, so the bootstrap
    resamples **trials**, not points: treating points as independent would make
    the interval far too narrow. A positive mean means the model is closer.
    """
    if not errors:
        return {"points": 0}
    by_trial: dict[str, list[float]] = {}
    for trial, baseline_err, model_err in errors:
        by_trial.setdefault(trial, []).append(100 * (baseline_err - model_err))
    trials = list(by_trial)
    observed = float(np.mean([d for diffs in by_trial.values() for d in diffs]))
    draws = []
    for _ in range(resamples):
        picked = rng.choice(len(trials), size=len(trials), replace=True)
        pooled = [d for i in picked for d in by_trial[trials[i]]]
        draws.append(float(np.mean(pooled)))
    lo, hi = np.quantile(draws, [0.025, 0.975])
    return {
        "points": len(errors),
        "trials": len(trials),
        "mean_difference_pp": round(observed, 2),
        "ci95_pp": [round(float(lo), 2), round(float(hi), 2)],
        "favours": "model" if observed > 0 else "baseline",
        "separates_from_zero": bool(lo > 0 or hi < 0),
    }


def _trial_routes(rows: Sequence[ArmEndpointRow], agent_routes: dict[str, str]) -> dict[str, str]:
    """Infer each trial's route from its active arms when unambiguous."""
    per_trial: dict[str, set[str]] = {}
    for row in rows:
        if row.arm_role != "active":
            continue
        rt = _route_of(row, agent_routes)
        if rt is not None:
            per_trial.setdefault(row.source_id, set()).add(rt)
    return {t: next(iter(rts)) for t, rts in per_trial.items() if len(rts) == 1}


def control_rate_samples(
    rows: Sequence[ArmEndpointRow],
    *,
    instrument: str,
    route: str | None,
    threshold: int,
    exclude_trial: str,
    agent_routes: dict[str, str],
    min_week: int = 0,
) -> list[float]:
    """Log-odds of usable control arms (one largest-population row per trial and week)."""
    controls = control_rates(rows, instrument)
    t_routes = _trial_routes(rows, agent_routes)
    out: list[float] = []
    for (trial, thr, week), obs in sorted(controls.items()):
        if trial == exclude_trial or thr != threshold or week < min_week:
            continue
        if route is not None and t_routes.get(trial) != route:
            continue
        out.append(logit(obs.rate))
    return out


def active_rate_samples_any_week(
    rows: Sequence[ArmEndpointRow],
    *,
    instrument: str,
    route: str | None,
    threshold: int,
    exclude_trial: str,
    agent_routes: dict[str, str],
    min_week: int = 0,
) -> list[float]:
    """Log-odds of usable active arms (with ``week >= min_week``) for fallback pooling."""
    filters = ModelFilters.of(rows, instrument)
    out: list[float] = []
    for row in rows:
        if row.arm_role != "active" or row.source_id == exclude_trial:
            continue
        if not usable(row, instrument, filters) or row.threshold != threshold:
            continue
        assert row.week is not None and row.responders is not None and row.n_analyzed is not None
        if row.week < min_week:
            continue
        if route is not None and _route_of(row, agent_routes) != route:
            continue
        out.append(logit(jeffreys_rate(row.responders, row.n_analyzed)))
    return out


def interval_summary(draws: np.ndarray) -> dict[str, float]:
    """Mean, median, 80% and 95% intervals matching ``jak_mbma.Interval``."""
    arr = np.asarray(draws, dtype=float)
    median, lo80, hi80, lo95, hi95 = np.quantile(arr, [0.5, 0.1, 0.9, 0.025, 0.975])
    return {
        "mean": float(np.mean(arr)),
        "median": float(median),
        "lo80": float(lo80),
        "hi80": float(hi80),
        "lo95": float(lo95),
        "hi95": float(hi95),
    }


def _student_t_pool(values: Sequence[float], rng: np.random.Generator, n_draws: int) -> np.ndarray:
    """Student-t predictive draws for a new observation from a finite pool."""
    arr = np.asarray(values, dtype=float)
    m = int(arr.size)
    if m < MIN_POOL:
        raise ValueError(f"need at least {MIN_POOL} observations to pool, got {m}")
    spread = float(np.std(arr, ddof=1)) * math.sqrt(1.0 + 1.0 / m)
    return float(np.mean(arr)) + spread * rng.standard_t(m - 1, size=n_draws)


def prospective_pooled_draws(
    rows: Sequence[ArmEndpointRow],
    *,
    instrument: str,
    route: str | None,
    threshold: int,
    week: int,
    exclude_trial: str,
    agent_routes: dict[str, str],
    rng: np.random.Generator,
    n_draws: int = 6000,
    min_week: int | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Prospective probability draws for ``baseline-pooled`` (independent active & control pools)."""
    floor_week = (24 if week >= 24 else 0) if min_week is None else min_week
    ctrl_pool = control_rate_samples(
        rows,
        instrument=instrument,
        route=route,
        threshold=threshold,
        exclude_trial=exclude_trial,
        agent_routes=agent_routes,
        min_week=floor_week,
    )
    ctrl_level = "route"
    if len(ctrl_pool) < MIN_POOL:
        ctrl_pool = control_rate_samples(
            rows,
            instrument=instrument,
            route=None,
            threshold=threshold,
            exclude_trial=exclude_trial,
            agent_routes=agent_routes,
            min_week=floor_week,
        )
        ctrl_level = "any_route"

    act_pool = active_rates(
        rows,
        instrument=instrument,
        route=route,
        threshold=threshold,
        week=week,
        exclude_trial=exclude_trial,
        agent_routes=agent_routes,
    )
    act_level = "route_week"
    if len(act_pool) < MIN_POOL:
        act_pool = active_rate_samples_any_week(
            rows,
            instrument=instrument,
            route=route,
            threshold=threshold,
            exclude_trial=exclude_trial,
            agent_routes=agent_routes,
            min_week=floor_week,
        )
        act_level = "route_mature"
    if len(act_pool) < MIN_POOL:
        act_pool = active_rate_samples_any_week(
            rows,
            instrument=instrument,
            route=None,
            threshold=threshold,
            exclude_trial=exclude_trial,
            agent_routes=agent_routes,
            min_week=floor_week,
        )
        act_level = "any_route_mature"

    p_control = np.clip(expit(_student_t_pool(ctrl_pool, rng, n_draws)), 1e-6, 1.0 - 1e-6)
    p_active = np.clip(expit(_student_t_pool(act_pool, rng, n_draws)), 1e-6, 1.0 - 1e-6)
    meta = {
        "method": "baseline-pooled",
        "min_week": floor_week,
        "control_pool_n": len(ctrl_pool),
        "control_pool_level": ctrl_level,
        "active_pool_n": len(act_pool),
        "active_pool_level": act_level,
    }
    return p_active, p_control, meta


def prospective_effect_draws(
    rows: Sequence[ArmEndpointRow],
    *,
    instrument: str,
    route: str | None,
    threshold: int,
    week: int = 24,
    exclude_trial: str,
    agent_routes: dict[str, str],
    rng: np.random.Generator,
    n_draws: int = 6000,
    min_week: int | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Prospective probability draws for ``baseline-effect`` (pooled control + pooled lift)."""
    floor_week = (24 if week >= 24 else 0) if min_week is None else min_week
    controls = control_rates(rows, instrument)
    ctrl_pool = control_rate_samples(
        rows,
        instrument=instrument,
        route=route,
        threshold=threshold,
        exclude_trial=exclude_trial,
        agent_routes=agent_routes,
        min_week=floor_week,
    )
    ctrl_level = "route"
    if len(ctrl_pool) < MIN_POOL:
        ctrl_pool = control_rate_samples(
            rows,
            instrument=instrument,
            route=None,
            threshold=threshold,
            exclude_trial=exclude_trial,
            agent_routes=agent_routes,
            min_week=floor_week,
        )
        ctrl_level = "any_route"

    effects = [
        e
        for e in effect_samples(
            rows,
            controls,
            instrument=instrument,
            route=route,
            threshold=threshold,
            exclude_trial=exclude_trial,
            agent_routes=agent_routes,
        )
        if e.week >= floor_week
    ]
    eff_level = "route"
    if len(effects) < MIN_POOL:
        effects = [
            e
            for e in effect_samples(
                rows,
                controls,
                instrument=instrument,
                route=None,
                threshold=threshold,
                exclude_trial=exclude_trial,
                agent_routes=agent_routes,
            )
            if e.week >= floor_week
        ]
        eff_level = "any_route"

    z_control = _student_t_pool(ctrl_pool, rng, n_draws)
    delta = _student_t_pool([e.delta for e in effects], rng, n_draws)
    p_control = np.clip(expit(z_control), 1e-6, 1.0 - 1e-6)
    p_active = np.clip(expit(z_control + delta), 1e-6, 1.0 - 1e-6)
    meta = {
        "method": "baseline-effect",
        "min_week": floor_week,
        "control_pool_n": len(ctrl_pool),
        "control_pool_level": ctrl_level,
        "effect_pool_n": len(effects),
        "effect_pool_level": eff_level,
    }
    return p_active, p_control, meta
