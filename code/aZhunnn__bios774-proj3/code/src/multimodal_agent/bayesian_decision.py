"""Small-sample Bayesian decision support for registry-valid strategies.

This module is deliberately an optional control layer. It does not inspect raw
data, execute training, or bypass ``validate_plan``. Callers pass only plans
that have already passed the existing deterministic validation step.

Rate metrics use Beta-Binomial posteriors; continuous metrics use a conjugate
Normal model with an objective-specific observation-noise setting. Thompson
sampling selects the next evaluation while an explicit posterior-utility rule
controls stopping.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.stats import beta as beta_distribution
from scipy.stats import norm

from .contracts import RepresentationPlan


@dataclass(frozen=True)
class MetricSpec:
    """Statistical model and utility normalization for one objective metric."""

    name: str
    likelihood: str = "normal"  # ``normal`` or ``binomial``
    lower: float = 0.0
    upper: float = 1.0
    maximize: bool = True
    weight: float = 1.0
    observation_noise: float = 0.10
    prior_mean: float = 0.5
    prior_std: float = 0.25
    prior_alpha: float = 1.0
    prior_beta: float = 1.0

    def __post_init__(self) -> None:
        if self.likelihood not in {"normal", "binomial"}:
            raise ValueError("likelihood must be 'normal' or 'binomial'.")
        if self.upper <= self.lower:
            raise ValueError("Metric upper bound must exceed lower bound.")
        if self.weight < 0 or self.observation_noise <= 0:
            raise ValueError("Metric weight must be non-negative and noise positive.")
        if self.prior_std <= 0 or self.prior_alpha <= 0 or self.prior_beta <= 0:
            raise ValueError("Priors must be strictly positive.")

    def normalize(self, value: float) -> float:
        scaled = (float(value) - self.lower) / (self.upper - self.lower)
        scaled = float(np.clip(scaled, 0.0, 1.0))
        return scaled if self.maximize else 1.0 - scaled


@dataclass(frozen=True)
class ObjectiveUtility:
    """Objective-specific utility definition.

    ``cost_weight`` penalizes compute cost after normalizing it by the supplied
    decision budget. Metrics from different objectives should use separate
    ``ObjectiveUtility`` instances.
    """

    name: str
    metrics: tuple[MetricSpec, ...]
    cost_weight: float = 0.10
    stop_threshold: float = 0.70
    uncertainty_threshold: float = 0.10

    def __post_init__(self) -> None:
        if not self.metrics:
            raise ValueError("An objective must define at least one metric.")
        if sum(metric.weight for metric in self.metrics) <= 0:
            raise ValueError("At least one objective metric must have positive weight.")
        if self.cost_weight < 0 or not 0 <= self.stop_threshold <= 1 or self.uncertainty_threshold <= 0:
            raise ValueError("Invalid objective utility thresholds.")


@dataclass(frozen=True)
class BayesianCandidate:
    """A plan that has already been checked by deterministic validation."""

    candidate_id: str
    strategy: str
    objective: str
    compute_cost: float = 1.0
    compatible: bool = True
    incompatibility_reason: str = ""
    metadata: Mapping[str, Any] = field(default_factory=dict)

    @classmethod
    def from_plan(cls, plan: RepresentationPlan, *, compute_cost: float = 1.0) -> "BayesianCandidate":
        return cls(
            candidate_id=plan.candidate_id or plan.strategy,
            strategy=plan.strategy,
            objective=plan.objective,
            compute_cost=float(compute_cost),
            compatible=bool(plan.supported),
            incompatibility_reason="; ".join(plan.warnings),
            metadata={"fusion": plan.fusion, "encoders": dict(plan.encoders)},
        )

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class _Posterior:
    spec: MetricSpec
    observations: int = 0
    trials: int = 0
    alpha: float | None = None
    beta: float | None = None
    mean: float | None = None
    variance: float | None = None

    def __post_init__(self) -> None:
        if self.spec.likelihood == "binomial":
            self.alpha = self.spec.prior_alpha if self.alpha is None else self.alpha
            self.beta = self.spec.prior_beta if self.beta is None else self.beta
        else:
            prior_mean = self.spec.normalize(self.spec.prior_mean)
            prior_variance = self.spec.prior_std ** 2
            self.mean = prior_mean if self.mean is None else self.mean
            self.variance = prior_variance if self.variance is None else self.variance

    @property
    def posterior_mean(self) -> float:
        if self.spec.likelihood == "binomial":
            assert self.alpha is not None and self.beta is not None
            return float(self.alpha / (self.alpha + self.beta))
        assert self.mean is not None
        return float(np.clip(self.mean, 0.0, 1.0))

    @property
    def posterior_variance(self) -> float:
        if self.spec.likelihood == "binomial":
            assert self.alpha is not None and self.beta is not None
            total = self.alpha + self.beta
            return float(self.alpha * self.beta / (total * total * (total + 1.0)))
        assert self.variance is not None
        return float(max(self.variance, 1e-12))

    def update(self, value: float, sample_size: int) -> None:
        if sample_size < 1:
            raise ValueError("sample_size must be positive.")
        if not math.isfinite(float(value)):
            raise ValueError("Observed metric must be finite.")
        normalized = self.spec.normalize(value)
        if self.spec.likelihood == "binomial":
            assert self.alpha is not None and self.beta is not None
            successes = int(round(normalized * sample_size))
            if not 0 <= successes <= sample_size:
                raise ValueError("Binomial observation is outside its sample-size bounds.")
            self.alpha += successes
            self.beta += sample_size - successes
            self.trials += sample_size
        else:
            assert self.mean is not None and self.variance is not None
            # A continuous metric such as silhouette is normally one aggregate
            # observation.  ``sample_size`` must not be treated as independent
            # cells, which would make the posterior spuriously overconfident.
            noise_variance = self.spec.observation_noise ** 2
            prior_precision = 1.0 / max(self.variance, 1e-12)
            observation_precision = 1.0 / noise_variance
            self.mean = (prior_precision * self.mean + observation_precision * normalized) / (prior_precision + observation_precision)
            self.variance = 1.0 / (prior_precision + observation_precision)
        self.observations += 1

    def sample(self, rng: np.random.Generator) -> float:
        if self.spec.likelihood == "binomial":
            assert self.alpha is not None and self.beta is not None
            return float(rng.beta(self.alpha, self.beta))
        assert self.mean is not None and self.variance is not None
        return float(np.clip(rng.normal(self.mean, math.sqrt(self.variance)), 0.0, 1.0))

    def credible_interval(self, level: float = 0.95) -> tuple[float, float]:
        if not 0.0 < level < 1.0:
            raise ValueError("Credible interval level must lie strictly between 0 and 1.")
        tail = (1.0 - level) / 2.0
        if self.spec.likelihood == "binomial":
            assert self.alpha is not None and self.beta is not None
            bounds = beta_distribution.ppf([tail, 1.0 - tail], self.alpha, self.beta)
            return float(bounds[0]), float(bounds[1])
        assert self.mean is not None and self.variance is not None
        z = float(norm.ppf(1.0 - tail))
        half_width = z * math.sqrt(self.variance)
        return max(0.0, float(self.mean - half_width)), min(1.0, float(self.mean + half_width))

    def posterior_predictive(self, trials: int = 1) -> dict[str, float | int | str]:
        """Return moments for one future observation/count under the posterior."""
        if trials < 1:
            raise ValueError("trials must be positive.")
        if self.spec.likelihood == "binomial":
            assert self.alpha is not None and self.beta is not None
            total = self.alpha + self.beta
            p = self.posterior_mean
            variance = trials * p * (1.0 - p) * (total + trials) / (total + 1.0)
            return {"distribution": "beta_binomial", "trials": trials, "mean": trials * p, "variance": variance}
        return {
            "distribution": "normal",
            "trials": 1,
            "mean": self.posterior_mean,
            "variance": self.posterior_variance + self.spec.observation_noise ** 2,
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "likelihood": self.spec.likelihood,
            "observations": self.observations,
            "trials": self.trials,
            "mean": self.posterior_mean,
            "variance": self.posterior_variance,
            "std": math.sqrt(self.posterior_variance),
            "credible_interval_95": list(self.credible_interval()),
            "posterior_predictive": self.posterior_predictive(),
        }


@dataclass(frozen=True)
class BayesianDecision:
    action: str
    candidate_id: str | None
    objective: str
    expected_utility: float
    utility_uncertainty: float
    rationale: tuple[str, ...]
    posterior: Mapping[str, Mapping[str, Mapping[str, Any]]]
    rejected_candidates: tuple[Mapping[str, Any], ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


DEFAULT_OBJECTIVES: dict[str, ObjectiveUtility] = {
    "retrieval": ObjectiveUtility("retrieval", (MetricSpec("recall@10", likelihood="binomial"),)),
    "cross_modal_prediction": ObjectiveUtility("cross_modal_prediction", (MetricSpec("recall@10", likelihood="binomial"),)),
    "classification": ObjectiveUtility("classification", (MetricSpec("accuracy", likelihood="binomial"),)),
    "clustering": ObjectiveUtility("clustering", (MetricSpec("silhouette", lower=-1.0, upper=1.0, prior_mean=0.0, observation_noise=0.20),)),
    "joint_embedding": ObjectiveUtility("joint_embedding", (MetricSpec("alignment_score", likelihood="normal", observation_noise=0.15),)),
    "exploratory": ObjectiveUtility("exploratory", (MetricSpec("silhouette", lower=-1.0, upper=1.0, observation_noise=0.20),)),
    "feature_extraction": ObjectiveUtility("feature_extraction", (MetricSpec("alignment_score", likelihood="normal", observation_noise=0.15),)),
}


class BayesianDecisionEngine:
    """Posterior updater and Thompson-sampling action selector."""

    def __init__(self, *, objectives: Mapping[str, ObjectiveUtility] | None = None, seed: int = 2026) -> None:
        self.objectives = dict(DEFAULT_OBJECTIVES if objectives is None else objectives)
        self.seed = int(seed)
        self._posteriors: dict[tuple[str, str, str], _Posterior] = {}
        self._seen_evidence: set[tuple[str, str, str]] = set()

    def _utility(self, candidate: BayesianCandidate, objective: ObjectiveUtility, samples: Mapping[str, float], budget: float) -> float:
        total_weight = sum(metric.weight for metric in objective.metrics)
        quality = sum(metric.weight * samples[metric.name] for metric in objective.metrics) / total_weight
        cost_penalty = objective.cost_weight * candidate.compute_cost / max(float(budget), 1e-12)
        return float(quality - cost_penalty)

    def _posterior(self, candidate_id: str, objective: ObjectiveUtility, metric: MetricSpec) -> _Posterior:
        key = (candidate_id, objective.name, metric.name)
        if key not in self._posteriors:
            self._posteriors[key] = _Posterior(metric)
        return self._posteriors[key]

    def update(
        self,
        candidate_id: str,
        objective_name: str,
        metrics: Mapping[str, float],
        *,
        sample_size: int = 1,
        evidence_id: str | None = None,
    ) -> dict[str, Any]:
        """Update supplied metrics without imputing missing metrics.

        ``evidence_id`` is an optional caller-provided id for a validation
        result.  Reusing it for the same candidate/objective is rejected so a
        logged result cannot accidentally be counted twice.
        """
        objective = self.objectives.get(objective_name)
        if objective is None:
            raise KeyError(f"No objective-specific utility definition for {objective_name!r}.")
        expected = {metric.name for metric in objective.metrics}
        unknown = set(metrics) - expected
        if unknown:
            raise ValueError(f"Unknown observed metrics for {objective_name}: {sorted(unknown)}")
        supplied = [metric for metric in objective.metrics if metric.name in metrics]
        if not supplied:
            raise ValueError(f"No configured metrics were supplied for {objective_name}.")
        if evidence_id is not None:
            evidence_key = (candidate_id, objective_name, evidence_id)
            if evidence_key in self._seen_evidence:
                raise ValueError(f"Evidence {evidence_id!r} was already applied to {candidate_id!r}/{objective_name!r}.")
        for metric in supplied:
            self._posterior(candidate_id, objective, metric).update(float(metrics[metric.name]), sample_size)
        if evidence_id is not None:
            self._seen_evidence.add(evidence_key)
        return {
            "updated_metrics": [metric.name for metric in supplied],
            "missing_metrics": sorted(expected - set(metrics)),
            "sample_size": sample_size,
            "evidence_id": evidence_id,
        }

    def posterior_snapshot(self, candidates: Sequence[BayesianCandidate], objective_name: str) -> dict[str, dict[str, dict[str, Any]]]:
        objective = self.objectives.get(objective_name)
        if objective is None:
            raise KeyError(f"No objective-specific utility definition for {objective_name!r}.")
        return {
            candidate.candidate_id: {metric.name: self._posterior(candidate.candidate_id, objective, metric).to_dict() for metric in objective.metrics}
            for candidate in candidates
        }

    def posterior_expected_utilities(self, candidates: Sequence[BayesianCandidate], objective_name: str, *, budget: float, observed_only: bool = True) -> dict[str, float]:
        """Return cost-aware posterior mean utilities for final selection."""
        objective = self.objectives.get(objective_name)
        if objective is None:
            raise KeyError(f"No objective-specific utility definition for {objective_name!r}.")
        utilities: dict[str, float] = {}
        for candidate in candidates:
            posteriors = [self._posterior(candidate.candidate_id, objective, metric) for metric in objective.metrics]
            if not candidate.compatible or (observed_only and not any(item.observations for item in posteriors)):
                continue
            means = {metric.name: posterior.posterior_mean for metric, posterior in zip(objective.metrics, posteriors)}
            utilities[candidate.candidate_id] = self._utility(candidate, objective, means, budget)
        return utilities

    def select_final_candidate(self, candidates: Sequence[BayesianCandidate], objective_name: str, *, budget: float) -> tuple[str | None, dict[str, float]]:
        """Select the evaluated candidate with the highest posterior utility."""
        utilities = self.posterior_expected_utilities(candidates, objective_name, budget=budget)
        if not utilities:
            return None, utilities
        return max(utilities, key=utilities.get), utilities

    def decide(self, candidates: Sequence[BayesianCandidate], objective_name: str, *, budget: float, spent: float = 0.0, seed: int | None = None) -> BayesianDecision:
        """Select an action using posterior utility and Thompson sampling.

        Incompatible or over-budget candidates are rejected before sampling.
        With no evaluated candidate, the action is ``explore``. Once the best
        posterior is sufficiently certain and above the configured threshold,
        the action is ``stop``; otherwise Thompson sampling chooses exploration
        or continued evaluation.
        """
        objective = self.objectives.get(objective_name)
        if objective is None:
            raise KeyError(f"No objective-specific utility definition for {objective_name!r}.")
        if budget <= 0 or spent < 0:
            raise ValueError("budget must be positive and spent cannot be negative.")
        usable: list[BayesianCandidate] = []
        rejected: list[Mapping[str, Any]] = []
        remaining = budget - spent
        for candidate in candidates:
            reason = candidate.incompatibility_reason
            if not candidate.compatible:
                rejected.append({"candidate_id": candidate.candidate_id, "reason": reason or "deterministic validation rejected plan"})
            elif candidate.compute_cost > remaining:
                rejected.append({"candidate_id": candidate.candidate_id, "reason": "candidate exceeds remaining computational budget"})
            else:
                usable.append(candidate)
        if not usable:
            return BayesianDecision("stop", None, objective_name, float("-inf"), float("inf"), ("No compatible candidate fits the remaining computational budget.",), self.posterior_snapshot(candidates, objective_name), tuple(rejected))

        rng = np.random.default_rng(self.seed if seed is None else seed)
        sampled: dict[str, float] = {}
        expected: dict[str, float] = {}
        uncertainty: dict[str, float] = {}
        observations: dict[str, int] = {}
        for candidate in usable:
            posteriors = [self._posterior(candidate.candidate_id, objective, metric) for metric in objective.metrics]
            samples = {metric.name: posterior.sample(rng) for metric, posterior in zip(objective.metrics, posteriors)}
            means = {metric.name: posterior.posterior_mean for metric, posterior in zip(objective.metrics, posteriors)}
            sampled[candidate.candidate_id] = self._utility(candidate, objective, samples, budget)
            expected[candidate.candidate_id] = self._utility(candidate, objective, means, budget)
            uncertainty[candidate.candidate_id] = float(math.sqrt(sum(metric.weight * posterior.posterior_variance for metric, posterior in zip(objective.metrics, posteriors)) / sum(metric.weight for metric in objective.metrics)))
            observations[candidate.candidate_id] = sum(posterior.observations for posterior in posteriors)
        best_expected = max(expected, key=expected.get)
        # Thompson sampling still explores, but every compatible candidate is
        # evaluated once before a repeat is allowed. This prevents a lucky
        # first draw from exhausting a bounded budget on one strategy and
        # makes comparison meaningful for small candidate sets.
        unseen = [candidate.candidate_id for candidate in usable if observations[candidate.candidate_id] == 0]
        sampling_pool = unseen or list(sampled)
        best_sampled = max(sampling_pool, key=sampled.get)
        best_uncertainty = uncertainty[best_expected]
        if not unseen and expected[best_expected] >= objective.stop_threshold and best_uncertainty <= objective.uncertainty_threshold:
            action = "stop"
            selected = best_expected
            rationale = (f"Posterior expected utility {expected[selected]:.3f} meets stop threshold {objective.stop_threshold:.3f}.", f"Posterior utility uncertainty {best_uncertainty:.3f} is within {objective.uncertainty_threshold:.3f}.", "Further evaluation is not selected under the configured utility and uncertainty rule.")
        else:
            selected = best_sampled
            action = "explore" if observations[selected] == 0 else "continue"
            rationale = (f"Thompson sampling selected {selected} using objective-specific posterior beliefs.", f"Expected utility={expected[selected]:.3f}; sampled utility={sampled[selected]:.3f}; uncertainty={uncertainty[selected]:.3f}.", "Deterministic compatibility and budget checks were applied before selection.")
        return BayesianDecision(action, selected, objective_name, expected[selected], uncertainty[selected], rationale, self.posterior_snapshot(candidates, objective_name), tuple(rejected))


def candidates_from_plans(plans: Sequence[RepresentationPlan], *, compute_costs: Mapping[str, float] | None = None) -> tuple[BayesianCandidate, ...]:
    """Adapt existing validated plans to Bayesian candidates without changing plans."""
    costs = compute_costs or {}
    return tuple(BayesianCandidate.from_plan(plan, compute_cost=float(costs.get(plan.candidate_id or plan.strategy, 1.0))) for plan in plans)
