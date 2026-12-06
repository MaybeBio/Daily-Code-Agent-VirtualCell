"""Execution loop connecting Bayesian decisions to real validation runs.

The loop is deliberately executor-based: dataset loaders and trainers remain
owned by their existing workflows, while this module owns validation-safe
candidate selection, budget accounting, posterior updates, and finalization.
"""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

from .bayesian_decision import BayesianCandidate, BayesianDecisionEngine
from .contracts import AgentConfig, DatasetProfile, RepresentationPlan
from .planning import generate_compatible_plans
from .validation import validate_plan


@dataclass(frozen=True)
class BayesianExecutionConfig:
    budget: float = 3.0
    max_decisions: int = 3
    metric_name: str = "recall@10"
    sample_size_key: str = "n_pairs"
    output_dir: Path | None = None

    def __post_init__(self) -> None:
        if self.budget <= 0 or self.max_decisions < 1:
            raise ValueError("budget must be positive and max_decisions must be positive.")


@dataclass(frozen=True)
class BayesianExecutionResult:
    selected_plan: RepresentationPlan | None
    final_result: Mapping[str, Any] | None
    decisions: tuple[Mapping[str, Any], ...]
    validation_runs: tuple[Mapping[str, Any], ...]
    candidates: tuple[Mapping[str, Any], ...]
    spent: float
    status: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "selected_plan": self.selected_plan.to_dict() if self.selected_plan else None,
            "final_result": dict(self.final_result) if self.final_result else None,
            "decisions": [dict(item) for item in self.decisions],
            "validation_runs": [dict(item) for item in self.validation_runs],
            "candidates": [dict(item) for item in self.candidates],
            "spent": self.spent,
            "status": self.status,
        }


Executor = Callable[[RepresentationPlan, str, Path], Mapping[str, Any]]


def generate_executable_plans(
    profile: DatasetProfile,
    objective: str,
    strategy_names: Sequence[str],
    *,
    agent_config: AgentConfig | None = None,
) -> tuple[RepresentationPlan, ...]:
    """Generate only registry-valid plans for caller-confirmed executors.

    ``strategy_names`` is intentionally explicit: registry membership alone
    does not claim that a dataset workflow has a runnable trainer.
    """
    plans = generate_compatible_plans(profile, objective, strategy_names, config=agent_config)
    return tuple(plan for plan in plans if validate_plan(profile, plan, memory_gb=(agent_config or AgentConfig()).memory_gb, compute=(agent_config or AgentConfig()).compute).valid)


def run_bayesian_execution(
    profile: DatasetProfile,
    objective: str,
    plans: Sequence[RepresentationPlan],
    engine: BayesianDecisionEngine,
    executor: Executor,
    config: BayesianExecutionConfig,
    *,
    agent_config: AgentConfig | None = None,
    compute_costs: Mapping[str, float] | None = None,
) -> BayesianExecutionResult:
    """Run real validation executions until the Bayesian policy stops.

    The executor receives ``phase='validation'`` during selection and
    ``phase='test'`` exactly once after selection. It must return a scalar
    ``validation_metric`` for validation runs; no simulated metric is created
    here. Test metrics are never sent to ``engine.update``.
    """
    if not plans:
        raise ValueError("At least one executable plan is required.")
    agent_config = agent_config or AgentConfig()
    candidates: list[BayesianCandidate] = []
    candidate_plans: dict[str, RepresentationPlan] = {}
    for plan in plans:
        candidate_id = plan.candidate_id or plan.strategy
        result = validate_plan(profile, plan, memory_gb=agent_config.memory_gb, compute=agent_config.compute)
        candidate = BayesianCandidate.from_plan(plan, compute_cost=float((compute_costs or {}).get(candidate_id, 1.0)))
        if not result.valid:
            candidate = BayesianCandidate(candidate.candidate_id, candidate.strategy, candidate.objective, candidate.compute_cost, False, "; ".join(issue.message for issue in result.issues), candidate.metadata)
        candidates.append(candidate)
        candidate_plans[candidate_id] = plan

    decisions: list[Mapping[str, Any]] = []
    validation_runs: list[Mapping[str, Any]] = []
    spent = 0.0
    selected_id: str | None = None
    status = "budget_exhausted"
    for index in range(config.max_decisions):
        decision = engine.decide(candidates, objective, budget=config.budget, spent=spent, seed=agent_config.seed + index)
        decision_payload = {"decision_index": index, **decision.to_dict()}
        decisions.append(decision_payload)
        if decision.candidate_id is None:
            status = "no_feasible_candidate"
            break
        selected_id = decision.candidate_id
        if decision.action == "stop":
            status = "stopped_by_posterior"
            break
        plan = candidate_plans[selected_id]
        run_dir = (config.output_dir or Path(".")) / "bayesian_validation" / f"decision_{index}_{selected_id}"
        result = dict(executor(plan, "validation", run_dir))
        if config.metric_name not in result and "validation_metric" not in result:
            raise ValueError(f"Validation executor must return {config.metric_name!r} or 'validation_metric'.")
        metric_value = float(result.get(config.metric_name, result["validation_metric"]))
        sample_size = int(result.get(config.sample_size_key, 1))
        update = engine.update(selected_id, objective, {config.metric_name: metric_value}, sample_size=sample_size, evidence_id=f"decision-{index}-{selected_id}")
        cost = next(candidate.compute_cost for candidate in candidates if candidate.candidate_id == selected_id)
        spent += cost
        validation_runs.append({"decision_index": index, "candidate_id": selected_id, "metric": metric_value, "sample_size": sample_size, "compute_cost": cost, "result": result, "posterior_update": update})
    if selected_id is None:
        return BayesianExecutionResult(None, None, tuple(decisions), tuple(validation_runs), tuple(candidate.to_dict() for candidate in candidates), spent, status)

    final_id, final_utilities = engine.select_final_candidate(candidates, objective, budget=config.budget)
    if final_id is not None:
        selected_id = final_id
        decisions.append({"decision_index": len(decisions), "action": "final_select", "candidate_id": selected_id, "posterior_expected_utilities": final_utilities, "reason": "Highest cost-aware posterior expected utility among candidates with real validation evidence."})
    selected_plan = candidate_plans[selected_id]
    final_dir = (config.output_dir or Path(".")) / "bayesian_final" / selected_id
    final_result = dict(executor(selected_plan, "test", final_dir))
    output = config.output_dir
    if output is not None:
        output.mkdir(parents=True, exist_ok=True)
        (output / "bayesian_execution.json").write_text(json.dumps({"profile": profile.to_dict(), "objective": objective, "result": BayesianExecutionResult(selected_plan, final_result, tuple(decisions), tuple(validation_runs), tuple(candidate.to_dict() for candidate in candidates), spent, status).to_dict()}, indent=2, default=str, sort_keys=True) + "\n")
    return BayesianExecutionResult(selected_plan, final_result, tuple(decisions), tuple(validation_runs), tuple(candidate.to_dict() for candidate in candidates), spent, status)
