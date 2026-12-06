"""Core orchestration contracts for Project 3 multimodal learning."""

from .contracts import (
    AgentConfig,
    DatasetBundle,
    DatasetProfile,
    ModalityProfile,
    RepresentationPlan,
)
from .inspection import inspect_dataset
from .planning import plan_representation
from .validation import validate_plan
from .bayesian_decision import (
    BayesianCandidate,
    BayesianDecision,
    BayesianDecisionEngine,
    MetricSpec,
    ObjectiveUtility,
)
from .bayesian_execution import (
    BayesianExecutionConfig,
    BayesianExecutionResult,
    generate_executable_plans,
    run_bayesian_execution,
)
from .llm_planner import LLMPlanner, LLMPlannerConfig, LLMPlanningError, LLMPlanningResult, compact_llm_profile, write_planning_diagnostic

__all__ = [
    "AgentConfig",
    "DatasetBundle",
    "DatasetProfile",
    "ModalityProfile",
    "RepresentationPlan",
    "inspect_dataset",
    "plan_representation",
    "validate_plan",
    "BayesianCandidate",
    "BayesianDecision",
    "BayesianDecisionEngine",
    "MetricSpec",
    "ObjectiveUtility",
    "BayesianExecutionConfig",
    "BayesianExecutionResult",
    "generate_executable_plans",
    "run_bayesian_execution",
    "LLMPlanner",
    "LLMPlannerConfig",
    "LLMPlanningError",
    "LLMPlanningResult",
    "compact_llm_profile",
    "write_planning_diagnostic",
]
