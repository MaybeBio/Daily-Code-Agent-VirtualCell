"""Registry-constrained deterministic planning with an optional LLM proposal hook."""

from __future__ import annotations

from collections.abc import Callable, Mapping
import logging
from typing import Any

from dataclasses import replace

from .contracts import AgentConfig, DatasetProfile, RepresentationPlan
from .preprocessing import plan_preprocessing
from .registry import strategy
from .validation import validate_plan

LOGGER = logging.getLogger(__name__)


def select_plan_with_bayesian_decision(
    plans: tuple[RepresentationPlan, ...] | list[RepresentationPlan],
    objective: str,
    engine: "BayesianDecisionEngine",
    *,
    budget: float,
    spent: float = 0.0,
    seed: int | None = None,
) -> tuple[RepresentationPlan, "BayesianDecision"]:
    """Select among already validated registry plans using posterior utility.

    This adapter is intentionally separate from ``plan_representation`` so all
    existing deterministic callers retain their behavior. Callers should pass
    plans only after the existing ``validate_plan`` checks have succeeded.
    """
    from .bayesian_decision import BayesianDecision, BayesianDecisionEngine, candidates_from_plans

    if not isinstance(engine, BayesianDecisionEngine):
        raise TypeError("engine must be a BayesianDecisionEngine")
    if not plans:
        raise ValueError("At least one validated plan is required.")
    candidates = candidates_from_plans(plans)
    decision = engine.decide(candidates, objective, budget=budget, spent=spent, seed=seed)
    if decision.candidate_id is None:
        return plans[0], decision
    selected = next((plan for plan in plans if (plan.candidate_id or plan.strategy) == decision.candidate_id), None)
    if selected is None:
        raise RuntimeError(f"Bayesian decision selected unknown plan {decision.candidate_id!r}.")
    return selected, decision


def generate_compatible_plans(
    profile: DatasetProfile,
    objective: str,
    strategy_names: tuple[str, ...] | list[str],
    *,
    config: AgentConfig | None = None,
) -> tuple[RepresentationPlan, ...]:
    """Build registry-valid plans for explicitly available executors."""
    plans: list[RepresentationPlan] = []
    for strategy_name in strategy_names:
        plan = plan_representation(
            profile,
            objective,
            config=config,
            proposal=lambda _context, selected=strategy_name: {"strategy": selected},
        )
        if plan.candidate_id not in {item.candidate_id for item in plans}:
            plans.append(plan)
    return tuple(plans)


def _objective(text: str, labels: bool) -> str:
    lower = text.lower()
    if "feature extraction" in lower or "extract features" in lower:
        return "feature_extraction"
    if any(word in lower for word in ("retrieval", "search", "image-text")):
        return "retrieval"
    if any(word in lower for word in ("classif", "predict label", "supervised")) and labels:
        return "classification"
    if any(word in lower for word in ("cross-modal", "cross modal", "translation")):
        return "cross_modal_prediction"
    if any(word in lower for word in ("cluster", "cell type")):
        return "clustering"
    if any(word in lower for word in ("explor", "visual")):
        return "exploratory"
    return "joint_embedding"


def _default_strategy(profile: DatasetProfile, objective_name: str) -> str:
    types = {item.modality_type for item in profile.modalities}
    if objective_name == "feature_extraction":
        return "pretrained_feature_extraction"
    if types == {"image", "text"} and profile.pairing.paired and objective_name in {"retrieval", "joint_embedding", "cross_modal_prediction"}:
        return "clip_contrastive"
    if types == {"scrna", "scatac"} and profile.pairing.paired and objective_name in {"joint_embedding", "clustering", "cross_modal_prediction"}:
        return "paired_omics_contrastive"
    if profile.available_labels and objective_name == "classification":
        return "supervised_joint"
    if len(profile.modalities) >= 2:
        return "multimodal_fusion"
    return "pretrained_feature_extraction"


def _encoders(profile: DatasetProfile) -> dict[str, str]:
    mapping = {"image": "image_resnet_frozen", "text": "text_biomedical_frozen", "scrna": "scrna_lsi", "scatac": "scatac_lsi"}
    return {item.name: mapping.get(item.modality_type, "generic_tabular") for item in profile.modalities}


def plan_representation(profile: DatasetProfile, objective: str, config: AgentConfig | None = None, proposal: Callable[[dict[str, Any]], Mapping[str, Any]] | None = None) -> RepresentationPlan:
    config = config or AgentConfig()
    objective_name = _objective(objective, profile.available_labels)
    selected = _default_strategy(profile, objective_name)
    proposed: Mapping[str, Any] | None = None
    if proposal is not None:
        proposed = proposal({"profile": profile.to_dict(), "objective": objective, "strategies": [selected], "registry_constrained": True})
        if proposed.get("strategy"):
            selected = str(proposed["strategy"])
        if proposed.get("objective"):
            objective_name = str(proposed["objective"])
    fusion_name = "projection_heads" if selected in {"clip_contrastive", "paired_omics_contrastive"} else "late_concat"
    plan_warnings = ("Pairing is incomplete; paired losses must use shared IDs only.",) if not profile.pairing.paired and profile.pairing.shared_count else ()
    plan = RepresentationPlan(
        strategy=selected,
        encoders=dict(proposed.get("encoders", _encoders(profile))) if proposed else _encoders(profile),
        fusion=str(proposed.get("fusion", fusion_name)) if proposed else fusion_name,
        objective=objective_name,
        preprocessing=plan_preprocessing(profile),
        evaluation_metrics=("cross_modal_retrieval" if objective_name == "retrieval" else "embedding_alignment", "neighborhood_preservation", "seed_stability"),
        downstream_analysis=("retrieval" if objective_name == "retrieval" else "joint_embedding_visualization", "clustering", "linear_probe" if profile.available_labels else "label_free_clustering"),
        computational_requirements=(f"compute={config.compute}", f"memory_gb>={4 if selected in {'clip_contrastive', 'paired_omics_contrastive'} else 1}", "no_network_downloads" if not config.allow_network else "network_allowed_by_config"),
        rationale=(f"Objective classified as '{objective_name}'.", f"Selected '{selected}' from the supported registry based on modalities, pairing, labels, and budget.", "Preprocessing is modality-specific and preserves missingness provenance.",),
        candidate_id=f"{selected}:{objective_name}",
        warnings=plan_warnings,
        training_parameters=dict(proposed.get("training_parameters", {})) if proposed else {},
    )
    result = validate_plan(profile, plan, memory_gb=config.memory_gb, compute=config.compute)
    LOGGER.info("decision strategy=%s objective=%s valid=%s rationale=%s", plan.strategy, plan.objective, result.valid, " | ".join(plan.rationale))
    if not result.valid:
        # Deterministic fallback is deliberately conservative and still validated.
        fallback = replace(plan, strategy="multimodal_fusion", fusion="late_concat", candidate_id="multimodal_fusion:fallback", warnings=tuple(issue.message for issue in result.issues))
        fallback_result = validate_plan(profile, fallback, memory_gb=config.memory_gb, compute=config.compute)
        if not fallback_result.valid:
            return replace(fallback, supported=False, warnings=tuple(issue.message for issue in fallback_result.issues))
        return fallback
    return plan
