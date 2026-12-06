"""Deterministic validation for registry-constrained representation plans."""

from __future__ import annotations

from .contracts import DatasetProfile, RepresentationPlan, ValidationIssue, ValidationResult
from .preprocessing import validate_preprocessing_steps
from .registry import encoder, fusion, objective, strategy


def validate_plan(profile: DatasetProfile, plan: RepresentationPlan, *, memory_gb: float = 8.0, compute: str = "cpu") -> ValidationResult:
    issues: list[ValidationIssue] = []
    selected_strategy = strategy(plan.strategy)
    selected_objective = objective(plan.objective)
    selected_fusion = fusion(plan.fusion)
    types = {item.modality_type for item in profile.modalities}
    names = {item.name for item in profile.modalities}
    if selected_strategy is None:
        issues.append(ValidationIssue("unsupported_strategy", f"Strategy '{plan.strategy}' is not registered."))
    if selected_objective is None:
        issues.append(ValidationIssue("unsupported_objective", f"Objective '{plan.objective}' is not registered."))
    if selected_fusion is None:
        issues.append(ValidationIssue("unsupported_fusion", f"Fusion '{plan.fusion}' is not registered."))
    if selected_strategy and selected_objective and plan.objective not in selected_strategy.objectives:
        issues.append(ValidationIssue("objective_strategy_mismatch", f"{plan.strategy} does not support {plan.objective}."))
    if selected_objective and selected_objective.requires_labels and not profile.available_labels:
        issues.append(ValidationIssue("labels_required", "This objective requires labels, but no supervision was detected."))
    if selected_objective and selected_objective.required_pairing and not profile.pairing.paired:
        issues.append(ValidationIssue("pairing_required", "This objective requires exact paired observations."))
    if selected_strategy:
        if selected_strategy.required_modalities and not set(selected_strategy.required_modalities).issubset(types):
            issues.append(ValidationIssue("modality_mismatch", f"{plan.strategy} requires modality types {selected_strategy.required_modalities}; found {sorted(types)}."))
        if not selected_strategy.required_modalities and len(profile.modalities) < 2:
            issues.append(ValidationIssue("modality_arity", f"{plan.strategy} requires at least two modalities."))
        if selected_strategy.requires_pairing and not profile.pairing.paired:
            issues.append(ValidationIssue("pairing_required", f"{plan.strategy} requires exact pairing."))
        if selected_strategy.max_samples_cpu and compute == "cpu" and profile.total_samples > selected_strategy.max_samples_cpu:
            issues.append(ValidationIssue("sample_budget", "Dataset exceeds the registered CPU sample budget."))
        if memory_gb < selected_strategy.min_memory_gb:
            issues.append(ValidationIssue("memory_budget", f"{plan.strategy} requires at least {selected_strategy.min_memory_gb} GB."))
    if selected_fusion and not (selected_fusion.min_modalities <= len(profile.modalities) and (selected_fusion.max_modalities is None or len(profile.modalities) <= selected_fusion.max_modalities)):
        issues.append(ValidationIssue("fusion_arity", f"Fusion '{plan.fusion}' is incompatible with {len(profile.modalities)} modalities."))
    if set(plan.encoders) != names:
        issues.append(ValidationIssue("encoder_coverage", f"Plan encoders must cover exactly {sorted(names)}."))
    trainer = "roco" if types == {"image", "text"} else "multiome" if types == {"scrna", "scatac"} else "unknown"
    for message in validate_preprocessing_steps(profile, plan.preprocessing, trainer=trainer):
        issues.append(ValidationIssue("preprocessing_invalid", message))
    for modality_name, encoder_name in plan.encoders.items():
        selected_encoder = encoder(encoder_name)
        modality = next((item for item in profile.modalities if item.name == modality_name), None)
        if selected_encoder is None:
            issues.append(ValidationIssue("unsupported_encoder", f"Encoder '{encoder_name}' is not registered."))
        elif modality and modality.modality_type not in selected_encoder.modality_types:
            issues.append(ValidationIssue("encoder_input_mismatch", f"Encoder '{encoder_name}' cannot consume {modality.modality_type}."))
        elif selected_encoder and memory_gb < selected_encoder.min_memory_gb:
            issues.append(ValidationIssue("encoder_memory_budget", f"Encoder '{encoder_name}' requires at least {selected_encoder.min_memory_gb} GB."))
    return ValidationResult(not any(issue.severity == "error" for issue in issues), tuple(issues))


def assert_valid(profile: DatasetProfile, plan: RepresentationPlan, **kwargs: object) -> None:
    result = validate_plan(profile, plan, **kwargs)
    if not result.valid:
        message = "; ".join(issue.message for issue in result.issues if issue.severity == "error")
        raise ValueError(f"Invalid representation plan: {message}")
