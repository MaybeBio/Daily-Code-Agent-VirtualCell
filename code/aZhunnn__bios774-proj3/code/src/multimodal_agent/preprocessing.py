"""Registry-backed preprocessing plans and validation."""

from __future__ import annotations

from dataclasses import dataclass
from numbers import Real
from typing import Any, Mapping

from .contracts import DatasetProfile, PreprocessingStep


@dataclass(frozen=True)
class PreprocessingOperationSpec:
    operation: str
    modality_types: tuple[str, ...]
    required_parameters: tuple[str, ...]
    optional_parameters: tuple[str, ...]
    parameter_schema: Mapping[str, Mapping[str, Any]]
    dependencies: tuple[str, ...] = ()
    trainers: tuple[str, ...] = ("roco", "multiome")
    description: str = ""


PREPROCESSING_OPERATIONS: dict[str, PreprocessingOperationSpec] = {
    "resize": PreprocessingOperationSpec("resize", ("image",), (), ("size",), {"size": {"type": "integer", "minimum": 16, "maximum": 512}}, description="Resize image tensors before the image encoder."),
    "normalize": PreprocessingOperationSpec("normalize", ("image",), (), ("statistics",), {"statistics": {"type": "string", "enum": ["encoder_default"]}}, dependencies=("resize",), description="Apply registered image encoder normalization."),
    "light_augmentation": PreprocessingOperationSpec("light_augmentation", ("image",), (), ("enabled",), {"enabled": {"type": "boolean"}}, dependencies=("normalize",), description="Apply conservative training-only image augmentation."),
    "tokenize": PreprocessingOperationSpec("tokenize", ("text",), (), ("tokenizer",), {"tokenizer": {"type": "string", "enum": ["registry_encoder_default"]}}, description="Convert text with the registered deterministic text representation."),
    "truncate": PreprocessingOperationSpec("truncate", ("text",), (), ("max_length",), {"max_length": {"type": "integer", "minimum": 8, "maximum": 1024}}, dependencies=("tokenize",), description="Bound text sequence length."),
    "handle_missing_text": PreprocessingOperationSpec("handle_missing_text", ("text",), (), ("policy",), {"policy": {"type": "string", "enum": ["mask_and_exclude_from_pair_loss"]}}, dependencies=("tokenize",), description="Exclude missing text; never impute clinical text."),
    "quality_control": PreprocessingOperationSpec("quality_control", ("scrna",), (), ("count_aware",), {"count_aware": {"type": "boolean"}}, description="Use count-aware cell QC before model preprocessing."),
    "normalize_counts": PreprocessingOperationSpec("normalize_counts", ("scrna",), ("method",), (), {"method": {"type": "string", "enum": ["library_size_log1p"]}}, dependencies=("quality_control",), description="Train-fitted library-size normalization and log1p."),
    "select_features": PreprocessingOperationSpec("select_features", ("scrna",), ("method",), ("max_features",), {"method": {"type": "string", "enum": ["highly_variable"]}, "max_features": {"type": "integer", "minimum": 1, "maximum": 100000}}, dependencies=("normalize_counts",), description="Select RNA features using training cells only."),
    "filter_sparse_features": PreprocessingOperationSpec("filter_sparse_features", ("scatac",), ("min_cells",), (), {"min_cells": {"type": "integer", "minimum": 1, "maximum": 100000}}, description="Remove ATAC features seen in fewer than min_cells training cells."),
    "tfidf": PreprocessingOperationSpec("tfidf", ("scatac",), (), (), {}, dependencies=("filter_sparse_features",), description="Apply train-fitted sparse ATAC TF-IDF."),
    "lsi": PreprocessingOperationSpec("lsi", ("scatac",), ("components",), (), {"components": {"type": "integer", "minimum": 2, "maximum": 512}}, dependencies=("tfidf",), description="Apply train-fitted sparse truncated SVD."),
    "record_missingness": PreprocessingOperationSpec("record_missingness", ("image", "text", "scrna", "scatac"), ("fraction",), (), {"fraction": {"type": "number", "minimum": 0.0, "maximum": 1.0}}, description="Record missingness provenance without imputation."),
    "validate_schema": PreprocessingOperationSpec("validate_schema", ("image", "text", "scrna", "scatac"), (), (), {}, description="Validate an adapter schema before execution."),
}


_ANTHROPIC_UNSUPPORTED_SCHEMA_KEYWORDS = frozenset({
    "minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum", "multipleOf",
    "minLength", "maxLength", "minProperties", "maxProperties", "maxItems",
    "uniqueItems", "oneOf", "not",
})


def _anthropic_safe_schema(value: Any) -> Any:
    """Remove provider-unsupported constraints without changing local schemas."""
    if isinstance(value, Mapping):
        return {key: _anthropic_safe_schema(item) for key, item in value.items() if key not in _ANTHROPIC_UNSUPPORTED_SCHEMA_KEYWORDS}
    if isinstance(value, list):
        return [_anthropic_safe_schema(item) for item in value]
    return value


def preprocessing_operation_schema(*, provider: str = "local") -> dict[str, Any]:
    """Return the registry-derived schema for one structured preprocessing step.

    The local schema retains range constraints for Python validation. The
    Anthropic schema intentionally uses a small, operation-agnostic contract.
    Native grammar compilation becomes expensive when every operation gets its
    own branch. Required parameters and ranges therefore remain local
    registry validation concerns, while the prompt exposes those rules in
    compact capability metadata.
    """
    properties: dict[str, Any] = {}
    for spec in PREPROCESSING_OPERATIONS.values():
        properties.update(spec.parameter_schema)
    schema = {"type": "object", "additionalProperties": False, "required": ["modality", "operation", "parameters"], "properties": {"modality": {"type": "string"}, "operation": {"type": "string", "enum": list(PREPROCESSING_OPERATIONS)}, "parameters": {"type": "object", "additionalProperties": False, "properties": properties}}}
    if provider != "anthropic":
        return schema
    # Anthropic's native grammar compiler is sensitive to large nested
    # operation-specific unions. Use a lossless typed key/value encoding:
    #   {"name":"components", "value":"50", "value_type":"integer"}
    # The value is deliberately a string so the API schema stays compact and
    # range-free. ``normalize_preprocessing_steps`` converts and validates it
    # against the executable registry before any trainer is invoked.
    return {
        "type": "object",
        "additionalProperties": False,
        "required": ["modality", "operation", "parameters"],
        "properties": {
            "modality": {"type": "string"},
            "operation": {"type": "string", "enum": list(PREPROCESSING_OPERATIONS)},
            "parameters": {
                "type": "array",
                "items": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["name", "value", "value_type"],
                    "properties": {
                        "name": {"type": "string"},
                        "value": {"type": "string"},
                        "value_type": {"type": "string", "enum": ["string", "integer", "number", "boolean"]},
                    },
                },
            },
        },
    }


def _decode_parameter_entries(raw_parameters: Any, *, operation: str) -> dict[str, Any]:
    """Decode the compact API representation without adding defaults.

    Mapping parameters remain accepted for deterministic callers and backwards
    compatibility. API-shaped list entries must be explicit, unique, typed,
    and scalar; semantic validation is performed by the operation registry
    immediately after decoding.
    """
    if isinstance(raw_parameters, Mapping):
        return dict(raw_parameters)
    if not isinstance(raw_parameters, list):
        raise ValueError(f"operation {operation!r} parameters must be a typed entry array or object")
    decoded: dict[str, Any] = {}
    allowed_fields = {"name", "value", "value_type"}
    for index, entry in enumerate(raw_parameters):
        if not isinstance(entry, Mapping):
            raise ValueError(f"operation {operation!r} parameter entry {index} must be an object")
        unknown = set(entry) - allowed_fields
        if unknown:
            raise ValueError(f"operation {operation!r} parameter entry {index} has unsupported fields: {sorted(unknown)}")
        if set(entry) != allowed_fields:
            raise ValueError(f"operation {operation!r} parameter entry {index} requires name, value, and value_type")
        name, value, value_type = entry["name"], entry["value"], entry["value_type"]
        if not isinstance(name, str) or not name:
            raise ValueError(f"operation {operation!r} parameter entry {index} name must be a non-empty string")
        if name in decoded:
            raise ValueError(f"operation {operation!r} contains duplicate parameter {name!r}")
        if not isinstance(value, str):
            raise ValueError(f"operation {operation!r} parameter {name!r} value must be encoded as a string")
        if value_type not in {"string", "integer", "number", "boolean"}:
            raise ValueError(f"operation {operation!r} parameter {name!r} has unsupported value_type {value_type!r}")
        try:
            if value_type == "string":
                converted: Any = value
            elif value_type == "integer":
                if not value or any(char not in "+-0123456789" for char in value) or value in {"+", "-"}:
                    raise ValueError
                converted = int(value)
            elif value_type == "number":
                converted = float(value)
                if converted != converted or converted in {float("inf"), float("-inf")}:
                    raise ValueError
            else:
                if value not in {"true", "false"}:
                    raise ValueError
                converted = value == "true"
        except (TypeError, ValueError, OverflowError):
            raise ValueError(f"operation {operation!r} parameter {name!r} has invalid {value_type} value") from None
        decoded[name] = converted
    return decoded


def plan_preprocessing(profile: DatasetProfile) -> tuple[PreprocessingStep, ...]:
    steps: list[PreprocessingStep] = []
    for modality in profile.modalities:
        kind = modality.modality_type
        if kind == "image":
            steps.extend([PreprocessingStep(modality.name, "resize", {"size": 224}, "Use a bounded common image size for registered image encoders."), PreprocessingStep(modality.name, "normalize", {"statistics": "encoder_default"}, "Match the selected image encoder input scale.")])
            if modality.n_samples >= 64:
                steps.append(PreprocessingStep(modality.name, "light_augmentation", {"enabled": True}, "Use conservative training augmentation when sample size supports it."))
        elif kind == "text":
            steps.extend([PreprocessingStep(modality.name, "tokenize", {"tokenizer": "registry_encoder_default"}, "Tokenize with the selected biomedical text encoder."), PreprocessingStep(modality.name, "truncate", {"max_length": 256}, "Bound memory use while retaining report context."), PreprocessingStep(modality.name, "handle_missing_text", {"policy": "mask_and_exclude_from_pair_loss"}, "Do not fabricate clinical text for missing observations.")])
        elif kind == "scrna":
            steps.extend([PreprocessingStep(modality.name, "quality_control", {"count_aware": True}, "Apply count-aware QC before normalization."), PreprocessingStep(modality.name, "normalize_counts", {"method": "library_size_log1p"}, "Preserve nonnegative count semantics."), PreprocessingStep(modality.name, "select_features", {"method": "highly_variable", "max_features": 2000}, "Control dimensionality using training data only.")])
        elif kind == "scatac":
            steps.extend([PreprocessingStep(modality.name, "filter_sparse_features", {"min_cells": 3}, "Remove uninformative sparse peaks."), PreprocessingStep(modality.name, "tfidf", {}, "Use a sparse-safe transformation for accessibility counts."), PreprocessingStep(modality.name, "lsi", {"components": 50}, "Use sparse-aware dimensionality reduction before fusion.")])
        else:
            steps.append(PreprocessingStep(modality.name, "validate_schema", {}, "Unknown modalities require an explicit adapter before training."))
        if modality.missing_fraction > 0:
            steps.append(PreprocessingStep(modality.name, "record_missingness", {"fraction": modality.missing_fraction}, "Preserve missingness provenance; do not silently impute across modalities."))
    return tuple(steps)


def preprocessing_capability_catalog(profile: DatasetProfile) -> list[dict[str, object]]:
    """Return operations, parameter schemas, dependencies, and trainer support."""
    expected = plan_preprocessing(profile)
    catalog: list[dict[str, object]] = []
    for step in expected:
        spec = PREPROCESSING_OPERATIONS[step.operation]
        modality_type = next(item.modality_type for item in profile.modalities if item.name == step.modality)
        catalog.append({"modality": step.modality, "modality_type": modality_type, "operation": spec.operation, "default_parameters": dict(step.parameters), "required_parameters": list(spec.required_parameters), "optional_parameters": list(spec.optional_parameters), "parameter_schema": {key: dict(value) for key, value in spec.parameter_schema.items()}, "dependencies": list(spec.dependencies), "trainers": list(spec.trainers), "parameter_encoding": "parameters is an array of {name, value, value_type}; values are strings encoded as string, integer, number, or boolean", "execution": spec.description})
    return catalog


def _valid_scalar(value: Any, schema: Mapping[str, Any]) -> bool:
    kind = schema.get("type")
    valid_type = ((kind == "integer" and isinstance(value, int) and not isinstance(value, bool)) or (kind == "number" and isinstance(value, Real) and not isinstance(value, bool)) or (kind == "boolean" and isinstance(value, bool)) or (kind == "string" and isinstance(value, str)))
    if not valid_type or ("enum" in schema and value not in schema["enum"]):
        return False
    if isinstance(value, Real) and (("minimum" in schema and value < schema["minimum"]) or ("maximum" in schema and value > schema["maximum"])):
        return False
    return True


def normalize_preprocessing_steps(profile: DatasetProfile, raw_steps: Any, *, allow_legacy_identifiers: bool = True) -> tuple[PreprocessingStep, ...]:
    """Convert a proposal to typed steps, rejecting unknown or non-executable content."""
    expected = plan_preprocessing(profile)
    by_operation = {(step.modality, step.operation): step for step in expected}
    if not isinstance(raw_steps, list):
        raise ValueError("preprocessing must be an array of structured objects")
    normalized: list[PreprocessingStep] = []
    for index, item in enumerate(raw_steps):
        if isinstance(item, str) and allow_legacy_identifiers:
            matches = [step for step in expected if step.operation == item]
            if len(matches) != 1:
                raise ValueError(f"preprocessing must use canonical operations or structured objects; legacy identifier {item!r} is ambiguous or unsupported")
            normalized.append(matches[0])
            continue
        if not isinstance(item, Mapping):
            raise ValueError(f"preprocessing[{index}] must be an object")
        # ``rationale`` is retained on internal PreprocessingStep objects for
        # auditability, but is not an executable planner field.
        unknown = set(item) - {"modality", "operation", "parameters", "rationale"}
        if unknown:
            raise ValueError(f"preprocessing[{index}] has unsupported fields: {sorted(unknown)}")
        modality, operation, parameters = item.get("modality"), item.get("operation"), item.get("parameters", {})
        if not isinstance(modality, str) or not isinstance(operation, str):
            raise ValueError(f"preprocessing[{index}] requires string modality/operation")
        spec = PREPROCESSING_OPERATIONS.get(operation)
        profile_modality = next((value for value in profile.modalities if value.name == modality), None)
        if spec is None:
            raise ValueError(f"unknown preprocessing operation {operation!r}")
        if profile_modality is None or profile_modality.modality_type not in spec.modality_types:
            found = profile_modality.modality_type if profile_modality else "missing modality"
            raise ValueError(f"operation {operation!r} is incompatible with modality {modality!r} ({found})")
        parameters = _decode_parameter_entries(parameters, operation=operation)
        allowed = set(spec.required_parameters) | set(spec.optional_parameters)
        if set(parameters) - allowed:
            raise ValueError(f"operation {operation!r} has unsupported parameters: {sorted(set(parameters) - allowed)}")
        if set(spec.required_parameters) - set(parameters):
            raise ValueError(f"operation {operation!r} is missing required parameters: {sorted(set(spec.required_parameters) - set(parameters))}")
        for name, schema in spec.parameter_schema.items():
            if name in parameters and not _valid_scalar(parameters[name], schema):
                raise ValueError(f"operation {operation!r} parameter {name!r} is outside its supported schema")
        if operation == "record_missingness" and abs(float(parameters["fraction"]) - profile_modality.missing_fraction) > 1e-9:
            raise ValueError("record_missingness fraction must match inspected missing_fraction")
        canonical = by_operation.get((modality, operation))
        if canonical is None:
            raise ValueError(f"operation {operation!r} is not required for modality {modality!r}")
        normalized.append(PreprocessingStep(modality, operation, parameters, canonical.rationale))
    expected_keys = [(step.modality, step.operation) for step in expected]
    actual_keys = [(step.modality, step.operation) for step in normalized]
    if len(actual_keys) != len(set(actual_keys)):
        raise ValueError("preprocessing operations must occur at most once per modality")
    if set(actual_keys) != set(expected_keys):
        raise ValueError(f"preprocessing must cover executable profile operations; missing={sorted(set(expected_keys)-set(actual_keys))}; extra={sorted(set(actual_keys)-set(expected_keys))}")
    positions = {key: index for index, key in enumerate(actual_keys)}
    for step in normalized:
        for dependency in PREPROCESSING_OPERATIONS[step.operation].dependencies:
            key = (step.modality, dependency)
            if key not in positions or positions[key] > positions[(step.modality, step.operation)]:
                raise ValueError(f"operation {step.operation!r} must follow dependency {dependency!r} for modality {step.modality!r}")
    return tuple(normalized)


def validate_preprocessing_steps(profile: DatasetProfile, steps: tuple[PreprocessingStep, ...], *, trainer: str) -> tuple[str, ...]:
    try:
        normalized = normalize_preprocessing_steps(profile, [step.to_dict() for step in steps], allow_legacy_identifiers=False)
    except ValueError as exc:
        return (str(exc),)
    return tuple(f"operation {step.operation!r} is not implemented by trainer {trainer!r}" for step in normalized if trainer not in PREPROCESSING_OPERATIONS[step.operation].trainers)
