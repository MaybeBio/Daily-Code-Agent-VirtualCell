"""Structured LLM planning with strict local validation.

The language model proposes plans only. It never executes code, invokes a
shell, or bypasses the registry and deterministic plan validator.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from collections import Counter
import json
import os
import re
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

from .contracts import AgentConfig, DatasetProfile, RepresentationPlan
from .planning import plan_representation
from .preprocessing import normalize_preprocessing_steps, plan_preprocessing, preprocessing_capability_catalog, preprocessing_operation_schema
from .registry import ENCODERS, encoder, fusion, objective, strategy
from .validation import validate_plan


class LLMPlanningError(RuntimeError):
    """Raised when LLM planning cannot produce a usable structured response."""

    def __init__(self, message: str, *, diagnostics: Mapping[str, Any] | None = None) -> None:
        super().__init__(message)
        self.diagnostics = dict(diagnostics or {})


@dataclass(frozen=True)
class LLMPlannerConfig:
    provider: str = "openai_compatible"
    model: str = "gpt-4o-mini"
    api_key_env: str | None = None
    base_url: str | None = None
    timeout_seconds: float = 60.0
    max_output_tokens: int = 1600
    retry_max_output_tokens: int = 2400
    max_retries: int = 1
    max_validation_revisions: int | None = None
    use_native_structured_output: bool = True

    def __post_init__(self) -> None:
        if self.provider not in {"openai_compatible", "anthropic"}:
            raise LLMPlanningError("Unsupported LLM provider %r; supported providers: 'openai_compatible', 'anthropic'." % self.provider)
        if not self.model.strip():
            raise LLMPlanningError("LLM model identifier cannot be empty.")
        if self.max_output_tokens < 256 or self.retry_max_output_tokens < self.max_output_tokens:
            raise LLMPlanningError("Output token limits must be at least 256 and retry_max_output_tokens must not be smaller.")
        if self.max_retries < 0 or self.max_retries > 1:
            raise LLMPlanningError("max_retries must be 0 or 1.")
        if self.max_validation_revisions is not None and (self.max_validation_revisions < 0 or self.max_validation_revisions > 3):
            raise LLMPlanningError("max_validation_revisions must be between 0 and 3.")


@dataclass(frozen=True)
class LLMPlanningResult:
    profile: Mapping[str, Any]
    objective: str
    provider: str
    model: str
    raw_response: str
    proposals: tuple[Mapping[str, Any], ...]
    accepted_plans: tuple[RepresentationPlan, ...]
    rejected_proposals: tuple[Mapping[str, Any], ...]
    assumptions: tuple[str, ...] = ()
    response_source: str = "api"
    validation_outcomes: tuple[Mapping[str, Any], ...] = ()
    planning_status: str = "success"
    stop_reason: str | None = None
    token_usage: Mapping[str, Any] = None  # type: ignore[assignment]
    retry_count: int = 0
    content_block_types: tuple[str, ...] = ()
    response_extraction_status: str | None = None
    response_http_status: int | None = None
    api_retry_count: int = 0
    validation_revision_count: int = 0
    attempts: tuple[Mapping[str, Any], ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "profile": dict(self.profile),
            "objective": self.objective,
            "provider": self.provider,
            "model": self.model,
            "raw_response": self.raw_response,
            "proposals": [dict(item) for item in self.proposals],
            "accepted_plans": [plan.to_dict() for plan in self.accepted_plans],
            "rejected_proposals": [dict(item) for item in self.rejected_proposals],
            "assumptions": list(self.assumptions),
            "response_source": self.response_source,
            "validation_outcomes": [dict(item) for item in self.validation_outcomes],
            "planning_status": self.planning_status,
            "stop_reason": self.stop_reason,
            "token_usage": dict(self.token_usage or {}),
            "retry_count": self.retry_count,
            "content_block_types": list(self.content_block_types),
            "response_extraction_status": self.response_extraction_status,
            "response_http_status": self.response_http_status,
            "api_retry_count": self.api_retry_count,
            "validation_revision_count": self.validation_revision_count,
            "attempts": [dict(item) for item in self.attempts],
        }


class LLMTransportText(str):
    """String-compatible response carrying sanitized provider metadata."""

    def __new__(cls, value: str, *, metadata: Mapping[str, Any] | None = None):
        item = super().__new__(cls, value)
        item.metadata = dict(metadata or {})
        return item


Transport = Callable[[Mapping[str, Any], LLMPlannerConfig], str | Mapping[str, Any]]


SYSTEM_PROMPT = """You are a biomedical multimodal representation-learning planner.
Return only one valid JSON object. Select at most two executable candidates
from the supplied registries. Use concise strings and arrays. Do not repeat
the dataset profile, invent names/code/dependencies, or emit markdown. Include
only the requested plan fields; local validation is authoritative. In an
encoders object, keys are modality roles from encoder_contract (for example
rna and atac, or image and text), and values are exact registered encoder
identifiers. Never use a dataset description, pairing phrase, or modality
relationship as an encoder value."""


PLAN_JSON_SCHEMA: dict[str, Any] = {
    "type": "object",
    "additionalProperties": False,
    "required": ["plans", "assumptions"],
    "properties": {
        "plans": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["strategy", "objective", "encoders", "fusion", "preprocessing", "training_objective", "evaluation_metrics", "downstream_analysis", "rationale"],
                "properties": {
                    "strategy": {"type": "string"},
                    "objective": {"type": "string"},
                    "encoders": {
                        "type": "object",
                        "additionalProperties": False,
                        "properties": {
                            "images": {"type": "string"},
                            "reports": {"type": "string"},
                            "rna": {"type": "string"},
                            "atac": {"type": "string"},
                            "modality": {"type": "string"},
                        },
                    },
                    "fusion": {"type": "string"},
                    "preprocessing": {"type": "array", "items": preprocessing_operation_schema(provider="anthropic")},
                    "training_parameters": {
                        "type": "object",
                        "additionalProperties": False,
                        "properties": {
                            "latent_dim": {"type": "integer"},
                            "hidden_dim": {"type": "integer"},
                            "epochs": {"type": "integer"},
                            "learning_rate": {"type": "number"},
                            "batch_size": {"type": "integer"},
                        },
                    },
                    "training_objective": {"type": "string"},
                    "evaluation_metrics": {"type": "array", "items": {"type": "string"}},
                    "downstream_analysis": {"type": "array", "items": {"type": "string"}},
                    "rationale": {"type": "array", "items": {"type": "string"}},
                    "assumptions": {"type": "array", "items": {"type": "string"}},
                },
            },
        },
        "assumptions": {"type": "array", "items": {"type": "string"}},
    },
}


def _encoder_roles(profile: DatasetProfile) -> tuple[tuple[str, str], ...]:
    """Return stable LLM-facing roles and their local modality names."""
    types = {item.modality_type for item in profile.modalities}
    if types == {"scrna", "scatac"}:
        return (("rna", next(item.name for item in profile.modalities if item.modality_type == "scrna")), ("atac", next(item.name for item in profile.modalities if item.modality_type == "scatac")))
    if types == {"image", "text"}:
        return (("image", next(item.name for item in profile.modalities if item.modality_type == "image")), ("text", next(item.name for item in profile.modalities if item.modality_type == "text")))
    return tuple((item.name, item.name) for item in profile.modalities)


def encoder_schema(profile: DatasetProfile) -> dict[str, Any]:
    """Build a compact, profile-specific encoder contract for the LLM."""
    properties: dict[str, Any] = {}
    required: list[str] = []
    for role, local_name in _encoder_roles(profile):
        modality_type = next(item.modality_type for item in profile.modalities if item.name == local_name)
        allowed = [spec.name for spec in ENCODERS if modality_type in spec.modality_types]
        properties[role] = {"type": "string", "enum": allowed}
        required.append(role)
    return {"type": "object", "additionalProperties": False, "required": required, "properties": properties}


def plan_json_schema(profile: DatasetProfile | None = None) -> dict[str, Any]:
    """Return the response schema, specializing only the encoder contract."""
    schema = json.loads(json.dumps(PLAN_JSON_SCHEMA))
    if profile is not None:
        schema["properties"]["plans"]["items"]["properties"]["encoders"] = encoder_schema(profile)
    return schema


def _canonicalize_encoder_roles(profile: DatasetProfile, raw_encoders: Any) -> dict[str, str]:
    """Map API-facing modality roles to the profile's local modality names."""
    if not isinstance(raw_encoders, Mapping):
        raise ValueError("encoders must be an object keyed by modality role")
    roles = dict(_encoder_roles(profile))
    allowed_keys = set(roles)
    # Existing deterministic and mocked callers may use local names such as
    # ROCO's images/reports; retain that compatibility without accepting new
    # arbitrary keys or inventing an encoder.
    if set(raw_encoders).issubset(set(roles.values())):
        return dict(raw_encoders)
    if set(raw_encoders) != allowed_keys:
        raise ValueError(f"encoders must contain exactly modality roles {sorted(allowed_keys)}")
    return {roles[role]: value for role, value in raw_encoders.items()}


def compact_llm_profile(profile: DatasetProfile, agent_config: AgentConfig | None = None) -> dict[str, Any]:
    """Build a semantic, bounded profile for the language model.

    Full sample IDs, feature names, records, matrices, and modality notes stay
    local. Only aggregate properties relevant to method selection cross the LLM
    boundary.
    """
    types = {item.modality_type for item in profile.modalities}
    if types == {"image", "text"}:
        dataset_type = "paired_image_text"
    elif types == {"scrna", "scatac"}:
        dataset_type = "paired_rna_atac"
    else:
        dataset_type = "multimodal"
    return {
        "dataset_type": dataset_type,
        "n_modalities": profile.n_modalities,
        "modalities": [
            {
                "name": item.name,
                "type": item.modality_type,
                "format": item.data_format,
                "n_samples": item.n_samples,
                "feature_shape": list(item.feature_shape),
                "feature_count": item.feature_names_count,
                "sparse": item.sparse,
                "nonnegative": item.nonnegative,
                "missing_values": item.missing_values,
                "missing_fraction": item.missing_fraction,
                "label_count": item.label_count,
            }
            for item in profile.modalities
        ],
        "pairing": {
            "paired": profile.pairing.paired,
            "pairing_type": profile.pairing.pairing_type,
            "shared_count": profile.pairing.shared_count,
            "coverage": profile.pairing.coverage,
            "has_duplicates": any(profile.pairing.duplicate_ids.values()),
            "unmatched_counts": {name: len(ids) for name, ids in profile.pairing.unmatched_ids.items()},
        },
        "missing_modalities": list(profile.missing_modalities),
        "available_labels": profile.available_labels,
        "total_samples": profile.total_samples,
        "characteristics": list(profile.characteristics),
        "resources": asdict(agent_config) if agent_config is not None else {},
    }


def _resolved_api_key_env(config: LLMPlannerConfig) -> str:
    return config.api_key_env or ("ANTHROPIC_API_KEY" if config.provider == "anthropic" else "OPENAI_API_KEY")


def _sanitize_provider_message(message: Any) -> str:
    text = " ".join(str(message or "").split())
    text = re.sub(r"(?i)(authorization|x-api-key|api[_ -]?key)\s*[:=]\s*(?:bearer\s+)?\S+", r"\1=[REDACTED]", text)
    return text[:500]


def _provider_error_diagnostics(exc: HTTPError) -> dict[str, Any]:
    diagnostics: dict[str, Any] = {"status": "api_error", "http_status": exc.code}
    try:
        body = json.loads(exc.read().decode("utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        body = {}
    if isinstance(body, Mapping):
        error = body.get("error") if isinstance(body.get("error"), Mapping) else {}
        provider_type = str(error.get("type", ""))
        provider_message = _sanitize_provider_message(error.get("message", ""))
        if provider_type:
            diagnostics["provider_error_type"] = provider_type
        if provider_message:
            diagnostics["provider_message"] = provider_message
        lowered = f"{provider_type} {provider_message}".lower()
        if "model" in lowered and any(term in lowered for term in ("invalid", "not found", "unknown", "does not exist")):
            diagnostics["error_category"] = "invalid_model"
        elif any(term in lowered for term in ("schema", "output_config", "structured output", "json_schema")):
            diagnostics["error_category"] = "unsupported_structured_output"
        elif provider_type:
            diagnostics["error_category"] = provider_type
    return diagnostics


def _anthropic_content_block_types(content: Any) -> list[str]:
    """Return only safe, structural information about Anthropic content."""
    if not isinstance(content, list):
        return []
    return [
        str(block.get("type", "unknown")) if isinstance(block, Mapping) else type(block).__name__
        for block in content
    ]


def _extract_anthropic_text(body: Any, *, response_status: int | None = None) -> LLMTransportText:
    """Extract JSON-bearing text from typed Anthropic response blocks.

    Native JSON-schema output is returned as a ``text`` content block. Thinking
    blocks are deliberately ignored, while tool-use and unknown blocks are
    rejected because this request does not enable a tool-based output path.
    This prevents non-JSON model content from being silently interpreted as a
    plan.
    """
    if not isinstance(body, Mapping):
        raise LLMPlanningError(
            "Anthropic API response is not a JSON object.",
            diagnostics={"status": "response_extraction_failure", "response_extraction_status": "invalid_body"},
        )
    content = body.get("content")
    block_types = _anthropic_content_block_types(content)
    base_diagnostics = {
        "status": "response_extraction_failure",
        "response_extraction_status": "failed",
        "content_block_types": block_types,
        "stop_reason": body.get("stop_reason"),
        "usage": body.get("usage", {}),
        "http_status": response_status,
    }
    if not isinstance(content, list) or not content:
        diagnostics = {**base_diagnostics, "response_extraction_status": "empty_content"}
        raise LLMPlanningError(
            f"Anthropic response has no content blocks (stop_reason={body.get('stop_reason')!r}).",
            diagnostics=diagnostics,
        )
    text_blocks: list[str] = []
    skipped_types: list[str] = []
    for block in content:
        if not isinstance(block, Mapping):
            raise LLMPlanningError(
                f"Anthropic response contains a non-object content block; block_types={block_types!r} stop_reason={body.get('stop_reason')!r}.",
                diagnostics=base_diagnostics,
            )
        block_type = str(block.get("type", "unknown"))
        if block_type == "text":
            value = block.get("text")
            if not isinstance(value, str):
                diagnostics = {**base_diagnostics, "response_extraction_status": "text_block_missing_text"}
                raise LLMPlanningError(
                    f"Anthropic text content block does not contain string text; block_types={block_types!r} stop_reason={body.get('stop_reason')!r}.",
                    diagnostics=diagnostics,
                )
            text_blocks.append(value)
        elif block_type in {"thinking", "redacted_thinking"}:
            skipped_types.append(block_type)
        else:
            diagnostics = {**base_diagnostics, "response_extraction_status": "unsupported_content_block"}
            raise LLMPlanningError(
                f"Anthropic response contains unsupported content block type {block_type!r}; block_types={block_types!r} stop_reason={body.get('stop_reason')!r}.",
                diagnostics=diagnostics,
            )
    if not text_blocks:
        diagnostics = {**base_diagnostics, "response_extraction_status": "no_usable_text", "skipped_block_types": skipped_types}
        raise LLMPlanningError(
            f"Anthropic response has no usable text JSON block; block_types={block_types!r} stop_reason={body.get('stop_reason')!r}.",
            diagnostics=diagnostics,
        )
    metadata = {
        "status": "api_success",
        "http_status": response_status,
        "stop_reason": body.get("stop_reason"),
        "usage": body.get("usage", {}),
        "content_block_types": block_types,
        "response_extraction_status": "success",
        "skipped_block_types": skipped_types,
    }
    return LLMTransportText("\n".join(text_blocks), metadata=metadata)


def _http_transport(payload: Mapping[str, Any], config: LLMPlannerConfig) -> str:
    api_key_env = _resolved_api_key_env(config)
    api_key = os.environ.get(api_key_env)
    if not api_key:
        raise LLMPlanningError(f"LLM credentials unavailable: environment variable {api_key_env!r} is not set.", diagnostics={"status": "credential_error"})
    if config.provider == "anthropic":
        request_payload = {
            "model": config.model,
            "max_tokens": int(payload.get("max_output_tokens", config.max_output_tokens)),
            "system": payload["messages"][0]["content"],
            "messages": [{"role": "user", "content": payload["messages"][1]["content"]}],
        }
        if config.use_native_structured_output:
            request_payload["output_config"] = {"format": {"type": "json_schema", "schema": payload.get("native_response_schema", PLAN_JSON_SCHEMA)}}
        endpoint = config.base_url or "https://api.anthropic.com/v1/messages"
        headers = {
            "x-api-key": api_key,
            "anthropic-version": "2023-06-01",
            "Content-Type": "application/json",
        }
    else:
        request_payload = dict(payload)
        endpoint = config.base_url or "https://api.openai.com/v1/chat/completions"
        headers = {"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"}
    request = Request(endpoint, data=json.dumps(request_payload).encode("utf-8"), headers=headers, method="POST")
    try:
        with urlopen(request, timeout=config.timeout_seconds) as response:  # nosec B310: configured HTTPS endpoint
            response_status = getattr(response, "status", None)
            if response_status is None and hasattr(response, "getcode"):
                response_status = response.getcode()
            body = json.loads(response.read().decode("utf-8"))
    except HTTPError as exc:
        diagnostics = _provider_error_diagnostics(exc)
        category = diagnostics.get("error_category") or diagnostics.get("provider_error_type") or "api_error"
        detail = diagnostics.get("provider_message")
        suffix = f" ({category}: {detail})" if detail else f" ({category})"
        raise LLMPlanningError(f"LLM API request failed with HTTP status {exc.code}{suffix}.", diagnostics=diagnostics) from exc
    except (URLError, TimeoutError, OSError, json.JSONDecodeError) as exc:
        raise LLMPlanningError(f"LLM API request failed ({type(exc).__name__}).", diagnostics={"status": "api_error"}) from exc
    try:
        if config.provider == "anthropic":
            return _extract_anthropic_text(body, response_status=response_status)
        text = str(body["choices"][0]["message"]["content"])
        metadata = {"status": "api_success", "http_status": response_status, "stop_reason": body["choices"][0].get("finish_reason"), "usage": body.get("usage", {})}
        return LLMTransportText(text, metadata=metadata)
    except (KeyError, IndexError, TypeError) as exc:
        expected = "content[0].text" if config.provider == "anthropic" else "choices[0].message.content"
        raise LLMPlanningError(f"LLM API response did not contain {expected}.", diagnostics={"status": "api_error"}) from exc


def _parse_json(response: str | Mapping[str, Any]) -> dict[str, Any]:
    if isinstance(response, Mapping):
        parsed = dict(response)
    else:
        text = response.strip()
        if text.startswith("```"):
            text = text.split("\n", 1)[1] if "\n" in text else text
            text = text.rsplit("```", 1)[0].strip()
        try:
            parsed = json.loads(text)
        except json.JSONDecodeError as exc:
            raise LLMPlanningError(f"LLM returned invalid JSON: {exc.msg}") from exc
    if not isinstance(parsed.get("plans"), list):
        raise LLMPlanningError("LLM JSON must contain a 'plans' array.")
    if len(parsed["plans"]) > 2:
        raise LLMPlanningError("LLM JSON must contain at most two plan candidates.")
    return parsed


class LLMPlanner:
    """Provider-backed planner with injectable transport for tests."""

    def __init__(self, config: LLMPlannerConfig | None = None, *, transport: Transport | None = None) -> None:
        self.config = config or LLMPlannerConfig()
        self.transport = transport or _http_transport

    def _payload(self, profile: DatasetProfile, objective_text: str, feasible_strategies: Sequence[str], agent_config: AgentConfig, *, retry: bool = False, max_output_tokens: int | None = None, validation_feedback: Sequence[Mapping[str, Any]] = ()) -> dict[str, Any]:
        modality_types = {item.modality_type for item in profile.modalities}
        registered_encoders = [encoder(name) for name in ("image_resnet_frozen", "text_biomedical_frozen", "scrna_lsi", "scatac_lsi", "generic_tabular")]
        registered_objectives = [objective(name) for name in ("retrieval", "clustering", "joint_embedding", "cross_modal_prediction", "feature_extraction", "classification", "exploratory")]
        feasible = {
            "strategies": [name for name in feasible_strategies if strategy(name) is not None],
            "encoders": [spec.name for spec in registered_encoders if spec is not None and set(spec.modality_types) & modality_types],
            "fusions": [name for name in ("projection_heads", "shared_space", "late_concat") if (spec := fusion(name)) is not None and spec.min_modalities <= len(profile.modalities) and (spec.max_modalities is None or len(profile.modalities) <= spec.max_modalities)],
            "objectives": [spec.name for spec in registered_objectives if spec is not None and (not spec.required_pairing or profile.pairing.paired) and (not spec.requires_labels or profile.available_labels)],
        }
        role_contract = [
            {
                "role": role,
                "local_modality": local_name,
                "modality_type": next(item.modality_type for item in profile.modalities if item.name == local_name),
                "allowed_encoder_identifiers": [spec.name for spec in ENCODERS if next(item.modality_type for item in profile.modalities if item.name == local_name) in spec.modality_types],
            }
            for role, local_name in _encoder_roles(profile)
        ]
        response_schema = plan_json_schema(profile)
        user = {
            "dataset_profile": compact_llm_profile(profile, agent_config),
            "user_objective": objective_text,
            "feasible_methods": feasible,
            "resources": asdict(agent_config),
            "preprocessing_capabilities": preprocessing_capability_catalog(profile),
            "encoder_contract": role_contract,
            "required_response_schema": response_schema,
            "response_constraints": {"max_plans": 2, "concise_rationale_items": 3, "do_not_repeat_profile": True},
        }
        if retry:
            user["retry_instruction"] = "Previous output was incomplete or invalid. Return a smaller valid JSON object with one concise executable plan if necessary."
        if validation_feedback:
            user["validation_feedback"] = list(validation_feedback)
        payload = {"model": self.config.model, "temperature": 0, "max_output_tokens": max_output_tokens or self.config.max_output_tokens, "response_format": {"type": "json_object"}, "native_response_schema": response_schema, "messages": [{"role": "system", "content": SYSTEM_PROMPT}, {"role": "user", "content": json.dumps(user, sort_keys=True)}]}
        return payload

    def _validate_proposals(self, profile: DatasetProfile, objective_text: str, parsed: Mapping[str, Any], feasible_strategies: Sequence[str], agent_config: AgentConfig, *, attempt: int) -> tuple[list[RepresentationPlan], list[Mapping[str, Any]], list[Mapping[str, Any]]]:
        accepted: list[RepresentationPlan] = []
        rejected: list[Mapping[str, Any]] = []
        outcomes: list[Mapping[str, Any]] = []
        for index, proposal in enumerate(parsed["plans"]):
            prefix = {"index": index, "attempt": attempt}
            if not isinstance(proposal, Mapping):
                rejected.append({**prefix, "reason": "proposal is not an object"})
                outcomes.append({**prefix, "valid": False, "reason": "proposal is not an object"})
                continue
            proposal = dict(proposal)
            name = str(proposal.get("strategy", ""))
            reason = ""
            executable_proposal = dict(proposal)
            preprocessing = proposal.get("preprocessing", [])
            if name not in feasible_strategies:
                reason = "strategy is not an executable candidate supplied by the workflow"
            else:
                try:
                    preprocessing_steps = normalize_preprocessing_steps(profile, preprocessing, allow_legacy_identifiers=True)
                except ValueError as exc:
                    reason = str(exc)
            if not reason:
                try:
                    executable_proposal["encoders"] = _canonicalize_encoder_roles(profile, proposal.get("encoders"))
                except ValueError as exc:
                    reason = str(exc)
            parameters = proposal.get("training_parameters", {})
            if not reason and not isinstance(parameters, Mapping):
                reason = "training_parameters must be an object"
            parameter_errors: list[str] = []
            integer_limits = {"latent_dim": (2, 512), "hidden_dim": (4, 2048), "epochs": (1, 100), "batch_size": (1, 4096)}
            if not reason and isinstance(parameters, Mapping):
                for key, (lower, upper) in integer_limits.items():
                    if key in parameters and (not isinstance(parameters[key], int) or isinstance(parameters[key], bool) or not lower <= parameters[key] <= upper):
                        parameter_errors.append(f"{key} must be an integer in [{lower}, {upper}]")
                if "learning_rate" in parameters and (not isinstance(parameters["learning_rate"], (int, float)) or isinstance(parameters["learning_rate"], bool) or not 0.0 < float(parameters["learning_rate"]) <= 1.0):
                    parameter_errors.append("learning_rate must be in (0, 1]")
                if parameter_errors:
                    reason = "; ".join(parameter_errors)
            plan = None
            if not reason:
                try:
                    plan = plan_representation(profile, objective_text, config=agent_config, proposal=lambda _context, item=executable_proposal: item)
                    plan = replace(plan, preprocessing=preprocessing_steps)
                    validation = validate_plan(profile, plan, memory_gb=agent_config.memory_gb, compute=agent_config.compute)
                    if not validation.valid:
                        reason = "; ".join(issue.message for issue in validation.issues)
                except (KeyError, TypeError, ValueError) as exc:
                    reason = f"proposal construction failed: {exc}"
            if reason or plan is None:
                rejected.append({**prefix, "proposal": proposal, "reason": reason})
                outcomes.append({**prefix, "valid": False, "reason": reason})
                continue
            llm_rationale = tuple(str(item) for item in proposal.get("rationale", []) if isinstance(item, str))
            if llm_rationale:
                plan = replace(plan, rationale=plan.rationale + ("LLM proposal rationale:",) + llm_rationale)
            accepted.append(plan)
            outcomes.append({**prefix, "valid": True, "reason": "accepted by registry, canonical preprocessing, and plan validation"})
        return accepted, rejected, outcomes

    def plan(self, profile: DatasetProfile, objective_text: str, feasible_strategies: Sequence[str], *, agent_config: AgentConfig | None = None) -> LLMPlanningResult:
        agent_config = agent_config or AgentConfig()
        raw_text = ""
        response_metadata: dict[str, Any] = {}
        retry_count = 0
        last_error: LLMPlanningError | None = None
        all_proposals: list[Mapping[str, Any]] = []
        all_rejected: list[Mapping[str, Any]] = []
        all_outcomes: list[Mapping[str, Any]] = []
        accepted: list[RepresentationPlan] = []
        assumptions: tuple[str, ...] = ()
        validation_feedback: list[Mapping[str, Any]] = []
        api_retry_count = 0
        validation_revision_count = 0
        attempts: list[Mapping[str, Any]] = []
        max_validation_revisions = self.config.max_validation_revisions if self.config.max_validation_revisions is not None else agent_config.max_revisions
        attempt = 0
        while True:
            retry_count = attempt
            payload = self._payload(profile, objective_text, feasible_strategies, agent_config, retry=attempt > 0, max_output_tokens=self.config.retry_max_output_tokens if attempt > 0 else self.config.max_output_tokens, validation_feedback=validation_feedback)
            try:
                raw = self.transport(payload, self.config)
                raw_text = json.dumps(raw, sort_keys=True) if isinstance(raw, Mapping) else str(raw)
                response_metadata = dict(getattr(raw, "metadata", {}) or {})
                parsed = _parse_json(raw)
                proposals = [dict(item) for item in parsed["plans"] if isinstance(item, Mapping)]
                all_proposals.extend({**item, "_attempt": attempt} for item in proposals)
                assumptions = tuple(str(item) for item in parsed.get("assumptions", []))
                accepted, rejected, outcomes = self._validate_proposals(profile, objective_text, parsed, feasible_strategies, agent_config, attempt=attempt)
                all_rejected.extend(rejected)
                all_outcomes.extend(outcomes)
                if accepted:
                    attempts.append({"attempt": attempt, "status": "accepted" if accepted else "local_validation_failure", "response_status": response_metadata.get("status", "unknown")})
                    break
                if validation_revision_count < max_validation_revisions:
                    validation_revision_count += 1
                    attempts.append({"attempt": attempt, "status": "local_validation_failure", "retry_kind": "validation_revision", "response_status": response_metadata.get("status", "unknown")})
                    validation_feedback = [{"proposal_index": item.get("index"), "strategy": item.get("proposal", {}).get("strategy") if isinstance(item.get("proposal"), Mapping) else None, "reason": item.get("reason", ""), "supported_preprocessing": preprocessing_capability_catalog(profile)} for item in rejected]
                    attempt += 1
                    continue
                attempts.append({"attempt": attempt, "status": "local_validation_failure", "retry_kind": "terminal", "response_status": response_metadata.get("status", "unknown")})
                break
            except LLMPlanningError as exc:
                last_error = exc
                if not exc.diagnostics:
                    response_metadata["status"] = "json_parse_failure"
                response_metadata.update(exc.diagnostics)
                retryable = response_metadata.get("status") == "json_parse_failure"
                if not retryable or api_retry_count >= self.config.max_retries:
                    attempts.append({"attempt": attempt, "status": response_metadata.get("status", "json_parse_failure"), "retry_kind": "terminal"})
                    diagnostics = {
                        "status": response_metadata.get("status", "json_parse_failure"),
                        "provider": self.config.provider,
                        "model": self.config.model,
                        "stop_reason": response_metadata.get("stop_reason"),
                        "usage": response_metadata.get("usage", {}),
                        "retry_count": retry_count,
                        "api_retry_count": api_retry_count,
                        "validation_revision_count": validation_revision_count,
                        "attempts": attempts,
                    }
                    for key in ("http_status", "content_block_types", "response_extraction_status", "skipped_block_types"):
                        if key in response_metadata:
                            diagnostics[key] = response_metadata[key]
                    raise LLMPlanningError(f"LLM planning failed after {retry_count + 1} attempt(s): {str(exc)}", diagnostics=diagnostics) from exc
                api_retry_count += 1
                attempts.append({"attempt": attempt, "status": "json_parse_failure", "retry_kind": "api_retry"})
                attempt += 1
        if last_error is not None and not all_proposals:
            raise last_error
        unique: dict[str, RepresentationPlan] = {plan.candidate_id: plan for plan in accepted}
        source = "api" if self.transport is _http_transport else "injected_transport"
        planning_status = "local_validation_failure" if not accepted else "success"
        return LLMPlanningResult(
            compact_llm_profile(profile, agent_config),
            objective_text,
            self.config.provider,
            self.config.model,
            raw_text[:12000],
            tuple(all_proposals),
            tuple(unique.values()),
            tuple(all_rejected),
            assumptions,
            source,
            tuple(all_outcomes),
            planning_status,
            response_metadata.get("stop_reason"),
            response_metadata.get("usage", {}),
            retry_count,
            tuple(str(item) for item in response_metadata.get("content_block_types", ())),
            response_metadata.get("response_extraction_status"),
            response_metadata.get("http_status"),
            api_retry_count,
            validation_revision_count,
            tuple(attempts),
        )


def write_planning_trace(result: LLMPlanningResult, output_dir: str | Path) -> Path:
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    path = output / "llm_planning_trace.json"
    path.write_text(json.dumps(result.to_dict(), indent=2, default=str, sort_keys=True) + "\n")
    return path


def write_planning_diagnostic(error: LLMPlanningError, output_dir: str | Path, *, provider: str, model: str, response_source: str = "api") -> Path:
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    diagnostics = {
        "status": "failure",
        "provider": provider,
        "model": model,
        "response_source": response_source,
        "error_type": type(error).__name__,
        "error": str(error),
        "diagnostics": dict(error.diagnostics),
    }
    path = output / "llm_planning_diagnostic.json"
    path.write_text(json.dumps(diagnostics, indent=2, sort_keys=True) + "\n")
    return path
