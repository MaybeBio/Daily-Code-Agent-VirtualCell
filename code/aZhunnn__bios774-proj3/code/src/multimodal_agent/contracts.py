"""Typed, JSON-serializable contracts shared by the Project 3 agent."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Mapping


def _json(value: Any) -> Any:
    if hasattr(value, "to_dict"):
        return value.to_dict()
    if isinstance(value, tuple):
        return [_json(item) for item in value]
    if isinstance(value, list):
        return [_json(item) for item in value]
    if isinstance(value, dict):
        return {str(key): _json(item) for key, item in value.items()}
    return value


@dataclass(frozen=True)
class AgentConfig:
    seed: int = 2026
    max_candidates: int = 2
    max_revisions: int = 1
    compute: str = "cpu"
    memory_gb: float = 8.0
    allow_network: bool = False
    llm_enabled: bool = False

    def __post_init__(self) -> None:
        if self.max_candidates < 1 or self.max_revisions < 0:
            raise ValueError("Candidate and revision budgets must be non-negative; candidates >= 1.")
        if self.memory_gb <= 0:
            raise ValueError("memory_gb must be positive.")


@dataclass(frozen=True)
class ModalityProfile:
    name: str
    modality_type: str
    data_format: str
    n_samples: int
    feature_shape: tuple[int, ...] = ()
    sample_ids: tuple[str, ...] = ()
    missing_values: int = 0
    missing_fraction: float = 0.0
    labels: tuple[str, ...] = ()
    label_count: int = 0
    sparse: bool = False
    nonnegative: bool | None = None
    feature_names_count: int | None = None
    notes: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return _json(asdict(self))


@dataclass(frozen=True)
class PairingReport:
    paired: bool
    pairing_type: str
    shared_count: int
    coverage: float
    duplicate_ids: dict[str, tuple[str, ...]] = field(default_factory=dict)
    unmatched_ids: dict[str, tuple[str, ...]] = field(default_factory=dict)
    sample_id_source: str = ""
    notes: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return _json(asdict(self))


@dataclass(frozen=True)
class DatasetProfile:
    modalities: tuple[ModalityProfile, ...]
    pairing: PairingReport
    missing_modalities: tuple[str, ...] = ()
    objective_hint: str = ""
    characteristics: tuple[str, ...] = ()
    available_labels: bool = False
    n_modalities: int = 0
    total_samples: int = 0

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["modalities"] = [item.to_dict() for item in self.modalities]
        payload["pairing"] = self.pairing.to_dict()
        return _json(payload)


@dataclass(frozen=True)
class PreprocessingStep:
    modality: str
    operation: str
    parameters: Mapping[str, Any] = field(default_factory=dict)
    rationale: str = ""

    def to_dict(self) -> dict[str, Any]:
        return _json(asdict(self))


@dataclass(frozen=True)
class RepresentationPlan:
    strategy: str
    encoders: dict[str, str]
    fusion: str
    objective: str
    preprocessing: tuple[PreprocessingStep, ...]
    evaluation_metrics: tuple[str, ...]
    downstream_analysis: tuple[str, ...]
    computational_requirements: tuple[str, ...]
    rationale: tuple[str, ...]
    candidate_id: str = ""
    supported: bool = True
    warnings: tuple[str, ...] = ()
    training_parameters: Mapping[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["preprocessing"] = [step.to_dict() for step in self.preprocessing]
        return _json(payload)


@dataclass(frozen=True)
class ValidationIssue:
    code: str
    message: str
    severity: str = "error"

    def to_dict(self) -> dict[str, Any]:
        return _json(asdict(self))


@dataclass(frozen=True)
class ValidationResult:
    valid: bool
    issues: tuple[ValidationIssue, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {"valid": self.valid, "issues": [item.to_dict() for item in self.issues]}


@dataclass(frozen=True)
class FeedbackDecision:
    action: str
    reason: str
    revision_index: int
    retry_remaining: int
    suggested_changes: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return _json(asdict(self))


@dataclass
class DatasetBundle:
    """Input contract. Values may be metadata-only; training loaders are future work."""

    modalities: dict[str, dict[str, Any]]
    objective: str = ""
    labels: dict[str, Any] | None = None
    expected_modalities: tuple[str, ...] = ()

    @classmethod
    def from_mapping(cls, value: Mapping[str, Any], objective: str = "") -> "DatasetBundle":
        raw = value.get("modalities", value)
        if not isinstance(raw, Mapping) or not raw:
            raise ValueError("Dataset must contain a non-empty 'modalities' mapping.")
        modalities = {str(name): dict(spec) for name, spec in raw.items()}
        expected = tuple(str(item) for item in value.get("expected_modalities", ()))
        return cls(modalities=modalities, objective=objective or str(value.get("objective", "")), labels=value.get("labels"), expected_modalities=expected)
