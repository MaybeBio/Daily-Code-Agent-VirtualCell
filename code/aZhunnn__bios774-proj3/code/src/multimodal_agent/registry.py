"""Allow-listed encoder, strategy, fusion, objective, and metric registry."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable


@dataclass(frozen=True)
class EncoderSpec:
    name: str
    modality_types: tuple[str, ...]
    input_formats: tuple[str, ...]
    min_memory_gb: float = 1.0
    pretrained: bool = False
    implemented: bool = False


@dataclass(frozen=True)
class StrategySpec:
    name: str
    required_modalities: tuple[str, ...]
    requires_pairing: bool
    supports_labels: bool
    objectives: tuple[str, ...]
    fusion_options: tuple[str, ...]
    max_samples_cpu: int | None = None
    min_memory_gb: float = 1.0
    implemented: bool = False


@dataclass(frozen=True)
class ObjectiveSpec:
    name: str
    required_pairing: bool = False
    requires_labels: bool = False
    strategies: tuple[str, ...] = ()


@dataclass(frozen=True)
class FusionSpec:
    name: str
    min_modalities: int
    max_modalities: int | None
    modalities: tuple[str, ...]


ENCODERS = (
    EncoderSpec("image_resnet_frozen", ("image",), ("directory", "image_folder", "metadata"), pretrained=True),
    EncoderSpec("text_biomedical_frozen", ("text",), ("jsonl", "csv", "metadata"), pretrained=True),
    EncoderSpec("scrna_lsi", ("scrna",), ("mtx", "h5ad", "metadata"), min_memory_gb=2.0, implemented=True),
    EncoderSpec("scatac_lsi", ("scatac",), ("mtx", "h5ad", "metadata"), min_memory_gb=2.0, implemented=True),
    EncoderSpec("generic_tabular", ("scrna", "scatac", "image", "text"), ("metadata",), implemented=True),
)

STRATEGIES = (
    StrategySpec("clip_contrastive", ("image", "text"), True, False, ("retrieval", "joint_embedding", "cross_modal_prediction"), ("projection_heads", "shared_space"), max_samples_cpu=100_000, min_memory_gb=4.0),
    StrategySpec("paired_omics_contrastive", ("scrna", "scatac"), True, False, ("joint_embedding", "clustering", "cross_modal_prediction"), ("projection_heads", "shared_space"), max_samples_cpu=50_000, min_memory_gb=4.0, implemented=True),
    StrategySpec("multimodal_autoencoder", ("scrna", "scatac"), True, False, ("joint_embedding", "clustering", "cross_modal_prediction"), ("shared_space",), max_samples_cpu=50_000, min_memory_gb=2.0, implemented=True),
    StrategySpec("self_supervised_joint", (), False, False, ("joint_embedding", "clustering", "exploratory"), ("late_concat", "shared_space"), min_memory_gb=2.0),
    StrategySpec("supervised_joint", (), False, True, ("classification", "joint_embedding"), ("late_concat", "shared_space"), min_memory_gb=2.0),
    StrategySpec("pretrained_feature_extraction", (), False, False, ("retrieval", "classification", "clustering", "joint_embedding", "exploratory", "feature_extraction"), ("late_concat", "shared_space"), min_memory_gb=1.0),
    StrategySpec("multimodal_fusion", (), False, False, ("retrieval", "joint_embedding", "clustering", "classification", "exploratory"), ("late_concat", "shared_space"), min_memory_gb=2.0, implemented=True),
)

OBJECTIVES = (
    ObjectiveSpec("retrieval", strategies=("clip_contrastive", "pretrained_feature_extraction")),
    ObjectiveSpec("joint_embedding", strategies=("clip_contrastive", "paired_omics_contrastive", "multimodal_autoencoder", "self_supervised_joint", "supervised_joint", "pretrained_feature_extraction", "multimodal_fusion")),
    ObjectiveSpec("classification", requires_labels=True, strategies=("supervised_joint", "pretrained_feature_extraction", "multimodal_fusion")),
    ObjectiveSpec("clustering", strategies=("paired_omics_contrastive", "multimodal_autoencoder", "self_supervised_joint", "pretrained_feature_extraction", "multimodal_fusion")),
    ObjectiveSpec("cross_modal_prediction", required_pairing=True, strategies=("clip_contrastive", "paired_omics_contrastive", "multimodal_autoencoder")),
    ObjectiveSpec("exploratory", strategies=("self_supervised_joint", "pretrained_feature_extraction", "multimodal_fusion")),
    ObjectiveSpec("feature_extraction", strategies=("pretrained_feature_extraction",)),
)

FUSIONS = (
    FusionSpec("projection_heads", 2, 2, ("image", "text", "scrna", "scatac")),
    FusionSpec("shared_space", 2, None, ("image", "text", "scrna", "scatac")),
    FusionSpec("late_concat", 2, None, ("image", "text", "scrna", "scatac")),
)


def by_name(items: Iterable[object], name: str) -> object | None:
    return next((item for item in items if getattr(item, "name", None) == name), None)


def encoder(name: str) -> EncoderSpec | None:
    return by_name(ENCODERS, name)  # type: ignore[return-value]


def strategy(name: str) -> StrategySpec | None:
    return by_name(STRATEGIES, name)  # type: ignore[return-value]


def objective(name: str) -> ObjectiveSpec | None:
    return by_name(OBJECTIVES, name)  # type: ignore[return-value]


def fusion(name: str) -> FusionSpec | None:
    return by_name(FUSIONS, name)  # type: ignore[return-value]
