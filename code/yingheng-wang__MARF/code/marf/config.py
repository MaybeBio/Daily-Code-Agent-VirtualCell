"""Structured configuration dataclasses and YAML preset resolution for MARF."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional
import copy
import yaml


ENCODER_DIMS: Dict[str, int] = {
    "uni_v1_official": 1024,
    "resnet50_trunc": 1024,
    "gigapath": 1536,
    "ciga": 512,
}

ALL_COHORTS: List[str] = [
    "LUNG",
    "HCC",
    "COAD",
    "SKCM",
    "PAAD",
    "READ",
    "LYMPH_IDC",
    "IDC",
    "PRAD",
    "CCRCC",
]

CORE6_COHORTS: List[str] = ["LUNG", "HCC", "COAD", "SKCM", "PAAD", "READ"]


@dataclass
class ModelConfig:
    feature_dim: int = 1024
    num_genes: int = 50
    hidden_dim: int = 128
    num_layers: int = 4
    num_heads: int = 4
    num_neighbors: int = 16
    num_rbf: int = 16
    state_edge_dim: int = 32
    num_niches: int = 16
    use_niche_bridge: bool = True
    neighbor_only_state: bool = True
    dropout: float = 0.2
    attn_dropout: float = 0.2
    mlp_ratio: float = 2.5


@dataclass
class FlowConfig:
    # Supported flow modes: "conditional_bridge" (MARF E2), "direct" (ZINB/Gaussian prior), "residual"
    mode: str = "conditional_bridge"
    prediction_target: str = "x1"  # "x1" or "v"
    time_schedule: str = "uniform"  # "uniform" or "logit_normal"
    sigma_mode: str = "ema"  # "ema" or "fixed"
    sigma_scale: float = 0.3
    fixed_sigma: float = 0.5
    anchor_arch: str = "mlp"  # "mlp" or "linear"
    anchor_hidden_dim: int = 256
    anchor_dropout: float = 0.25
    detach_anchor: bool = True
    # Direct-mode prior parameters (used when mode == "direct")
    prior_kind: str = "zinb"  # "zinb" or "gaussian"
    zinb_total_count: float = 1.0
    zinb_logits: float = 0.1
    zinb_zi_logits: float = 0.0
    # Inference / ODE integration defaults
    sample_steps: int = 5
    eval_solver: str = "euler"  # "euler" or "heun"
    eval_samples: int = 1


@dataclass
class LossConfig:
    anchor_weight: float = 1.0
    anchor_pcc_weight: float = 0.2
    pcc_weight: float = 0.2
    spatial_grad_weight: float = 0.1


@dataclass
class DataConfig:
    source_root: str = "data/hest"
    embed_root: str = "data/embeddings"
    encoder: str = "uni_v1_official"
    gene_panel: str = "var_50genes.json"
    normalize: str = "log1p"
    crop_distribution: str = "uniform"
    crops_per_slide: int = 10
    num_workers: int = 2


@dataclass
class TrainConfig:
    seed: int = 1
    device: str = "cuda:0"
    epochs: int = 100
    patience: int = 20
    batch_size: int = 2
    lr: float = 5e-4
    weight_decay: float = 1e-4
    clip_grad_norm: float = 1.0
    use_cosine_lr: bool = False
    eval_interval: int = 1
    final_eval_samples: int = 5
    output_dir: str = "runs"
    run_name: str = "marf_full"
    resume_dir: Optional[str] = None


@dataclass
class ExperimentConfig:
    preset: str = "marf_full"
    cohorts: List[str] = field(default_factory=lambda: ["LUNG"])
    model: ModelConfig = field(default_factory=ModelConfig)
    flow: FlowConfig = field(default_factory=FlowConfig)
    loss: LossConfig = field(default_factory=LossConfig)
    data: DataConfig = field(default_factory=DataConfig)
    train: TrainConfig = field(default_factory=TrainConfig)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, payload: Dict[str, Any]) -> "ExperimentConfig":
        return cls(
            preset=payload.get("preset", "custom"),
            cohorts=list(payload.get("cohorts", ["LUNG"])),
            model=ModelConfig(**payload.get("model", {})),
            flow=FlowConfig(**payload.get("flow", {})),
            loss=LossConfig(**payload.get("loss", {})),
            data=DataConfig(**payload.get("data", {})),
            train=TrainConfig(**payload.get("train", {})),
        )


def _deep_merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    merged = copy.deepcopy(base)
    for key, val in override.items():
        if isinstance(val, dict) and isinstance(merged.get(key), dict):
            merged[key] = _deep_merge(merged[key], val)
        else:
            merged[key] = copy.deepcopy(val)
    return merged


def _resolve_preset_dict(presets: Dict[str, Any], name: str) -> Dict[str, Any]:
    if name not in presets:
        available = ", ".join(sorted(presets.keys()))
        raise KeyError(f"Unknown preset '{name}'. Available presets: {available}")
    entry = copy.deepcopy(presets[name])
    parent = entry.pop("inherits", None)
    entry.pop("description", None)
    if parent is None:
        return entry
    parent_cfg = _resolve_preset_dict(presets, parent)
    return _deep_merge(parent_cfg, entry)


def default_presets_path() -> Path:
    return Path(__file__).resolve().parent.parent / "configs" / "presets.yaml"


def list_presets(presets_path: Optional[Path] = None) -> Dict[str, str]:
    path = Path(presets_path) if presets_path is not None else default_presets_path()
    with open(path, "r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)
    presets = raw.get("presets", {})
    return {k: v.get("description", "") for k, v in presets.items()}


def load_preset(
    name: str = "marf_full",
    presets_path: Optional[Path] = None,
    overrides: Optional[Dict[str, Any]] = None,
) -> ExperimentConfig:
    path = Path(presets_path) if presets_path is not None else default_presets_path()
    with open(path, "r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)
    resolved = _resolve_preset_dict(raw.get("presets", {}), name)
    base_dict = ExperimentConfig(preset=name).to_dict()
    merged = _deep_merge(base_dict, resolved)
    if overrides:
        merged = _deep_merge(merged, overrides)
    merged["preset"] = name
    cfg = ExperimentConfig.from_dict(merged)
    if cfg.data.encoder in ENCODER_DIMS:
        cfg.model.feature_dim = ENCODER_DIMS[cfg.data.encoder]
    return cfg
