"""GLM-5.3-Flash with a trainable scientific projector; the base model stays frozen."""

import json
from pathlib import Path
from typing import Annotated, Any

from pydantic import BaseModel, ConfigDict, Field
import torch
import torch.distributed as dist
from xtuner.v1.data_proto import SequenceContext
from xtuner.v1.engine.train_engine import HFCheckpointLoader
from xtuner.v1.model.compose.glm53 import Glm53BaseConfig
from xtuner.v1.model.compose.glm53.modeling_glm53 import Glm53ForConditionalGeneration
from xtuner.v1.utils import log_rank0

from evalkit.glm_prompt_embeds import file_sha256
from trainkit.xtuner_ext import XTUNER_REVISION, projector
from trainkit.xtuner_ext.data import PAYLOAD_MODALITY
from trainkit.xtuner_ext.frozen_fp8 import FrozenExperts, bf16_frozen_weights, replace_experts

INIT_ALIASES = {"released": "released", "warm-start": "released", "random": "random"}


def resolve_init_mode(mode: str) -> str:
    """Normalize projector init modes, treating `warm-start` as an alias of `released`."""
    if mode not in INIT_ALIASES:
        raise ValueError(f"projector init must be 'released', 'warm-start', or 'random', got {mode!r}")
    return INIT_ALIASES[mode]


class SciProjectorSettings(BaseModel):
    model_config = ConfigDict(title="Scientific projector settings", extra="forbid")
    spec: Annotated[dict[str, Any], Field(description="`projector` block of the released config.json")]
    output_dim: int
    weights: Path
    weights_sha256: str | None = None
    random_init: Annotated[bool, Field(description="initialize the projector afresh instead of loading")] = False
    seed: int | None = None
    train_core: bool = False
    train_side_only: bool = False
    initialized_from: dict[str, Any] = {}
    provenance: Annotated[dict[str, Any], Field(description="run identity written into the export")] = {}
    export: Annotated[dict[str, Any], Field(description="config.json written next to the export")]


class SciGlm53Config(Glm53BaseConfig):
    model_config = ConfigDict(title="GLM-5.3-Flash with a scientific projector", extra="forbid")
    sci_projector: SciProjectorSettings
    fp8_expert_checkpoint: Path | None = None

    def build(self) -> "SciGlm53":
        if not (self.freeze_vision and self.freeze_projector and self.freeze_language):
            raise ValueError("scientific-projector SFT freezes the whole GLM base")
        if self.only_llm_forward:
            raise ValueError("only_llm_forward rewrites the freeze flags; this config sets them explicitly")
        if self.fp8_expert_checkpoint is not None and (
            not dist.is_initialized() or dist.get_world_size() != 8 or self.text_config.ep_size != 8
            or self.text_config.expert_tp_size != 1 or self.text_config.float8_cfg is not None
            or not self.dcp_ignore_frozen_params
        ):
            raise ValueError("frozen FP8 experts require one EP8 group, BF16 compute config and frozen-weight reload")
        return SciGlm53(self)

    @classmethod
    def from_hf(cls, hf_path: str | Path, sci_projector: SciProjectorSettings | None = None) -> "SciGlm53Config":
        base = Glm53BaseConfig.from_hf(hf_path)
        if sci_projector is None:
            raise ValueError("the scientific projector settings are required")
        fields = {name: getattr(base, name) for name in type(base).model_fields}
        return cls(
            **{
                **fields,
                "freeze_vision": True,
                "freeze_projector": True,
                "freeze_language": True,
                "sci_projector": sci_projector,
            }
        )


class SciGlm53(Glm53ForConditionalGeneration):
    config: SciGlm53Config

    def __init__(self, config: SciGlm53Config) -> None:
        super().__init__(config)
        settings = config.sci_projector
        self.sci_projector = projector.build(
            settings.spec,
            settings.output_dim,
            train_core=settings.train_core,
            train_side_only=settings.train_side_only,
        )
        # Declared relative to the module; PrecisionPolicy keeps parameters FP32 and world-replicated.
        self.sci_projector.fp32_param_names = tuple(
            name for name, _ in self.sci_projector.named_parameters()
        )
        self._frozen_experts: list[FrozenExperts] = []
        if config.fp8_expert_checkpoint is not None:
            lm = self.language_model
            self._frozen_experts = replace_experts(lm, lm.to_hf_key_list)
            if not self._frozen_experts:
                raise ValueError("the GLM checkpoint has no routed experts")
            bf16_frozen_weights(self)

    def fully_shard(self, fsdp_config: Any) -> Any:
        """Shard natively, then re-assert the base freeze and projector trainability policy."""
        sharded = super().fully_shard(fsdp_config)
        for module in (self.language_model, self.vision_tower, self.multi_modal_projector):
            module.requires_grad_(False)
        settings = self.config.sci_projector
        projector.apply_train_policy(
            self.sci_projector,
            settings.spec,
            train_core=settings.train_core,
            train_side_only=settings.train_side_only,
        )
        trainable = sum(parameter.numel() for _, parameter in self.trainable_parameters())
        expected = projector.parameter_count(self.sci_projector, trainable_only=True)
        if trainable != expected:
            raise ValueError(
                f"{trainable} trainable parameters after sharding, expected {expected} "
                "(the scientific projector policy alone)"
            )
        log_rank0.info(f"Trainable parameters after sharding: {trainable} (projector only)")
        return sharded

    def _payload(self, seq_ctx: SequenceContext, device: torch.device) -> torch.Tensor | None:
        features = seq_ctx.pixel_values
        if features is None:
            return None
        counts = [count for sample in (seq_ctx.num_img_tokens or []) for count in sample]
        if sum(counts) != features.shape[0]:
            raise ValueError(f"{features.shape[0]} payload rows but per-object counts sum to {sum(counts)}")
        positions = torch.cat([torch.arange(count, dtype=torch.long) for count in counts]).to(device)
        feature_dim = self.sci_projector.feature_dim
        num_discrete = len(self.sci_projector.discrete)
        side_dim = self.sci_projector.side_dim
        expected_cols = feature_dim + num_discrete + side_dim
        if features.shape[-1] != expected_cols:
            raise ValueError(f"payload columns {features.shape[-1]} != expected {expected_cols}")

        if num_discrete == 0 and side_dim == 0:
            values = features.to(device=device, dtype=torch.float32)
            discrete, side = None, None
        else:
            packed = features.to(device=device, dtype=torch.float32)
            values = packed[:, :feature_dim]
            offset = feature_dim
            discrete = packed[:, offset : offset + num_discrete].long() if num_discrete else None
            offset += num_discrete
            side = packed[:, offset : offset + side_dim] if side_dim else None

        extra: dict[str, Any] = {}
        if self.sci_projector.needs_side:
            extra["side"] = side
        if self.sci_projector.needs_counts:
            extra["counts"] = torch.tensor(counts, dtype=torch.long, device=device)
        return self.sci_projector(values, positions, discrete, **extra)

    def _write_payload(
        self,
        inputs_embeds: torch.Tensor,
        seq_ctx: SequenceContext,
        payload: torch.Tensor,
    ) -> torch.Tensor:
        """Write the pack's payload vectors over their placeholder positions, as the native splice does."""
        modality = seq_ctx.mm_token_type_ids
        if modality is None:
            raise ValueError("a scientific pack must carry mm_token_type_ids")
        if modality.shape != inputs_embeds.shape[:-1]:
            raise ValueError(
                f"modality shape {tuple(modality.shape)} != token shape "
                f"{tuple(inputs_embeds.shape[:-1])}; the pack lost payload alignment"
            )
        mesh = seq_ctx.sequence_parallel_mesh
        start = 0
        if mesh is not None and mesh.size() > 1:
            shards = [torch.empty_like(modality) for _ in range(mesh.size())]
            dist.all_gather(shards, modality.contiguous(), group=mesh.get_group())
            start = int(sum((shard == PAYLOAD_MODALITY).sum() for shard in shards[: mesh.get_local_rank()]))
            total = int(sum((shard == PAYLOAD_MODALITY).sum() for shard in shards))
        else:
            total = int((modality == PAYLOAD_MODALITY).sum())
        if total != payload.shape[0]:
            raise ValueError(f"pack has {total} payload placeholders but {payload.shape[0]} projected rows")
        mask = modality == PAYLOAD_MODALITY
        local = int(mask.sum())
        rows = payload[start : start + local].to(inputs_embeds.dtype)
        inputs_embeds[mask] = inputs_embeds[mask] * 0.0 + rows
        return inputs_embeds

    def _prepare_llm_inputs(self, seq_ctx: SequenceContext) -> torch.Tensor:
        input_ids = seq_ctx.input_ids
        assert input_ids is not None
        inputs_embeds = self.language_model.embed_tokens(input_ids)
        payload = self._payload(seq_ctx, inputs_embeds.device)
        if payload is None:
            return inputs_embeds
        return self._write_payload(inputs_embeds, seq_ctx, payload)

    def from_hf(self, hf_path: str | Path, strict: bool = True) -> Any:
        if not strict:
            raise ValueError("the frozen GLM base must load strictly")
        result = super().from_hf(hf_path, strict=True)
        if self.config.fp8_expert_checkpoint is not None:
            loader = HFCheckpointLoader(self.config.fp8_expert_checkpoint)
            for expert in self._frozen_experts:
                expert.load(loader, torch.device(self.device))
            expert_gib = sum(expert.weight.numel() for expert in self._frozen_experts) / (2**30)
            log_rank0.info(f"Loaded {expert_gib:.2f} GiB of frozen FP8 expert values per rank")
        settings = self.config.sci_projector
        if settings.random_init:
            self._initialize_projector()
            return result
        digest = file_sha256(settings.weights)
        if settings.weights_sha256 is not None and digest != settings.weights_sha256:
            raise ValueError(f"{settings.weights} has SHA-256 {digest}, expected {settings.weights_sha256}")
        projector.load_state(self.sci_projector, projector.read_state(settings.weights))
        log_rank0.info(
            f"Loaded scientific projector {settings.weights} "
            f"({projector.parameter_count(self.sci_projector)} parameters, SHA-256 {digest}); "
            f"FP32 declarations: {sorted(self.precision.param_names)}"
        )
        return result

    def _initialize_projector(self) -> None:
        """Give the projector a fresh native initialization; no historical weights are read."""
        settings = self.config.sci_projector
        if settings.seed is None:
            raise ValueError("a random projector initialization requires an explicit seed")
        state = projector.random_state(settings.spec, settings.output_dim, settings.seed)
        shared = projector.share_state(state, self.device)
        projector.load_state(self.sci_projector, shared)
        fingerprint = projector.state_fingerprint(shared)
        log_rank0.info(
            f"Randomly initialized scientific projector with seed {settings.seed} "
            f"({projector.parameter_count(self.sci_projector)} parameters); "
            f"FP32 declarations: {sorted(self.precision.param_names)}"
        )
        log_rank0.info(f"Projector initialization fingerprint: {json.dumps(fingerprint, sort_keys=True)}")

    def save_hf(
        self,
        hf_dir: str | Path,
        save_dtype: torch.dtype = torch.bfloat16,
        safetensors_prefix: str = "model",
    ) -> None:
        """Export the projector alone; the frozen base stays where it was loaded from."""
        directory = Path(hf_dir)
        settings = self.config.sci_projector
        tail = directory.name.rpartition("-")[2]
        provenance = {
            "step": int(tail) if tail.isdigit() else None,
            "export": directory.name,
            "xtuner_revision": XTUNER_REVISION,
            "initialized_from": settings.initialized_from,
            "trainable_parameters": projector.parameter_count(self.sci_projector, trainable_only=True),
            **settings.provenance,
        }
        if not dist.is_initialized() or dist.get_rank() == 0:
            spec = {**settings.export, "training_step": provenance["step"]}
            projector.export(self.sci_projector, directory, spec, provenance)
        if dist.is_initialized():
            dist.barrier()

    def async_save_hf(self, *args: Any, **kwargs: Any) -> Any:
        raise ValueError("the projector export is synchronous; set async_hf_export=False")


def released_settings(
    projector_dir: Path,
    weights_sha256: str | None = None,
    source: dict[str, Any] | None = None,
    *,
    random_init: bool = False,
    seed: int | None = None,
    train_core: bool = False,
    train_side_only: bool = False,
) -> SciProjectorSettings:
    """Settings that initialize from a released `sage-projector-v1` checkpoint directory."""
    directory = Path(projector_dir)
    config = json.loads((directory / "config.json").read_text(encoding="utf-8"))
    export = {
        key: config[key]
        for key in (
            "component_type",
            "task",
            "weights",
            "projector",
            "output_dim",
            "base_model",
            "prompt",
            "scientific_inputs",
        )
    }
    if random_init:
        initialized_from: dict[str, Any] = {
            "method": "random",
            "seed": seed,
            "architecture_source": str(directory),
        }
    else:
        initialized_from = {**(source or {}), "training_step": config.get("training_step")}
        if weights_sha256 is not None:
            initialized_from["projector_sha256"] = weights_sha256
    return SciProjectorSettings(
        spec=config["projector"],
        output_dim=int(config["output_dim"]),
        weights=directory / config["weights"],
        weights_sha256=weights_sha256,
        random_init=random_init,
        seed=seed,
        train_core=train_core,
        train_side_only=train_side_only,
        initialized_from=initialized_from,
        export=export,
    )
