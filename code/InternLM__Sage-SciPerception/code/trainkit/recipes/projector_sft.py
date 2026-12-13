"""SFT for all 10 scientific atom modalities on 2x8 GPUs or single-node EP8 with frozen FP8 experts.

Environment: `SCIP_MODEL_PATH`, `SCIP_MANIFEST`, `SCIP_PROJECTOR`, `SCIP_PACK_MAX_LENGTH`,
`SCIP_GLOBAL_BATCH_SIZE`, `XTUNER_WORK_DIR`, and optionally `SCIP_PROJECTOR_SHA256`,
`SCIP_PROJECTOR_INIT` (`released`, `warm-start`, or `random`), `SCIP_PROJECTOR_SEED` (required
when random), `SCIP_TRAIN_CORE`, `SCIP_TRAIN_SIDE_ONLY`, `SCIP_PACK_CHUNK_SIZE` (default 100000),
`SCIP_SP_SIZE`, `SCIP_EP_SIZE`, `SCIP_CHECKPOINT_INTERVAL`, `SCIP_HF_INTERVAL`,
`SCIP_SNAPSHOT_INTERVAL`, `SCIP_SPLIT`, `SCIP_LR` (default 8e-6), `SCIP_EXPERIMENT`,
`SCIP_TOTAL_EPOCH` (default 1), `SCIP_FP8_EXPERTS` (enables single-node EP8),
and `SCIP_SOURCE_{REPO,REVISION,PATH}`.
"""

import json
import os
from pathlib import Path

import torch
from xtuner.v1.config import FSDPConfig, LRConfig, MuonConfig
from xtuner.v1.engine.train_engine import TrainStepInfo
from xtuner.v1.float8.config import Float8Config, ScalingGranularity
from xtuner.v1.loss import CELossConfig
from xtuner.v1.model.moe.glm53.glm53 import GLM53_MOE_EP_COMPILE_CFG
from xtuner.v1.model.moe.moe import MOE_BLOCK_FORWARD
from xtuner.v1.module.mtp import MTPConfig
from xtuner.v1.train import TrainerConfig
from xtuner.v1.train.trainer import HooksConfig, LoadCheckpointConfig

from trainkit import dataset as scip_dataset
from trainkit.xtuner_ext import packing
from trainkit.xtuner_ext.model import SciGlm53Config, released_settings, resolve_init_mode


def required(name: str) -> str:
    value = os.environ.get(name)
    if not value:
        raise ValueError(f"{name} must be set; the preflight report fixes its value")
    return value


def flag(name: str) -> bool:
    return os.environ.get(name, "").strip().lower() in ("1", "true", "yes")


model_path = Path(required("SCIP_MODEL_PATH"))
manifest = Path(required("SCIP_MANIFEST"))
projector_dir = Path(required("SCIP_PROJECTOR"))
projector_config = json.loads((projector_dir / "config.json").read_text(encoding="utf-8"))
projector_sha256 = os.environ.get("SCIP_PROJECTOR_SHA256") or None
split = os.environ.get("SCIP_SPLIT", "train")
default_exp = f"{str(projector_config.get('task', 'projector')).replace('/', '-')}-sft"
experiment_name = os.environ.get("SCIP_EXPERIMENT", default_exp)
work_dir = Path(
    os.environ.get("XTUNER_WORK_DIR", str(Path(__file__).resolve().parent / "work_dirs" / experiment_name))
)
cache_dir = work_dir / "tokenizer_cache"

ep_size = int(os.environ.get("SCIP_EP_SIZE", "8"))
sp_size = int(os.environ.get("SCIP_SP_SIZE", str(packing.SP_SIZE)))
pack_chunk_size = int(os.environ.get("SCIP_PACK_CHUNK_SIZE", str(packing.PACK_CHUNK_SIZE)))
pack_max_length = int(required("SCIP_PACK_MAX_LENGTH"))
global_batch_size = int(required("SCIP_GLOBAL_BATCH_SIZE"))
intra_layer_micro_batch = 1
total_epoch = int(os.environ.get("SCIP_TOTAL_EPOCH", "1"))

loss_cfg = CELossConfig(mode="chunk", chunk_size=1024)

raw_init = os.environ.get("SCIP_PROJECTOR_INIT", "released")
projector_init = resolve_init_mode(raw_init)
projector_seed = int(os.environ["SCIP_PROJECTOR_SEED"]) if projector_init == "random" else None
source = {
    key: val
    for key, env in (
        ("repo_id", "SCIP_SOURCE_REPO"),
        ("revision", "SCIP_SOURCE_REVISION"),
        ("path", "SCIP_SOURCE_PATH"),
    )
    if (val := os.environ.get(env))
} or {"task": projector_config.get("task"), "architecture_source": str(projector_dir)}

settings = released_settings(
    projector_dir,
    projector_sha256,
    source,
    random_init=projector_init == "random",
    seed=projector_seed,
    train_core=flag("SCIP_TRAIN_CORE"),
    train_side_only=flag("SCIP_TRAIN_SIDE_ONLY"),
)

model_cfg = SciGlm53Config.from_hf(model_path, sci_projector=settings)
fp8_experts = os.environ.get("SCIP_FP8_EXPERTS")
if fp8_experts:
    model_cfg.fp8_expert_checkpoint = Path(fp8_experts).resolve(strict=True)
text_config = model_cfg.text_config
text_config.dispatcher = "deepep"
text_config.ep_size = ep_size
if fp8_experts:
    # Keep native attention/router compilation and run the resident expert GEMMs eagerly.
    text_config.compile_cfg = {
        key: value for key, value in GLM53_MOE_EP_COMPILE_CFG.items() if key != MOE_BLOCK_FORWARD
    }
    text_config.float8_cfg = None
else:
    text_config.compile_cfg = True
    text_config.float8_cfg = Float8Config(
        scaling_granularity_gemm=ScalingGranularity.TILEWISE,
        scaling_granularity_grouped_gemm=ScalingGranularity.TILEWISE,
    )
text_config.lm_loss_cfg = loss_cfg
text_config.attention.sparse_mla_backend = "flash_mla_cudnn"
text_config.attention.indexer_backend = "tilelang_deepselect"
text_config.attention.indexer_topk_query_chunk_size = 1024
text_config.mtp_config = MTPConfig(
    num_layers=7,
    share_weights=True,
    loss_type="ce",
    loss_scaling_factor=0.1,
    detach_mtp_inputs=False,
    detach_mtp_lm_head_weight=False,
)
text_config.freeze_routers = True

prompt = projector_config["prompt"]
dataloader_config = packing.dataloader_config(
    manifest, split, prompt, pack_max_length, cache_dir, pack_chunk_size=pack_chunk_size
)

manifest_spec = scip_dataset.read_manifest(manifest)
features_json = scip_dataset.features_file(manifest)
feature_spec = scip_dataset.feature_cache(manifest).spec

learning_rate = float(os.environ.get("SCIP_LR", "8e-6"))
settings.provenance = {
    "learning_rate": learning_rate,
    "experiment": experiment_name,
    "task": projector_config.get("task"),
    "pack_max_length": pack_max_length,
    "pack_chunk_size": pack_chunk_size,
    "global_batch_size": global_batch_size,
    "projector_init": raw_init,
    "projector_seed": projector_seed,
    "total_epoch": total_epoch,
    "manifest_revision": manifest_spec["revision"],
    "dataset_json": str(Path(manifest).resolve()),
    "features_json": str(features_json.resolve()),
    "feature_encoder": feature_spec.get("encoder"),
    "feature_generator": feature_spec.get("generator"),
    "packing_seed": packing.SEED,
    "sp_size": sp_size,
}
if model_cfg.fp8_expert_checkpoint is not None:
    settings.provenance["fp8_expert_revision"] = model_cfg.fp8_expert_checkpoint.name

optim_cfg = MuonConfig(lr=learning_rate, weight_decay=0.1, swap_optimizer=True)
lr_cfg = LRConfig(lr_type="constant", warmup_ratio=packing.WARMUP_RATIO)
fsdp_cfg = FSDPConfig(cpu_offload=False, ep_size=ep_size, torch_compile=True)

_first_grad_reduce_done = False


def release_cache_before_first_grad_reduce(
    train_step_info: TrainStepInfo, step: int, epoch: int, total_step: int, total_epoch: int
) -> None:
    global _first_grad_reduce_done
    if not _first_grad_reduce_done:
        torch.cuda.synchronize()
        torch.cuda.empty_cache()
        _first_grad_reduce_done = True


trainer = TrainerConfig(
    model_cfg=model_cfg,
    load_from=str(model_path),
    tokenizer_path=str(model_path),
    strict_load=True,
    optim_cfg=optim_cfg,
    dataloader_cfg=dataloader_config,
    lr_cfg=lr_cfg,
    loss_cfg=loss_cfg,
    fsdp_cfg=fsdp_cfg,
    hooks_config=HooksConfig(after_train_step=release_cache_before_first_grad_reduce),
    global_batch_size=global_batch_size,
    total_step=None,
    intra_layer_micro_batch=intra_layer_micro_batch,
    sp_size=sp_size,
    seed=packing.SEED,
    load_checkpoint_cfg=LoadCheckpointConfig(checkpoint_path=None, offload_optimizer_first_step=True),
    checkpoint_interval=int(os.environ.get("SCIP_CHECKPOINT_INTERVAL", "0")) or None,
    checkpoint_maxkeep=None,
    hf_interval=int(os.environ.get("SCIP_HF_INTERVAL", "0")) or None,
    hf_max_keep=None,
    work_dir=work_dir,
    log_dir=None,
    profile_memory=False,
    total_epoch=total_epoch,
    profile_time=False,
    debug_skip_save=False,
    exp_tracker="tensorboard",
    snapshot_interval=int(os.environ.get("SCIP_SNAPSHOT_INTERVAL", "0")) or None,
    auto_resume=True,
)
