"""NEU06 scientific-projector SFT on two nodes of eight GPUs, scaled from a GLM multimodal SFT setup.

Kept from that setup: SP8/EP8 with the deepep dispatcher, tilewise FP8 GEMM, `torch.compile`, the
NoPE-MLA backends, chunked main CE (1024, token reduction), the seven shared MTP depths at 0.1 with
both detach flags False, Muon (lr 8e-6, weight_decay 0.1, swap_optimizer), constant LR after a 10%
warmup, one epoch, and the pre-first-grad-reduce cache release. Changed for this task: the whole GLM
base is frozen (`freeze_routers` keeps the router bias buffers frozen as well) and only the
scientific projector trains; the data pipeline is the `sage-training-data-v1` manifest instead of
multimodal metadata; the pack length and the global pack batch come from the measured preflight,
because that setup's sizing was chosen for a much larger full batch on many more nodes. The verified
topology is one gang-started job of two 8-GPU replicas: a single 8-GPU node runs out of memory while
materializing the frozen base.

Packing, the sampler and the collator come from `trainkit.xtuner_ext.packing`, which
`scip-train neu06-preflight` measures, so the preflight's pack and step counts are this run's.

Environment: `SCIP_MODEL_PATH`, `SCIP_MANIFEST`, `SCIP_PROJECTOR`, `SCIP_PACK_MAX_LENGTH`,
`SCIP_GLOBAL_BATCH_SIZE`, `SCIP_PROJECTOR_SEED`, `XTUNER_WORK_DIR`, and optionally `SCIP_SP_SIZE`,
`SCIP_EP_SIZE`, `SCIP_CHECKPOINT_INTERVAL`, `SCIP_HF_INTERVAL`, `SCIP_SNAPSHOT_INTERVAL`,
`SCIP_SPLIT`, `SCIP_LR` (Muon learning rate, default 8e-6), `SCIP_EXPERIMENT` (run identity),
`SCIP_PROJECTOR_INIT` (`random` default, or `warm-start`), `SCIP_PROJECTOR_SHA256` (optional
warm-start check), `SCIP_PACK_CHUNK_SIZE` (default 100000) and `SCIP_TOTAL_EPOCH` (default 1).

`SCIP_PROJECTOR` is a published component directory. By default only its `config.json` is read, for
the architecture, the output width and the prompt layout, and the projector is initialized afresh
under `SCIP_PROJECTOR_SEED`. `SCIP_PROJECTOR_INIT=warm-start` additionally loads that directory's
`weights` file and, when `SCIP_PROJECTOR_SHA256` is given, checks it against that value.

The learning rate is the only intended sweep knob; it is written into every export's provenance
alongside the pack length, the global batch, the epoch count, the data manifest revision, the
`dataset.json` and `features.json` this run read and the encoder and generator versions those files
already record.
"""

import json
import os
from pathlib import Path

import torch
from xtuner.v1.config import FSDPConfig, LRConfig, MuonConfig
from xtuner.v1.engine.train_engine import TrainStepInfo
from xtuner.v1.float8.config import Float8Config, ScalingGranularity
from xtuner.v1.loss import CELossConfig
from xtuner.v1.module.mtp import MTPConfig
from xtuner.v1.train import TrainerConfig
from xtuner.v1.train.trainer import HooksConfig, LoadCheckpointConfig

from trainkit import dataset as scip_dataset
from trainkit.xtuner_ext import packing
from trainkit.xtuner_ext.model import SciGlm53Config, released_settings


def required(name: str) -> str:
    value = os.environ.get(name)
    if not value:
        raise ValueError(f"{name} must be set; the preflight report fixes its value")
    return value


model_path = Path(required("SCIP_MODEL_PATH"))
manifest = Path(required("SCIP_MANIFEST"))
projector_dir = Path(required("SCIP_PROJECTOR"))
split = os.environ.get("SCIP_SPLIT", "train")
experiment_name = os.environ.get("SCIP_EXPERIMENT", "neu06-projector-muon-8e-6")
work_dir = Path(os.environ.get("XTUNER_WORK_DIR", str(Path(__file__).resolve().parent / "work_dirs"
                                                      / experiment_name)))
cache_dir = work_dir / "tokenizer_cache"

ep_size = int(os.environ.get("SCIP_EP_SIZE", "8"))
sp_size = int(os.environ.get("SCIP_SP_SIZE", str(packing.SP_SIZE)))
pack_max_length = int(required("SCIP_PACK_MAX_LENGTH"))
global_batch_size = int(required("SCIP_GLOBAL_BATCH_SIZE"))
# Upstream packs each chunk of this many rows on its own. The recipe's default is unchanged; a
# split that would produce too few packs can pass 1 so every row becomes its own pack.
pack_chunk_size = int(os.environ.get("SCIP_PACK_CHUNK_SIZE", str(packing.PACK_CHUNK_SIZE)))
intra_layer_micro_batch = 1
# Data scale and epoch count are the only sizing knobs; one epoch keeps the established runs.
total_epoch = int(os.environ.get("SCIP_TOTAL_EPOCH", "1"))

loss_cfg = CELossConfig(mode="chunk", chunk_size=1024)

# `random` (default) gives the architecture in `SCIP_PROJECTOR/config.json` a fresh native
# initialization under `SCIP_PROJECTOR_SEED` and reads no weights file at all. `warm-start` is the
# explicit opt-in that loads that directory's published projector instead.
projector_init = os.environ.get("SCIP_PROJECTOR_INIT", "random")
if projector_init not in ("random", "warm-start"):
    raise ValueError(f"SCIP_PROJECTOR_INIT must be 'random' or 'warm-start', got {projector_init!r}")
random_init = projector_init == "random"
projector_seed = int(required("SCIP_PROJECTOR_SEED")) if random_init else None

settings = released_settings(
    projector_dir,
    weights_sha256=os.environ.get("SCIP_PROJECTOR_SHA256") or None,
    source={"repo_id": "internlm/Sage-SciPerception", "path": str(projector_dir)},
    random_init=random_init,
    seed=projector_seed,
)

model_cfg = SciGlm53Config.from_hf(model_path, sci_projector=settings)
text_config = model_cfg.text_config
text_config.dispatcher = "deepep"
text_config.ep_size = ep_size
text_config.compile_cfg = True
text_config.float8_cfg = Float8Config(
    scaling_granularity_gemm=ScalingGranularity.TILEWISE,
    scaling_granularity_grouped_gemm=ScalingGranularity.TILEWISE,
)
text_config.lm_loss_cfg = loss_cfg
# NoPE MLA and KPool cannot use GLM5.2's cudnn_dsa/cute_dsl pair.
text_config.attention.sparse_mla_backend = "flash_mla_cudnn"
text_config.attention.indexer_backend = "tilelang_deepselect"
text_config.attention.indexer_topk_query_chunk_size = 1024
# The checkpoint contains one physical MTP block shared over seven logical depths. `frozen` is left
# False on purpose: it would switch the MTP objective off. The parameters are frozen by
# `freeze_language`, so the MTP CE still reaches the projector through the spliced embeddings.
text_config.mtp_config = MTPConfig(
    num_layers=7,
    share_weights=True,
    loss_type="ce",
    loss_scaling_factor=0.1,
    detach_mtp_inputs=False,
    detach_mtp_lm_head_weight=False,
)
# Native MoE updates the router bias buffers outside the optimizer; GLM routing must not move.
text_config.freeze_routers = True

prompt = json.loads((projector_dir / "config.json").read_text(encoding="utf-8"))["prompt"]
# One packing recipe for this run and for `scip-train neu06-preflight`, which measures this object.
dataloader_config = packing.dataloader_config(manifest, split, prompt, pack_max_length, cache_dir,
                                              pack_chunk_size)

manifest_spec = scip_dataset.read_manifest(manifest)
features_json = scip_dataset.features_file(manifest)
feature_spec = scip_dataset.feature_cache(manifest).spec

# The only sweep knob: the Muon learning rate. Everything else is fixed by this recipe.
learning_rate = float(os.environ.get("SCIP_LR", "8e-6"))
settings.provenance = {"learning_rate": learning_rate, "experiment": experiment_name,
                       "pack_max_length": pack_max_length, "global_batch_size": global_batch_size,
                       "pack_chunk_size": pack_chunk_size,
                       "projector_init": projector_init, "projector_seed": projector_seed,
                       "total_epoch": total_epoch, "manifest_revision": manifest_spec["revision"],
                       # The inputs this run actually read, and the versions they already record.
                       "dataset_json": str(Path(manifest).resolve()),
                       "features_json": str(features_json.resolve()),
                       "feature_encoder": feature_spec["encoder"],
                       "feature_generator": feature_spec["generator"],
                       "packing_seed": packing.SEED, "sp_size": sp_size}

optim_cfg = MuonConfig(lr=learning_rate, weight_decay=0.1, swap_optimizer=True)
lr_cfg = LRConfig(lr_type="constant", warmup_ratio=packing.WARMUP_RATIO)
fsdp_cfg = FSDPConfig(cpu_offload=False, ep_size=ep_size, torch_compile=True)

_first_grad_reduce_done = False


def release_cache_before_first_grad_reduce(
    train_step_info: TrainStepInfo, step: int, epoch: int, total_step: int, total_epoch: int
) -> None:
    # NCCL's first gradient reduce needs room beyond retained startup allocations.
    global _first_grad_reduce_done
    if not _first_grad_reduce_done:
        torch.cuda.synchronize()
        torch.cuda.empty_cache()
        _first_grad_reduce_done = True


trainer = TrainerConfig(
    model_cfg=model_cfg,
    load_from=str(model_path),
    tokenizer_path=str(model_path),
    # Load the complete compose checkpoint, including the vision tower and the physical MTP block.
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
    # The trainer passes this one seed to both the packer's shuffle and the sampler's order. It is
    # the upstream default the established runs used; stating it keeps the preflight's measured
    # pack and step counts tied to the run instead of to an upstream default.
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
