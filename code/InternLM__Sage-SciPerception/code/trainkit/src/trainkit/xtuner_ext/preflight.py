"""CPU preflight for scientific-projector recipes: real tokenization, real packing, real collate."""

import json
from pathlib import Path
from typing import Any

from trainkit import dataset as scip_dataset
from trainkit import prompt as prompt_lib
from trainkit.xtuner_ext import packing
from trainkit.xtuner_ext.data import PAYLOAD_MODALITY

CHECK_SEED = 20261103


def token_report(
    manifest: Path,
    split: str,
    tokenizer: Any,
    prompt: dict[str, Any],
    pack_max_lengths: tuple[int, ...],
) -> dict[str, Any]:
    """Length statistics of one split, measured by the plugin's own encoder."""
    features = scip_dataset.feature_cache(manifest)
    lengths: list[int] = []
    supervised: list[int] = []
    payload: list[int] = []
    for path in scip_dataset.split_files(manifest, split):
        for row in scip_dataset.read_rows(path):
            rows = features.lengths(row)
            encoded = prompt_lib.encode(tokenizer, row, prompt, rows)
            lengths.append(len(encoded["input_ids"]))
            supervised.append(encoded["target_tokens"])
            payload.append(sum(rows))
    report = prompt_lib.length_report(lengths, supervised, payload, pack_max_lengths)
    report["feature_rows"] = features.rows
    report["payload_rows_per_object"] = sorted({count for count in payload})
    return report


def pack_report(
    manifest: Path,
    split: str,
    tokenizer: Any,
    prompt: dict[str, Any],
    cache_dir: Path,
    pack_max_lengths: tuple[int, ...],
    global_batch_sizes: tuple[int, ...],
    total_epoch: int = 1,
    sp_size: int = packing.SP_SIZE,
    pack_chunk_size: int = packing.PACK_CHUNK_SIZE,
) -> dict[str, Any]:
    """Pack counts and the steps each candidate sizing implies, all under the recipe's packing."""
    candidates: dict[str, Any] = {}
    for cap in pack_max_lengths:
        config = packing.dataloader_config(
            manifest, split, prompt, cap, cache_dir, pack_chunk_size=pack_chunk_size
        )
        packed = packing.packed_dataset(config, tokenizer)
        candidates[str(cap)] = {
            "packs": len(packed),
            "packed_samples": int(sum(len(indices) for indices in packed.pack_infos["indices"])),
            "sizing": {
                str(size): packing.sizing(config, packed, size, total_epoch, sp_size)
                for size in global_batch_sizes
            },
        }
    return candidates


def collate_check(
    manifest: Path,
    split: str,
    tokenizer: Any,
    prompt: dict[str, Any],
    cache_dir: Path,
    pack_max_length: int,
    packs: int = 2,
    pack_chunk_size: int = packing.PACK_CHUNK_SIZE,
) -> dict[str, Any]:
    """Collate the first packs with the run's own collator and check payload alignment."""
    config = packing.dataloader_config(
        manifest, split, prompt, pack_max_length, cache_dir, pack_chunk_size=pack_chunk_size
    )
    packed = packing.packed_dataset(config, tokenizer)
    collate = packing.collator(config)
    batch = collate([packed[index] for index in range(min(packs, len(packed)))])
    checked = []
    for item in batch:
        seq_ctx, labels = item["seq_ctx"], item["shifted_labels"]
        assert seq_ctx.input_ids is not None and seq_ctx.mm_token_type_ids is not None
        mask = seq_ctx.mm_token_type_ids == PAYLOAD_MODALITY
        boundaries = (seq_ctx.cu_seq_lens_k[1:] - seq_ctx.cu_seq_lens_k[:-1]).tolist()
        checked.append(
            {
                "pack_tokens": int(seq_ctx.input_ids.shape[-1]),
                "documents": len([length for length in boundaries if length > 0]),
                "samples": len(seq_ctx.num_img_tokens or []),
                "payload_placeholders": int(mask.sum()),
                "payload_states": int(seq_ctx.pixel_values.shape[0]),
                "payload_feature_width": int(seq_ctx.pixel_values.shape[-1]),
                "supervised_tokens": int((labels != prompt_lib.IGNORE_INDEX).sum()),
                "supervised_payload_positions": int(((labels != prompt_lib.IGNORE_INDEX) & mask).sum()),
                "padding": int(seq_ctx.num_padding),
                "attention_boundary_tokens": int(sum(boundaries)),
            }
        )
    return {
        "pack_max_length": pack_max_length,
        "pack_to_max_length": config.pack_to_max_length,
        "padding_token_idx": config.pad_token_id if config.pad_token_id is not None else 0,
        "packs": checked,
    }


def projector_forward_check(
    spec: dict[str, Any],
    output_dim: int,
    rows: int = 34,
    objects: int = 3,
    seed: int = CHECK_SEED,
) -> dict[str, Any]:
    """Compare the projector's forward and backward with plain parameters and with world replicas."""
    import torch
    import torch.distributed as dist
    from torch.distributed.device_mesh import init_device_mesh
    from torch.distributed.tensor import Replicate, distribute_tensor

    from trainkit.xtuner_ext import projector as sci_projector

    if not dist.is_initialized():
        dist.init_process_group("gloo")
    mesh = init_device_mesh("cpu", (dist.get_world_size(),))
    torch.manual_seed(seed)
    plain = sci_projector.build(spec, output_dim)
    replicated = sci_projector.build(spec, output_dim)
    replicated.load_state_dict(plain.state_dict())

    features = torch.randn(rows * objects, int(spec["feature_dim"]))
    positions = torch.arange(rows).repeat(objects)
    discrete = (
        torch.stack([torch.randint(0, int(size), (rows * objects,)) for size in spec["discrete_sizes"]], dim=-1)
        if spec.get("discrete_sizes")
        else None
    )
    extra: dict[str, Any] = {}
    if spec.get("side_dim"):
        extra["side"] = torch.randn(rows * objects, int(spec["side_dim"]))
    if getattr(plain, "needs_counts", False):
        extra["counts"] = torch.full((objects,), rows, dtype=torch.long)

    def whole_grad(parameter: Any) -> torch.Tensor | None:
        grad = parameter.grad
        if grad is None:
            return None
        return grad.to_local().clone() if hasattr(grad, "to_local") else grad.clone()

    def run(model: Any) -> tuple[torch.Tensor, dict[str, torch.Tensor]]:
        model.zero_grad(set_to_none=True)
        output = model(features.clone(), positions.clone(), discrete, **extra)
        output.square().sum().backward()
        grads = {
            name: grad
            for name, parameter in model.named_parameters()
            if (grad := whole_grad(parameter)) is not None
        }
        return output.detach(), grads

    plain_out, plain_grads = run(plain)
    for module in replicated.modules():
        for name, parameter in list(module.named_parameters(recurse=False)):
            module.register_parameter(
                name,
                torch.nn.Parameter(
                    distribute_tensor(parameter.detach(), mesh, [Replicate()]),
                    requires_grad=parameter.requires_grad,
                ),
            )
    replica_out, replica_grads = run(replicated)

    return {
        "world_size": dist.get_world_size(),
        "rank": dist.get_rank(),
        "rows": int(features.shape[0]),
        "output_shape": list(plain_out.shape),
        "parameters_are_dtensor": [
            name for name, parameter in replicated.named_parameters() if hasattr(parameter, "placements")
        ],
        "max_abs_output_delta": float((plain_out - replica_out).abs().max()),
        "max_abs_grad_delta": {
            name: float((plain_grads[name] - replica_grads[name]).abs().max()) for name in plain_grads
        },
        "grads_all_present": sorted(plain_grads) == sorted(replica_grads),
    }


def structure_check(
    model_path: Path,
    projector_dir: Path,
    projector_sha256: str | None,
    source: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build the model on the meta device and report what trains, what is frozen and the Muon groups."""
    import torch
    from xtuner.v1.config import MuonConfig
    from xtuner.v1.module.mtp import MTPConfig

    from trainkit.xtuner_ext import model as sci_model
    from trainkit.xtuner_ext import projector as sci_projector

    settings = sci_model.released_settings(projector_dir, projector_sha256, source)
    config = sci_model.SciGlm53Config.from_hf(model_path, sci_projector=settings)
    config.text_config.mtp_config = MTPConfig(
        num_layers=7,
        share_weights=True,
        loss_type="ce",
        loss_scaling_factor=0.1,
        detach_mtp_inputs=False,
        detach_mtp_lm_head_weight=False,
    )
    config.text_config.freeze_routers = True
    with torch.device("meta"):
        built = config.build()
    trainable = {
        name: list(parameter.shape)
        for name, parameter in built.named_parameters()
        if parameter.requires_grad
    }
    language = built.language_model
    return {
        "parameters": sum(parameter.numel() for parameter in built.parameters()),
        "trainable_parameters": sum(
            parameter.numel() for _, parameter in built.named_parameters() if parameter.requires_grad
        ),
        "trainable": trainable,
        "projector_parameters": sci_projector.parameter_count(built.sci_projector),
        "fp32_declared": sorted(built.precision.param_names),
        "mtp_training_enabled": bool(language._mtp_training_enabled),
        "mtp_parameters_trainable": any(parameter.requires_grad for parameter in language.mtp_block.parameters()),
        "muon_groups": [
            {
                "params": len(group["params"]),
                "algorithm": group.get("algorithm", "muon"),
                "lr": group.get("lr"),
                "weight_decay": group.get("weight_decay"),
            }
            for group in MuonConfig(lr=8e-6, weight_decay=0.1).build(built).param_groups
        ],
    }


def run(
    manifest: Path,
    split: str,
    model_path: Path,
    projector_config: Path,
    work_dir: Path,
    pack_max_lengths: tuple[int, ...],
    global_batch_sizes: tuple[int, ...],
    pack_max_length: int,
    global_batch_size: int,
    total_epoch: int = 1,
    sp_size: int = packing.SP_SIZE,
    pack_chunk_size: int = packing.PACK_CHUNK_SIZE,
) -> dict[str, Any]:
    """Measure the candidates, then resolve the configured sizing and collate under that sizing."""
    from transformers import AutoTokenizer

    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    tokenizer = AutoTokenizer.from_pretrained(str(model_path), local_files_only=True)
    prompt = json.loads(Path(projector_config).read_text(encoding="utf-8"))["prompt"]
    cache_dir = work_dir / "tokenizer_cache"
    manifest_spec = scip_dataset.read_manifest(manifest)
    features = scip_dataset.feature_cache(manifest)
    config = packing.dataloader_config(
        manifest, split, prompt, pack_max_length, cache_dir, pack_chunk_size=pack_chunk_size
    )
    packed = packing.packed_dataset(config, tokenizer)
    report = {
        "manifest": str(manifest),
        "manifest_revision": manifest_spec["revision"],
        "features_json": str(scip_dataset.features_file(manifest)),
        "split": split,
        "model_path": str(model_path),
        "projector_config": str(projector_config),
        "prompt": prompt,
        "tokens": token_report(manifest, split, tokenizer, prompt, pack_max_lengths),
        "packing": pack_report(
            manifest,
            split,
            tokenizer,
            prompt,
            cache_dir,
            pack_max_lengths,
            global_batch_sizes,
            total_epoch,
            sp_size,
            pack_chunk_size,
        ),
        "sizing": packing.sizing(config, packed, global_batch_size, total_epoch, sp_size),
        "collate": collate_check(
            manifest,
            split,
            tokenizer,
            prompt,
            cache_dir,
            pack_max_length,
            pack_chunk_size=pack_chunk_size,
        ),
        "encoder": features.spec.get("encoder"),
    }
    (work_dir / "preflight.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return report
