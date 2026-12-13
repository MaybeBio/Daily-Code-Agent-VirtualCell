"""The one packing recipe training runs and preflight share."""

from functools import partial
from pathlib import Path
import re
from typing import Any

from xtuner.v1.datasets.config import DataloaderConfig, DatasetConfig, build_datasets
from xtuner.v1.datasets.packing import ExpandSoftPackDataset

from trainkit import dataset as scip_dataset
from trainkit import prompt as prompt_lib
from trainkit.xtuner_ext.data import SciPayloadTokenizeFnConfig

SEED = 42
COLLATOR = "trainkit.xtuner_ext.collator.sci_payload_collator"
PACK_LEVEL = "soft"
PACK_CHUNK_SIZE = 100_000
PACK_WORKERS = 4
NUM_WORKERS = 4
GLOBAL_PACK = True
GROUP_BY_LENGTH = True
ROUND_UP = False
SP_SIZE = 8
WARMUP_RATIO = prompt_lib.WARMUP_RATIO


def dataset_slug(manifest_spec: dict[str, Any]) -> str:
    raw = str(manifest_spec.get("dataset_id") or manifest_spec.get("modality") or "scientific")
    return re.sub(r"[^a-zA-Z0-9._-]+", "-", raw).strip("-") or "scientific"


def dataset_config_list(
    manifest: Path,
    split: str,
    prompt: dict[str, Any],
    pack_max_length: int,
    cache_dir: Path,
) -> list[dict[str, Any]]:
    """Every JSONL file of the split, bound to this export's frozen feature cache."""
    manifest_spec = scip_dataset.read_manifest(manifest)
    slug = dataset_slug(manifest_spec)
    cache = scip_dataset.feature_cache(manifest)
    tokenize_fn = SciPayloadTokenizeFnConfig(
        features=cache.directory,
        prompt=prompt,
        side_features=cache.side_path,
        side_per_object=cache.side_per_object,
        side_zero=cache.side_zero,
    )
    return [
        {
            "dataset": DatasetConfig(
                name=f"{slug}-{split}",
                class_name="JsonlDataset",
                anno_path=str(path),
                enable_sequential_sampler=True,
                cache_tag=f"{slug}-{pack_max_length}",
                cache_dir=str(cache_dir),
            ),
            "tokenize_fn": tokenize_fn,
        }
        for path in scip_dataset.split_files(manifest, split)
    ]


def dataloader_config(
    manifest: Path,
    split: str,
    prompt: dict[str, Any],
    pack_max_length: int,
    cache_dir: Path,
    pack_chunk_size: int = PACK_CHUNK_SIZE,
) -> DataloaderConfig:
    """The recipe's dataloader configuration; preflight measures this exact object."""
    return DataloaderConfig(
        dataset_config_list=dataset_config_list(manifest, split, prompt, pack_max_length, cache_dir),
        collator=COLLATOR,
        pack_level=PACK_LEVEL,
        pack_max_length=pack_max_length,
        pack_chunk_size=pack_chunk_size,
        pack_workers=PACK_WORKERS,
        global_pack=GLOBAL_PACK,
        group_by_length=GROUP_BY_LENGTH,
        num_workers=NUM_WORKERS,
        round_up=ROUND_UP,
    )


def packed_dataset(config: DataloaderConfig, tokenizer: Any) -> ExpandSoftPackDataset:
    """Pack with the arguments `DataloaderConfig.build` would pass for `pack_level='soft'`."""
    if config.pack_level != PACK_LEVEL:
        raise ValueError(f"this recipe packs at {PACK_LEVEL!r}, not {config.pack_level!r}")
    datasets = build_datasets(config.dataset_config_list, tokenizer, tokenizer_hash=config.tokenizer_hash)
    return ExpandSoftPackDataset(
        datasets,
        pack_max_length=config.pack_max_length,
        pack_chunk_size=config.pack_chunk_size,
        pack_workers=config.pack_workers,
        global_pack=config.global_pack,
        pack_extra_buffer_size=config.pack_extra_buffer_size,
        seed=SEED,
    )


def sampler(config: DataloaderConfig, packed: ExpandSoftPackDataset, global_batch_size: int) -> Any:
    """The native length-grouped sampler the run uses, at one data-parallel rank."""
    from xtuner.v1.datasets.sampler import LengthGroupedSampler

    if not config.group_by_length:
        raise ValueError("this recipe groups by length; the sampler would not be LengthGroupedSampler")
    return LengthGroupedSampler(
        dataset=packed,
        dp_mesh=None,
        global_batch_size=global_batch_size,
        seed=SEED,
        round_up=config.round_up,
    )


def collator(config: DataloaderConfig) -> Any:
    """The collator partial `DataloaderConfig.build` binds, including its padding token."""
    return partial(
        config.build_collator(),
        pack_max_length=config.pack_max_length,
        pack_to_max_length=config.pack_to_max_length,
        padding_token_idx=config.pad_token_id if config.pad_token_id is not None else 0,
    )


def sizing(
    config: DataloaderConfig,
    packed: ExpandSoftPackDataset,
    global_batch_size: int,
    total_epoch: int,
    sp_size: int = SP_SIZE,
) -> dict[str, Any]:
    """Steps and dropped tail packs, resolved through the native sampler."""
    grouped = sampler(config, packed, global_batch_size)
    plan = prompt_lib.step_plan(
        len(packed),
        len(grouped),
        global_batch_size,
        total_epoch,
        config.pack_max_length,
        sp_size,
        WARMUP_RATIO,
    )
    return {
        "pack_max_length": config.pack_max_length,
        "global_batch_size": global_batch_size,
        "total_epoch": total_epoch,
        "round_up": config.round_up,
        "pack_chunk_size": config.pack_chunk_size,
        "pack_extra_buffer_size": config.pack_extra_buffer_size,
        "seed": SEED,
        **plan,
    }
