"""Pre-train SpatialFormer.

Single-cell input (masked-token + gene co-occurrence tasks)::

    python train/pretrain.py \
        --config spatialformer/config/_config_train_large_single.json \
        --data /path/to/xenium_5k_pandavid_dataset_v2 \
        --output-dir output/single

Paired input (adds the cell-pair task; build the pair index first, see
``python -m spatialformer.dataloader.dataloader_paired --help``)::

    python train/pretrain.py \
        --config spatialformer/config/_config_train_large_pair.json \
        --data /path/to/xenium_5k_pandavid_dataset_v2 \
        --output-dir output/pair

``--data`` is the tokenised cell dataset saved with ``datasets.save_to_disk``
(e.g. the SpatialCC-17M dataset on the Hugging Face Hub). Multi-node training
is launched with ``srun`` (see ``train/train_submit_*.sh``); Lightning reads the
SLURM environment.
"""
import argparse
import logging
import os

import pytorch_lightning as pl
import torch
from pytorch_lightning.callbacks import LearningRateMonitor, ModelCheckpoint
from pytorch_lightning.loggers import CSVLogger

from spatialformer.checkpoint import (attention_variant, build_model, load_checkpoint, load_config,
                                      prepare_extended_checkpoint)
from spatialformer.dataloader import PairwiseSpatialDataModule
from spatialformer.utils import set_seed

logger = logging.getLogger("Spatialformer")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description="Pre-train SpatialFormer.")
    parser.add_argument("--config", required=True, help="Training configuration (JSON).")
    parser.add_argument("--data", required=True, help="Tokenised cell dataset (datasets.save_to_disk format).")
    parser.add_argument("--output-dir", default="output", help="Directory for checkpoints and logs.")
    parser.add_argument("--run-name", default=None, help="Run name (default: derived from the config).")
    parser.add_argument("--wandb", choices=["online", "offline", "disabled"], default="disabled",
                        help="Weights & Biases logging mode (default: CSV logs only).")
    parser.add_argument("--resume", default=None,
                        help="Checkpoint to resume from (overrides 'resume_from_local_checkpoint').")
    parser.add_argument("--resume-before-5k", action="store_true",
                        help="The checkpoint was trained with the pre-5k (1,950-token) vocabulary.")
    parser.add_argument("--num-workers", type=int, default=None,
                        help="DataLoader workers (default: $SLURM_CPUS_PER_TASK, max 64).")
    parser.add_argument("--seed", type=int, default=43)
    parser.add_argument("--detect-anomaly", action="store_true",
                        help="Enable torch.autograd anomaly detection (slow; for debugging NaNs).")
    return parser.parse_args(argv)


def build_trainer(config, output_dir, run_name, wandb_mode):
    if wandb_mode == "disabled":
        experiment_logger = CSVLogger(output_dir, name=run_name)
    else:
        import wandb
        from pytorch_lightning.loggers import WandbLogger
        experiment_logger = WandbLogger(
            project="Spaformer", name=run_name, offline=(wandb_mode == "offline"),
            log_model=False if wandb_mode == "offline" else "best", save_dir=output_dir,
            settings=wandb.Settings(start_method="thread", _disable_stats=True),
        )

    callbacks = [
        ModelCheckpoint(
            dirpath=os.path.join(output_dir, "checkpoints"),
            filename="step{step:07d}-train{train_total_loss:.4f}",
            every_n_train_steps=2000,
            save_top_k=-1,
            monitor="train_total_loss",
            save_on_train_epoch_end=False,
        ),
        LearningRateMonitor(logging_interval="step"),
    ]

    n_gpus = torch.cuda.device_count()
    use_bf16 = n_gpus > 0 and torch.cuda.is_bf16_supported()
    trainer_kwargs = dict(
        logger=experiment_logger,
        accelerator="auto",
        devices=n_gpus if n_gpus > 0 else "auto",
        strategy=config["strategy"] if n_gpus > 1 or int(os.environ.get("SLURM_JOB_NUM_NODES", 1)) > 1 else "auto",
        num_nodes=int(os.environ.get("SLURM_JOB_NUM_NODES", 1)),
        max_epochs=config["max_epochs"],
        max_steps=config["total_step"],
        log_every_n_steps=50,
        default_root_dir=output_dir,
        callbacks=callbacks,
        precision="bf16-mixed" if use_bf16 else "32-true",
        gradient_clip_val=1,
        gradient_clip_algorithm="norm",
        accumulate_grad_batches=config["accumulate_grad_batches"],
    )
    if config.get("val_check_interval") is None:
        trainer_kwargs.update(limit_val_batches=0, num_sanity_val_steps=0)
    else:
        trainer_kwargs.update(val_check_interval=config["val_check_interval"])
    return pl.Trainer(**trainer_kwargs)


def main(argv=None):
    args = parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
    os.makedirs(args.output_dir, exist_ok=True)
    os.environ.setdefault("WANDB_DIR", os.path.join(args.output_dir, "wandb"))
    if args.detect_anomaly:
        torch.autograd.set_detect_anomaly(True)

    set_seed(args.seed)
    config = load_config(args.config)
    input_type = config["input_type"]
    run_name = args.run_name or f"spatialformer_{input_type}"
    logger.info(f"Pre-training in {input_type.upper()} mode on {args.data}")

    ckpt_path = args.resume or config.get("resume_from_local_checkpoint")
    variant = None
    if ckpt_path:
        variant = attention_variant(load_checkpoint(ckpt_path))
    model = build_model(config, use_flash_attn=config.get("use_flash_attn", False), attention_variant=variant)
    if ckpt_path and (args.resume_before_5k or config.get("resume_before_5k")):
        ckpt_path = prepare_extended_checkpoint(model, ckpt_path)

    num_workers = args.num_workers
    if num_workers is None:
        num_workers = min(int(os.environ.get("SLURM_CPUS_PER_TASK", 1)), 64)
    datamodule = PairwiseSpatialDataModule(
        path=args.data,
        suffix=config["suffix"],
        train_frac=config["train_frac"],
        batch_size=config["batch_size"],
        num_workers=num_workers,
        positive_threshold=config["positive_threshold"],
        hard_negative_min=config["hard_negative_min"],
        hard_negative_max=config["hard_negative_max"],
        num_positives_per_query=config["num_positives_per_query"],
        num_hard_negatives_per_query=config["num_hard_negatives_per_query"],
        num_easy_negatives_per_query=config["num_easy_negatives_per_query"],
        use_gpu_faiss=False,
        pin_memory=False,
        persistent_workers=False,
        input_type=input_type,
        use_cuda_in_collator=False,
        num_precompute_workers=80,
        slide_name=config.get("slide_name"),
        no_sparse=config.get("no_sparse", False),
    )

    trainer = build_trainer(config, args.output_dir, run_name, args.wandb)
    trainer.fit(model, datamodule, ckpt_path=ckpt_path)


if __name__ == "__main__":
    main()
