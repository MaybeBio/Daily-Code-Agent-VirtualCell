# Train a Sparse Autoencoder (SAE) on pre-generated activation embeddings.
#
# Adapted from sae_experiment/scripts/train_sae/train_sae.py.
#
# Changes from original:
#   - Absolute imports (from scripts.train_sae.*) replaced with relative imports.
#   - Storage backend changed to zarr: --data_dir/--data_file_prefix/--n_chunks
#     replaced by --zarr_store; --layer now also selects the zarr group.
#   - Added --model_name arg (was hardcoded "Geneformer").
#   - Config fields lr, warmup_steps, decay_start, k are now read from
#     the --config file and forwarded to get_trainer_configs instead of relying on
#     hardcoded constants in get_config.py.
#   - device is now forwarded to trainSAE (was missing, falling back to the
#     library default of "cuda" regardless of --device).

import argparse
import json
import random

import torch as t
from dictionary_learning.training import trainSAE

from .activation_buffer import ActivationBuffer
from .get_config import get_trainer_config
from .utils import get_num_tokens


def get_args():
    print("Parsing arguments...", flush=True)
    parser = argparse.ArgumentParser(
        description="Train a Sparse Autoencoder (SAE) on pre-generated activation embeddings."
    )
    parser.add_argument(
        "--config",
        type=str,
        required=True,
        help="Path to the JSON training configuration file.",
    )
    parser.add_argument(
        "--zarr_store",
        type=str,
        required=True,
        help="Path to the zarr embedding store produced by get_token_embds_all_layers.py.",
    )
    parser.add_argument(
        "--save_dir",
        type=str,
        required=True,
        help="Directory to save model checkpoints.",
    )
    parser.add_argument(
        "--model_name",
        type=str,
        default="Geneformer",
        help="Name of the source model (used for logging only). Default: 'Geneformer'.",
    )
    parser.add_argument(
        "--layer",
        type=int,
        required=True,
        help="Transformer layer index to train on (selects the zarr group).",
    )
    parser.add_argument(
        "--device",
        type=str,
        default="cpu",
        help="Device for training ('cpu' or 'cuda'). Default: 'cpu'.",
    )
    parser.add_argument(
        "--num_tokens",
        type=int,
        default=None,
        help="Total token count. If omitted, read automatically from the zarr store.",
    )
    parser.add_argument(
        "--activation_buffer_size",
        type=int,
        default=None,
        help=(
            "Rows each DataLoader worker reads and shuffles at a time. Changes the "
            "shuffle, so runs being compared must share a value. If omitted, falls "
            "back to the --config file's 'activation_buffer_size' (default 10000)."
        ),
    )
    parser.add_argument(
        "--num_workers",
        type=int,
        default=8,
        help=(
            "DataLoader worker processes reading the zarr store in the background. "
            "Changes the shuffle, so runs being compared must share a value. "
            "Default: 8."
        ),
    )
    parser.add_argument(
        "--prefetch_factor",
        type=int,
        default=4,
        help=(
            "Batches each worker keeps ready ahead of demand. Does not affect the "
            "shuffle, so it is safe to tune per run. Default: 4."
        ),
    )
    parser.add_argument(
        "--log_steps",
        type=int,
        default=1,
        help="Log training progress every N steps. Default: 1.",
    )
    parser.add_argument(
        "--no-checkpoints",
        action="store_true",
        help="Disable checkpoint saving.",
    )
    parser.add_argument(
        "--dry_run",
        action="store_true",
        help="Build all objects and print config without running training.",
    )
    return parser.parse_args()


def load_config(config_path: str) -> dict:
    print(f"Loading config from {config_path}...", flush=True)
    with open(config_path) as f:
        return json.load(f)


def main():
    print("Starting SAE training...", flush=True)
    args = get_args()

    save_checkpoints = not args.no_checkpoints
    config = load_config(args.config)

    random.seed(config.get("seed", 0))
    t.manual_seed(config.get("seed", 0))

    sae_batch_size = config.get("sae_batch_size", 256)
    activation_dim = config.get("activation_dim")
    if activation_dim is None:
        raise ValueError(
            f"The SAE config file {args.config} has no 'activation_dim'. "
            "It must give the width of the model's token embeddings, e.g. 1152 for Geneformer V2-316M."
        )

    activation_buffer_size = args.activation_buffer_size
    if activation_buffer_size is None:
        activation_buffer_size = config.get("activation_buffer_size", 10_000)

    # Hyperparameters — read from the --config file so they can be changed without
    # touching any Python file.
    lr = config.get("lr", 5e-5)
    warmup_steps = config.get("warmup_steps", 100)
    decay_start_fraction = config.get("decay_start", 0.8)
    k = config.get("k", 80)

    print("Counting tokens...", flush=True)
    if args.num_tokens is not None:
        num_tokens = args.num_tokens
    else:
        num_tokens = get_num_tokens(args.zarr_store, args.layer)

    steps = int(num_tokens / sae_batch_size)

    if save_checkpoints:
        desired_checkpoints = [i / 10.0 for i in range(11)]
        print(f"Checkpoints at: {[f'{x*100:.0f}%' for x in desired_checkpoints]}")
        save_steps = sorted(int(steps * p) for p in desired_checkpoints)
        print(f"save_steps: {save_steps}")
    else:
        save_steps = None

    activation_buffer = ActivationBuffer(
        zarr_store=args.zarr_store,
        layer=args.layer,
        d_submodule=activation_dim,
        out_batch_size=sae_batch_size,
        device=args.device,
        activation_buffer_size=activation_buffer_size,
        num_workers=args.num_workers,
        prefetch_factor=args.prefetch_factor,
    )
    print("Activation buffer initialised.", flush=True)

    trainer_cfg = get_trainer_config(
        activation_dim=activation_dim,
        dict_size=int(config.get("dict_size", 16) * activation_dim),
        k=k,
        steps=steps,
        layer=str(args.layer),
        model_name=args.model_name,
        submodule_name="transformer",
        device=args.device,
        lr=lr,
        seed=config.get("seed", 0),
        warmup_steps=warmup_steps,
        decay_start_fraction=decay_start_fraction,
    )

    print(
        f"Trainer config:\n{json.dumps(trainer_cfg, indent=2, default=str)}",
        flush=True,
    )

    if not args.dry_run:
        trainSAE(
            data=activation_buffer,
            trainer_configs=[trainer_cfg],
            use_wandb=False,
            steps=steps,
            save_steps=save_steps,
            save_dir=args.save_dir,
            log_steps=args.log_steps,
            wandb_project="",
            normalize_activations=True,
            verbose=True,
            device=args.device,
            autocast_dtype=t.bfloat16,
        )
    print("SAE training complete.", flush=True)


if __name__ == "__main__":
    main()
