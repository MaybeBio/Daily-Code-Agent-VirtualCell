#!/usr/bin/env bash
# SLURM template for single-input pre-training (used on the LUMI supercomputer:
# 8 nodes x 4 GPUs). Adjust the partition, account and resources to your cluster.
#SBATCH --job-name=spatialformer_single
#SBATCH --partition=<partition>
#SBATCH --account=<project_account>
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=4
#SBATCH --gpus-per-node=4
#SBATCH --cpus-per-task=4
#SBATCH --mem=0
#SBATCH --time=2-00:00:00
#SBATCH --output=spatialformer_single_%j.out
#SBATCH --error=spatialformer_single_%j.err

set -euo pipefail

DATA="<path/to/xenium_5k_pandavid_dataset_v2>"   # tokenised cell dataset (datasets.save_to_disk)
OUTPUT="<path/to/output/single>"

# Optional Weights & Biases logging: export your own key before submitting
# (export WANDB_API_KEY=...; never commit it) and set WANDB_MODE=online.

export PYTHONFAULTHANDLER=1
export NCCL_TIMEOUT=600

srun python train/pretrain.py \
    --config spatialformer/config/_config_train_large_single.json \
    --data "$DATA" \
    --output-dir "$OUTPUT" \
    --wandb "${WANDB_MODE:-disabled}"
