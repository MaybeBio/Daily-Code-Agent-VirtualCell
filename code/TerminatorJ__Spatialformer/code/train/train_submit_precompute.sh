#!/usr/bin/env bash
# SLURM array template: pre-compute the cell-pair index used by paired pre-training.
# Each array task processes one partition of the cells. Afterwards run:
#   python -m spatialformer.dataloader.dataloader_paired combine --data "$DATA" --partitions 37
#   python -m spatialformer.dataloader.dataloader_paired convert \
#       --pickle "$(dirname "$DATA")/cache_pairs.pkl" --output-dir "$(dirname "$DATA")"
#SBATCH --job-name=spatialformer_pairs
#SBATCH --partition=<partition>
#SBATCH --account=<project_account>
#SBATCH --array=1-37
#SBATCH --cpus-per-task=64
#SBATCH --mem=0
#SBATCH --time=1-00:00:00
#SBATCH --output=spatialformer_pairs_%A_%a.out

set -euo pipefail

DATA="<path/to/xenium_5k_pandavid_dataset_v2>"

python -m spatialformer.dataloader.dataloader_paired precompute \
    --data "$DATA" \
    --partition "$SLURM_ARRAY_TASK_ID" \
    --positive-threshold 30 --hard-negative-min 80 --hard-negative-max 150 \
    --num-workers "$SLURM_CPUS_PER_TASK"
