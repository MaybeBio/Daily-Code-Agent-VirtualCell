#!/bin/bash
#SBATCH --job-name=rfctx
#SBATCH --partition=encore-gpu
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --mail-type=FAIL

# Run RegFormer contextual extraction over the 1000-cell subsamples.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch slurm/<script>.sbatch" >&2; exit 1; }
PYTHON=/projects/compbio/users/thu66/envs/regformer/bin/python
export LD_LIBRARY_PATH=/projects/compbio/users/thu66/envs/regformer/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}

DATASETS=${1:-}

echo "Host: $(hostname)  GPU: ${CUDA_VISIBLE_DEVICES:-unset}"
echo "Datasets: ${DATASETS:-<all 17>}"
echo "Start: $(date)"
$PYTHON -u models/RegFormer/contextual_embedding.py --datasets "$DATASETS"
echo "End: $(date)"
