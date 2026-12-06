#!/bin/bash
#SBATCH --job-name=scprintsweep
#SBATCH --partition=encore-gpu
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err

# Run scPRINT contextual_attention.py over all subsampled datasets.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch <dir>/<script>.sbatch" >&2; exit 1; }
cd models/scPRINT
export LAMIN_SETTINGS_DIR=/panfs/compbio/users/thu66/lamin
PYBIN=/projects/compbio/users/thu66/envs/scprint/bin

echo "Host: $(hostname)  GPU: ${CUDA_VISIBLE_DEVICES:-unset}"
echo "Datasets: ${1:-<all 17>}"
echo "Start: $(date)"
$PYBIN/python -u contextual_attention.py --datasets "${1:-}"
echo "End: $(date)"
