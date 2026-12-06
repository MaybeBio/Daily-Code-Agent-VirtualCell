#!/bin/bash
#SBATCH --job-name=scepstream
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --mail-type=END,FAIL

# Stage 1: streaming build of sceptre_input/ for million-cell datasets.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch <dir>/<script>.sbatch" >&2; exit 1; }
PYTHON=/projects/compbio/users/thu66/envs/py39/bin/python

DATASET="${1:-WholeBrain_ExcitatoryNeuron}"
echo "Host: $(hostname)  Dataset: $DATASET"
echo "Start: $(date)"
$PYTHON -u sceptre_nf/streaming.py --dataset "$DATASET"
echo "End: $(date)"
