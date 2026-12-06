#!/bin/bash
#SBATCH --job-name=glagg
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --mail-type=END,FAIL

# Merge summary_partials/*.csv -> cross-method comparison tables.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch slurm/<script>.sbatch" >&2; exit 1; }
PYTHON=/projects/compbio/users/thu66/envs/py39/bin/python

echo "Start: $(date)"
$PYTHON -u eval/aggregate_pert_val.py
echo "End: $(date)"
