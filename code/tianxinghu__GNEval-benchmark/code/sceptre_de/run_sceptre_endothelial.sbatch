#!/bin/bash
#SBATCH --job-name=scep_endo
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --mail-type=END,FAIL

# sceptre DE for endothelial (GSE210681).

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch <dir>/<script>.sbatch" >&2; exit 1; }
PYTHON=/projects/compbio/users/thu66/envs/py39/bin/python

export SCEPTRE_PARALLEL=TRUE
export SCEPTRE_NPROC=${SLURM_CPUS_PER_TASK:-8}

echo "Host: $(hostname)  Start: $(date)  Cores: ${SLURM_CPUS_PER_TASK:-8}"
$PYTHON -u sceptre_de/run_sceptre.py endothelial
echo "End: $(date)"
