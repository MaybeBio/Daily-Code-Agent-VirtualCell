#!/bin/bash
#SBATCH --job-name=scepodm
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=2
#SBATCH --mem=160G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --mail-type=FAIL

# Stage 2: convert sceptre_input/ to ondisc .odm + sceptre_object.rds.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch <dir>/<script>.sbatch" >&2; exit 1; }

DATASET="${1:?usage: sceptre_nf/run_build_inputs.sbatch <dataset>}"
R_ENV=/projects/compbio/users/thu66/envs/sceptre_r

echo "Host: $(hostname)  Dataset: $DATASET"
echo "Start: $(date)"
"$R_ENV/bin/Rscript" sceptre_nf/build_inputs.R \
  "data/$DATASET/sceptre_input" "data/$DATASET/sceptre_nf_input"
echo "End: $(date)"
