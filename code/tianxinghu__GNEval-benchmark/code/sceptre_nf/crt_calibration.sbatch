#!/bin/bash
#SBATCH --job-name=crtcal
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --mail-type=END,FAIL

# Run the in-memory CRT calibration check.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch <dir>/<script>.sbatch" >&2; exit 1; }

export SCEPTRE_PARALLEL=TRUE
export SCEPTRE_NPROC=${SLURM_CPUS_PER_TASK:-32}

IN="${1:-data/GWCD4i_diagD1/sceptre_input}"
RESAMP="${2:-crt}"

echo "Host: $(hostname)  in=$IN  resampling=$RESAMP  cores=$SCEPTRE_NPROC"
echo "Start: $(date)"
/projects/compbio/users/thu66/envs/sceptre_r/bin/Rscript \
  sceptre_nf/crt_calibration.R "$IN" "$RESAMP"
echo "End: $(date)"
