#!/bin/bash
#SBATCH --job-name=sceparr
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=168:00:00
#SBATCH --array=0-10
#SBATCH --output=logs/%x.%A_%a.out
#SBATCH --error=logs/%x.%A_%a.err
#SBATCH --mail-type=FAIL

# One SLURM array task per perturb dataset.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch slurm/<script>.sbatch" >&2; exit 1; }
PYTHON=/projects/compbio/users/thu66/envs/py39/bin/python

export SCEPTRE_PARALLEL=TRUE
export SCEPTRE_NPROC=${SLURM_CPUS_PER_TASK:-8}

DATASETS=(Schmidt2022_CRISPRa_Perturbseq norman adamson replogle_k562_essential \
          SARS-CoV-2 MOLM-13 replogle_rpe1_essential endothelial \
          TianKampmann2019_iPSC TianKampmann2019_day7neuron \
          Li2025_neuron_iAssembloid)
DS=${DATASETS[$SLURM_ARRAY_TASK_ID]}

echo "Host: $(hostname)  Task: $SLURM_ARRAY_TASK_ID  Dataset: $DS  Cores: ${SLURM_CPUS_PER_TASK:-8}"
echo "Start: $(date)"
$PYTHON -u sceptre_de/run_sceptre.py "$DS"
echo "End: $(date)"
