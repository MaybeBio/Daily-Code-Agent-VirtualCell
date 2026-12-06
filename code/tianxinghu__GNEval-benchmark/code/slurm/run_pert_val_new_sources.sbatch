#!/bin/bash
#SBATCH --job-name=pvnew6
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#SBATCH --array=0-16
#SBATCH --output=logs/%x.%A_%a.out
#SBATCH --error=logs/%x.%A_%a.err
#SBATCH --mail-type=FAIL

# Run the CS-CORE stat/p and scFoundation/GeneCompass contextual sources, per dataset.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch slurm/<script>.sbatch" >&2; exit 1; }
PYTHON=/projects/compbio/users/thu66/envs/py39/bin/python

DATASETS=(Schmidt2022_CRISPRa_Perturbseq norman adamson replogle_k562_essential \
          SARS-CoV-2 MOLM-13 replogle_rpe1_essential endothelial \
          TianKampmann2019_iPSC TianKampmann2019_day7neuron \
          Li2025_neuron_iAssembloid GWCD4i \
          Drager2021_neuron Leng2021_neuron Tian2020 Tian2020_CRISPRa \
          WholeBrain_ExcitatoryNeuron)
DS=${DATASETS[$SLURM_ARRAY_TASK_ID]}

SOURCES=CSCORE_stat,CSCORE_p,scFoundation_ctx,scFoundation_attn,GeneCompass_ctx,GeneCompass_attn

echo "Host: $(hostname)  Task: $SLURM_ARRAY_TASK_ID  Dataset: $DS"
echo "Mode: coexpression, sources: $SOURCES"
echo "Start: $(date)"
$PYTHON -u eval/pert_val.py "$DS" --coexpression --sources=$SOURCES
echo "End: $(date)"
