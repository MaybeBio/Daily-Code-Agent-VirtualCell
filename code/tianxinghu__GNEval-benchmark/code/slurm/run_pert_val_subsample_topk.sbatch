#!/bin/bash
#SBATCH --job-name=pvsweeptk
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#SBATCH --array=0-16
#SBATCH --output=logs/%x.%A_%a.out
#SBATCH --error=logs/%x.%A_%a.err
#SBATCH --mail-type=FAIL

# Top-K version of run_pert_val_subsample_sweep.sbatch.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch slurm/<script>.sbatch" >&2; exit 1; }
PYTHON=/projects/compbio/users/thu66/envs/py39/bin/python

SIZES=${1:-250,500,1000,2000,4000}
TOPK=10000

DATASETS=(Schmidt2022_CRISPRa_Perturbseq norman adamson replogle_k562_essential \
          SARS-CoV-2 MOLM-13 replogle_rpe1_essential endothelial \
          TianKampmann2019_iPSC TianKampmann2019_day7neuron \
          Li2025_neuron_iAssembloid GWCD4i \
          Drager2021_neuron Leng2021_neuron Tian2020 Tian2020_CRISPRa \
          WholeBrain_ExcitatoryNeuron)
DS=${DATASETS[$SLURM_ARRAY_TASK_ID]}

SOURCES=scGPT_ctx,Geneformer_ctx,scFoundation_ctx,GeneCompass_ctx,RegFormer_ctx,scPRINT_ctx,scGPT_attn,Geneformer_attn,scFoundation_attn,GeneCompass_attn,scPRINT_attn

echo "Host: $(hostname)  Task: $SLURM_ARRAY_TASK_ID  Dataset: $DS"
echo "Sizes: $SIZES   Top-K: $TOPK"
echo "Mode: coexpression, contextual sources only: $SOURCES"
echo "Start: $(date)"
for N in ${SIZES//,/ }; do
  echo "=== n=$N  top-K=$TOPK  $(date) ==="
  $PYTHON -u eval/pert_val.py "$DS" --coexpression --sources="$SOURCES" \
          --subsample="$N" --top-k="$TOPK"
done
echo "End: $(date)"
