#!/bin/bash
#SBATCH --job-name=pvctrl
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --mail-type=FAIL

# Rebuild top-K networks for the 11 contextual sources from control-only embeddings.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch slurm/<script>.sbatch" >&2; exit 1; }
PY=/projects/compbio/users/thu66/envs/py39/bin/python

DATASETS=(adamson endothelial GWCD4i MOLM-13 norman replogle_k562_essential \
          replogle_rpe1_essential SARS-CoV-2 Schmidt2022_CRISPRa_Perturbseq \
          Drager2021_neuron Leng2021_neuron Tian2020 Tian2020_CRISPRa \
          WholeBrain_ExcitatoryNeuron)
DS=${DATASETS[$SLURM_ARRAY_TASK_ID]}
SOURCES=scGPT_ctx,scGPT_attn,scFoundation_ctx,scFoundation_attn,Geneformer_ctx,Geneformer_attn,GeneCompass_ctx,GeneCompass_attn,RegFormer_ctx,scPRINT_ctx,scPRINT_attn

echo "Host: $(hostname)  dataset=$DS"
echo "Start: $(date)"
$PY -u eval/pert_val.py "$DS" --coexpression --top-k=5000,10000,20000 \
    --subsample=ctrl1000 --sources="$SOURCES"
echo "End: $(date)"
