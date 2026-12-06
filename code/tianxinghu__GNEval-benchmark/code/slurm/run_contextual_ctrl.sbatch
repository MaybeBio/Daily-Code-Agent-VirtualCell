#!/bin/bash
#SBATCH --job-name=ctxctrl
#SBATCH --partition=encore-gpu
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --mail-type=FAIL

# Re-extract contextual embeddings / attention on the control-only subsample.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch slurm/<script>.sbatch" >&2; exit 1; }

MODEL=${1:?model name required}
DATASETS=${2:-adamson,endothelial,GWCD4i,MOLM-13,norman,replogle_k562_essential,replogle_rpe1_essential,SARS-CoV-2,Schmidt2022_CRISPRa_Perturbseq,Drager2021_neuron,Leng2021_neuron,Tian2020,Tian2020_CRISPRa,WholeBrain_ExcitatoryNeuron}
SUBSAMPLE=subsample_ctrl1000

ENVS=/projects/compbio/users/thu66/envs
case "$MODEL" in
  scgpt)        PY=$ENVS/sc_foundation_evals/bin/python; SCRIPT=models/scGPT/contextual_attention.py ;;
  geneformer)   PY=$ENVS/sc_foundation_evals/bin/python; SCRIPT=models/Geneformer/contextual_attention.py ;;
  scfoundation) PY=$ENVS/sc_foundation_evals/bin/python; SCRIPT=models/scFoundation/contextual_attention.py ;;
  genecompass)  PY=$ENVS/sc_foundation_evals/bin/python; SCRIPT=models/GeneCompass/contextual_attention.py ;;
  regformer)    PY=$ENVS/regformer/bin/python;           SCRIPT=models/RegFormer/contextual_embedding.py
                export LD_LIBRARY_PATH=$ENVS/regformer/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} ;;
  scprint)      PY=$ENVS/scprint/bin/python;             SCRIPT=models/scPRINT/contextual_attention.py
                # lamin cannot create ~/.lamin; point it at the panfs settings
                export LAMIN_SETTINGS_DIR=/panfs/compbio/users/thu66/lamin ;;
  *) echo "unknown model: $MODEL" >&2; exit 2 ;;
esac

echo "Host: $(hostname)  GPU: ${CUDA_VISIBLE_DEVICES:-unset}"
echo "Model: $MODEL   Subsample: $SUBSAMPLE"
echo "Start: $(date)"
$PY -u "$SCRIPT" --datasets "$DATASETS" --subsample "$SUBSAMPLE"
echo "End: $(date)"
