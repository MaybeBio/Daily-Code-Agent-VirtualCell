#!/bin/bash
#SBATCH --job-name=subsweep
#SBATCH --partition=encore-gpu
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --mail-type=FAIL

# Run one model's contextual extraction at every subsample size.

set -euo pipefail
ROOT="$SLURM_SUBMIT_DIR"
[ -f "$ROOT/eval/pert_val.py" ] || { echo "submit from the repo root: sbatch slurm/<script>.sbatch" >&2; exit 1; }
cd "$ROOT"

MODEL=${1:?usage: sbatch slurm/run_subsample_sweep.sbatch <model> [sizes] [datasets]}
SIZES=${2:-250,500,2000,4000}
DATASETS=${3:-}

ENVS=/projects/compbio/users/thu66/envs
case "$MODEL" in
  scgpt)        PYBIN=$ENVS/sc_foundation_evals/bin/python; SCRIPT=models/scGPT/contextual_attention.py ;;
  geneformer)   PYBIN=$ENVS/sc_foundation_evals/bin/python; SCRIPT=models/Geneformer/contextual_attention.py ;;
  genecompass)  PYBIN=$ENVS/sc_foundation_evals/bin/python; SCRIPT=models/GeneCompass/contextual_attention.py ;;
  scfoundation) PYBIN=$ENVS/sc_foundation_evals/bin/python; SCRIPT=models/scFoundation/contextual_attention.py ;;
  regformer)    PYBIN=$ENVS/regformer/bin/python;           SCRIPT=models/RegFormer/contextual_embedding.py
                export LD_LIBRARY_PATH=$ENVS/regformer/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} ;;
  scprint)      PYBIN=$ENVS/scprint/bin/python;             SCRIPT=models/scPRINT/contextual_attention.py
                export LAMIN_SETTINGS_DIR=/panfs/compbio/users/thu66/lamin
                cd "$ROOT/models/scPRINT" ;;
  *) echo "unknown model: $MODEL" >&2; exit 2 ;;
esac

echo "Host: $(hostname)  GPU: ${CUDA_VISIBLE_DEVICES:-unset}"
echo "Model: $MODEL  ($SCRIPT)"
echo "Sizes: $SIZES   Datasets: ${DATASETS:-<all 17>}"
echo "Start: $(date)"

for N in ${SIZES//,/ }; do
  echo "=== n=$N  $(date) ==="
  $PYBIN -u "$ROOT/$SCRIPT" --subsample "$N" --datasets "$DATASETS"
done

echo "End: $(date)"
