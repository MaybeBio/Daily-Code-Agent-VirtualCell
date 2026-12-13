#!/bin/zsh
set -euo pipefail

ENV_NAME="${1:-nicheformer-local}"
MODEL_DIR="${2:-models/Nicheformer}"
INPUT_H5AD="${3:-data/raw/nanostring_lung_annotated.h5ad}"
OUTPUT_PREFIX="${4:-data/processed/nicheformer/nanostring_lung_annotated_nicheformer}"

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

cd "$PROJECT_ROOT"

conda env create -f env/environment.nicheformer.yml -n "$ENV_NAME" || conda env update -f env/environment.nicheformer.yml -n "$ENV_NAME"

eval "$(conda shell.zsh hook)"
conda activate "$ENV_NAME"

python scripts/run_local_nichformer.py \
  --input "$INPUT_H5AD" \
  --model-dir "$MODEL_DIR" \
  --output-prefix "$OUTPUT_PREFIX" \
  --counts-layer raw \
  --technology-mean-out "${OUTPUT_PREFIX}_technology_mean.npy"
