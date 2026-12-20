#!/bin/zsh
set -euo pipefail

ENV_NAME="${1:-nicheformer-local}"
MODEL_DIR="${2:-models/Nicheformer}"
INPUT_H5AD="${3:-data/raw/nanostring_lung_annotated.h5ad}"
OUTPUT_PREFIX="${4:-data/processed/nicheformer/nanostring_lung_annotated_nicheformer}"
BATCH_SIZE="${5:-8}"
DEVICE="${6:-auto}"

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

cd "$PROJECT_ROOT"
mkdir -p "$(dirname "$OUTPUT_PREFIX")"

conda run --no-capture-output -n "$ENV_NAME" python scripts/run_local_nichformer.py \
  --input "$INPUT_H5AD" \
  --model-dir "$MODEL_DIR" \
  --output-prefix "$OUTPUT_PREFIX" \
  --counts-layer raw \
  --technology-mean-out "${OUTPUT_PREFIX}_technology_mean.npy" \
  --batch-size "$BATCH_SIZE" \
  --device "$DEVICE" \
  --h5ad-output auto
