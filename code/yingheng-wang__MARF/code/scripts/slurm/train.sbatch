#!/bin/bash
#SBATCH --job-name=marf_train
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.out

set -euo pipefail
export PYTHONUNBUFFERED=1

mkdir -p logs

PYTHON_BIN="${PYTHON_BIN:-python}"
PRESET="${PRESET:-marf_full}"
COHORTS="${COHORTS:-LUNG}"
ENCODER="${ENCODER:-uni_v1_official}"
SOURCE_ROOT="${SOURCE_ROOT:-data/hest}"
EMBED_ROOT="${EMBED_ROOT:-data/embeddings}"
OUTPUT_DIR="${OUTPUT_DIR:-runs}"
SEED="${SEED:-1}"
EXTRA_ARGS="${EXTRA_ARGS:-}"

echo "Node: $(hostname) | Start: $(date)"
echo "Preset: $PRESET | Cohorts: $COHORTS | Encoder: $ENCODER | Seed: $SEED"

"$PYTHON_BIN" train.py \
    --preset "$PRESET" \
    --cohorts $COHORTS \
    --encoder "$ENCODER" \
    --source-root "$SOURCE_ROOT" \
    --embed-root "$EMBED_ROOT" \
    --output-dir "$OUTPUT_DIR" \
    --seed "$SEED" \
    $EXTRA_ARGS

echo "End: $(date)"
