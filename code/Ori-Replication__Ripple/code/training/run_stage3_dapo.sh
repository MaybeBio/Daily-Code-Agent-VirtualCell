#!/usr/bin/env bash
# Ripple Stage 3: Unified Dual-Modality DAPO with Specificity-Aware Set Reward (60 steps)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"

MODEL_PATH="${MODEL_PATH:-$ROOT_DIR/outputs/ripple_9b_stage2}" \
TRAIN_FILE="${TRAIN_FILE:-$ROOT_DIR/data/rl/train_unified_gene_drug.parquet}" \
VAL_FILE="${VAL_FILE:-$ROOT_DIR/data/rl/val_unified_gene120_drug60.parquet}" \
REWARD_PATH="${REWARD_PATH:-$ROOT_DIR/training/reward_ripple.py}" \
DEG_V2_GENE_FREQ_FILE="${DEG_V2_GENE_FREQ_FILE:-$ROOT_DIR/data/metadata/v3_gene_freq_clean.json}" \
DEG_V3_DRUG_FREQ_FILE="${DEG_V3_DRUG_FREQ_FILE:-$ROOT_DIR/data/metadata/v3_drug_gene_freq_clean.json}" \
HGNC_GENE_FILE="${HGNC_GENE_FILE:-$ROOT_DIR/data/metadata/gene_with_protein_product.txt}" \
MAX_RESPONSE_LENGTH="${MAX_RESPONSE_LENGTH:-1536}" \
TOTAL_TRAINING_STEPS="${TOTAL_TRAINING_STEPS:-60}" \
PROJECT_NAME="${PROJECT_NAME:-ripple_dapo}" \
EXPERIMENT_NAME="${EXPERIMENT_NAME:-ripple_9b_dapo_$(date +%Y%m%d_%H%M%S)}" \
CKPT_DIR="${CKPT_DIR:-$ROOT_DIR/outputs/ripple_9b_stage3/$EXPERIMENT_NAME}" \
bash "$SCRIPT_DIR/run_dapo_core.sh" "$@"
