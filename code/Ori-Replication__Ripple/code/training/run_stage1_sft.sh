#!/usr/bin/env bash
# Ripple Stage 1: Relational Biological Knowledge SFT (11,604 examples, 2 epochs)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"

BASE_MODEL="${BASE_MODEL:-Qwen/Qwen3.5-9B}"
OUTPUT_DIR="${OUTPUT_DIR:-$ROOT_DIR/outputs/ripple_9b_stage1}"
NPROC="${NPROC:-4}"

torchrun --nproc_per_node="$NPROC" "$SCRIPT_DIR/run_sft_fsdp.py" \
  --model_path "$BASE_MODEL" \
  --train_parquet "$ROOT_DIR/data/sft/sft_stage1_world_knowledge.parquet" \
  --output_dir "$OUTPUT_DIR" \
  --bucket_len 704 \
  --epochs 2 \
  --global_batch_size 32 \
  --micro_batch_size 4 \
  --lr 1.5e-5 \
  --warmup_ratio 0.05 \
  "$@"
