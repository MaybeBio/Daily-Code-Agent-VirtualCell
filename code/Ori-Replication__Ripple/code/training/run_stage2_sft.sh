#!/usr/bin/env bash
# Ripple Stage 2: Dual-Modality Reasoning-Trace SFT with Knowledge Replay (4,076 examples, 1 epoch)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"

STAGE1_MODEL="${STAGE1_MODEL:-$ROOT_DIR/outputs/ripple_9b_stage1}"
OUTPUT_DIR="${OUTPUT_DIR:-$ROOT_DIR/outputs/ripple_9b_stage2}"
NPROC="${NPROC:-4}"

torchrun --nproc_per_node="$NPROC" "$SCRIPT_DIR/run_sft_fsdp.py" \
  --model_path "$STAGE1_MODEL" \
  --train_parquet "$ROOT_DIR/data/sft/sft_stage2_dual_modality.parquet" \
  --output_dir "$OUTPUT_DIR" \
  --bucket_len 2368 \
  --epochs 1 \
  --global_batch_size 16 \
  --micro_batch_size 2 \
  --lr 1e-5 \
  --warmup_ratio 0.05 \
  "$@"
