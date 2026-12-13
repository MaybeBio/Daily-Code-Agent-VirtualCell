#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"

export HF_ENDPOINT="${HF_ENDPOINT:-https://hf-mirror.com}"
MODEL_DIR="${MODEL_DIR:-/root/autodl-tmp/models/Geneformer-V2-104M}"
PY="${PY:-python}"

echo "== 0. environment =="
"$PY" code/env_check.py

if [ ! -f "$MODEL_DIR/model.safetensors" ]; then
  echo "== Geneformer V2-104M weights missing, downloading via hf-mirror =="
  "$PY" code/download_model.py --dest "$(dirname "$MODEL_DIR")"
fi

echo "== M1. donor-count scaling ablation (n = 6 / 20 / 50) =="
"$PY" code/exp_donor_scaling.py --model_dir "$MODEL_DIR" --out outputs

echo "== M2. scGPT_human external 5-fold fine-tuning =="
"$PY" code/exp_scgpt_ext_ft.py --model_dir scgpt_weights --out outputs

echo "== done =="
ls -lh outputs
