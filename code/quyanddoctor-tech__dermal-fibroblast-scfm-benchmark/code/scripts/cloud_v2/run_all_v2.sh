#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"

export HF_ENDPOINT="${HF_ENDPOINT:-https://hf-mirror.com}"
MODEL_DIR="${MODEL_DIR:-/root/autodl-tmp/models/Geneformer-V2-104M}"
PY="${PY:-python}"

echo "== 0. environment =="
"$PY" code/env_check.py

if [ ! -f "$MODEL_DIR/model.safetensors" ]; then
  echo "== model weights missing, downloading =="
  "$PY" code/download_model.py --dest "$(dirname "$MODEL_DIR")"
fi

echo "== 1. GSE163973 5-donor full refit (Geneformer V2-FT) =="
"$PY" code/exp1_refit5.py --model_dir "$MODEL_DIR" --out outputs

echo "== 2a. GSE195452 scVI + LR (5-fold, leak-free) =="
"$PY" code/exp2a_scvi.py --out outputs

echo "== 2b. GSE195452 Geneformer V2-FT (5-fold, dynamic padding, max_len=1024) =="
"$PY" code/exp2b_gf_ft.py --model_dir "$MODEL_DIR" --out outputs

echo "== done =="
ls -lh outputs
