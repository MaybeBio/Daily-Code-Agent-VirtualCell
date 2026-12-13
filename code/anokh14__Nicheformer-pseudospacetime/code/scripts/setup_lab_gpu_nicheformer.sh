#!/usr/bin/env bash
set -euo pipefail

ENV_NAME="${1:-Anokh-Nicheformer}"
CUDA_RUNTIME="${CUDA_RUNTIME:-11.8}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

cd "$PROJECT_ROOT"

eval "$(conda shell.bash hook)"

if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
  echo "[info] conda env '$ENV_NAME' already exists"
else
  echo "[info] creating conda env '$ENV_NAME'"
  conda create -y -n "$ENV_NAME" -c conda-forge python=3.10 pip numpy\<2 pandas scipy anndata h5py
fi

echo "[info] installing CUDA-enabled PyTorch (CUDA runtime $CUDA_RUNTIME)"
conda install -y -n "$ENV_NAME" -c pytorch -c nvidia pytorch "pytorch-cuda=${CUDA_RUNTIME}"

echo "[info] installing Python dependencies"
conda run -n "$ENV_NAME" python -m pip install \
  "transformers>=4.39,<5" \
  "huggingface_hub>=0.23" \
  safetensors \
  sentencepiece \
  "bottleneck>=1.3.6" \
  numba

echo "[info] verifying PyTorch CUDA visibility"
conda run -n "$ENV_NAME" python -c "import torch; print('torch', torch.__version__); print('cuda_available', torch.cuda.is_available()); print('cuda_device_count', torch.cuda.device_count())"

if [ ! -d "$PROJECT_ROOT/models/Nicheformer" ]; then
  echo "[warn] models/Nicheformer was not found in this repo copy."
  echo "[warn] The full run script will try to download the model if internet is available."
fi

echo "[done] environment '$ENV_NAME' is ready"
echo "[next] run:"
echo "  conda run --no-capture-output -n \"$ENV_NAME\" python -c 'import torch; print(torch.cuda.is_available())'"
echo "  bash scripts/run_full_nanostring_lung_nicheformer.sh \"$ENV_NAME\" models/Nicheformer data/raw/nanostring_lung_annotated.h5ad data/processed/nicheformer/nanostring_lung_annotated_nicheformer 8 cuda"
