#!/usr/bin/env bash
set -euo pipefail

# 01_download_public_data.sh — Fetch official public benchmark splits and pretrained RELAY weights.
# Does NOT redistribute third-party datasets; downloads directly from upstream GitHub / Hugging Face.
#
# Usage:
#   DATA_ROOT=./data bash scripts/01_download_public_data.sh [--splits|--weights|--all]

DATA_ROOT="${DATA_ROOT:-./data}"
MODE="${1:---splits}"
HF_REPO="${HF_REPO:-KassdinZheng/Cyto.Perturbation}"
PYTHON_BIN="${PYTHON_BIN:-python3}"

mkdir -p "${DATA_ROOT}"

download_splits() {
  echo "=== [1] PerturbQA Official Split CSVs (https://github.com/Genentech/PerturbQA) ==="
  local dest="${DATA_ROOT}/PerturbQA"
  if [[ -d "${dest}/.git" ]]; then
    echo "[skip] ${dest} already cloned"
  else
    git clone --depth 1 https://github.com/Genentech/PerturbQA.git "${dest}"
  fi
  echo "[ok] PerturbQA repository ready at ${dest}"
}

download_weights() {
  echo "=== [2] Pretrained RELAY Checkpoints (Hugging Face: ${HF_REPO}) ==="
  "${PYTHON_BIN}" -m relay download --checkpoint perturbqa-samecell-v1 --repo-id "${HF_REPO}" --output "${DATA_ROOT}/weights"
  "${PYTHON_BIN}" -m relay download --checkpoint genetak-compounds-v1 --repo-id "${HF_REPO}" --output "${DATA_ROOT}/weights"
}

case "${MODE}" in
  --splits)  download_splits ;;
  --weights) download_weights ;;
  --all)
    download_splits
    download_weights
    ;;
  *)
    echo "Usage: $0 [--splits|--weights|--all]" >&2
    exit 2
    ;;
esac
