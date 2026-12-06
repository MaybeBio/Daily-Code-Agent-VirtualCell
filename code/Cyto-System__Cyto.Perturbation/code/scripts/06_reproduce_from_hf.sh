#!/usr/bin/env bash
set -euo pipefail

# 06_reproduce_from_hf.sh — One-command CPU reproduction of Table 1 & Table A2
# using pretrained weights from Hugging Face (KassdinZheng/Cyto.Perturbation)
# and official PerturbQA test splits (https://github.com/Genentech/PerturbQA).
#
# Usage:
#   bash scripts/06_reproduce_from_hf.sh
# Optional environment variables:
#   DATA_ROOT=./data  OUT_ROOT=./repro_outputs  HF_REPO=KassdinZheng/Cyto.Perturbation  RELAY_THREADS=8

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_ROOT="${DATA_ROOT:-./data}"
OUT_ROOT="${OUT_ROOT:-./repro_outputs/perturbqa_hf}"
HF_REPO="${HF_REPO:-KassdinZheng/Cyto.Perturbation}"
PYTHON_BIN="${PYTHON_BIN:-python3}"
THREADS="${RELAY_THREADS:-8}"

mkdir -p "${DATA_ROOT}" "${OUT_ROOT}"

echo "=== [Step 1/4] Checking Python environment ==="
PYTHON_BIN="${PYTHON_BIN}" RELAY_THREADS="${THREADS}" bash "${SCRIPT_DIR}/00_env_check.sh"

echo "=== [Step 2/4] Downloading official PerturbQA split CSVs ==="
DATA_ROOT="${DATA_ROOT}" bash "${SCRIPT_DIR}/01_download_public_data.sh" --splits

echo "=== [Step 3/4] Downloading & SHA-256 verifying RELAY PerturbQA checkpoint ==="
"${PYTHON_BIN}" -m relay download \
  --checkpoint perturbqa-samecell-v1 \
  --repo-id "${HF_REPO}" \
  --output "${DATA_ROOT}/weights"

MODEL_DIR="${DATA_ROOT}/weights/perturbqa-samecell-v1"
"${PYTHON_BIN}" -m relay verify-manifest --model-root "${MODEL_DIR}"

echo "=== [Step 4/4] Evaluating all 116,041 DE + 16,208 DIR queries (Table 1 & Table A2) ==="
"${PYTHON_BIN}" "${SCRIPT_DIR}/02_eval_perturbqa.py" \
  --model-root "${MODEL_DIR}" \
  --data-root "${DATA_ROOT}/PerturbQA" \
  --threads "${THREADS}" \
  --bootstrap 2000 \
  --check-manuscript-targets \
  --save-preds-dir "${OUT_ROOT}/predictions" \
  --report-out "${OUT_ROOT}/table1_report.json"

echo "[06_reproduce_from_hf] Reproduction PASSED! Full report: ${OUT_ROOT}/table1_report.json"
