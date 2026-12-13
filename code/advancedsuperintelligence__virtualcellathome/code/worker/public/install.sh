#!/usr/bin/env bash
# VirtualCellAtHome -- 1-Paste macOS & Linux Bootstrap & GPU Worker Launcher
#
# Safe to run from ANY directory. Automatically clones VirtualCellAtHome into
# ~/virtualcellathome (unless already inside a checkout), detects your GPU / Apple Silicon /
# CPU tier via client/detect_hardware.py, prepares an isolated .venv, and starts your run.
#
# Inspect source anytime:
#   https://virtualcellathome.advancedsuperintelligence.workers.dev/install.sh
#   https://github.com/advancedsuperintelligence/virtualcellathome
# License: 0BSD (code) | Maintained by @advancedsuperintelligence

set -euo pipefail

REPO_URL="https://github.com/advancedsuperintelligence/virtualcellathome.git"
API_URL="https://virtualcellathome.advancedsuperintelligence.workers.dev"
HANDLE=""
MODE="logit-screen"
DURATION="10m"
BATCH_SIZE="4"
INSTALL_DIR=""
TASK_ID=""
BLOCK_ID=""
DRUG=""
CELL="A549"
DOSE_UM="0.5"
CHECK_ONLY="0"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --handle)      HANDLE="${2:-}"; shift 2 ;;
    --mode)        MODE="${2:-logit-screen}"; shift 2 ;;
    --duration)    DURATION="${2:-10m}"; shift 2 ;;
    --batch-size)  BATCH_SIZE="${2:-4}"; shift 2 ;;
    --api-url)     API_URL="${2:-$API_URL}"; shift 2 ;;
    --install-dir) INSTALL_DIR="${2:-}"; shift 2 ;;
    --task-id)     TASK_ID="${2:-}"; shift 2 ;;
    --block-id)    BLOCK_ID="${2:-}"; shift 2 ;;
    --drug)        DRUG="${2:-}"; shift 2 ;;
    --cell)        CELL="${2:-A549}"; shift 2 ;;
    --dose-um)     DOSE_UM="${2:-0.5}"; shift 2 ;;
    --check-only)  CHECK_ONLY="1"; shift ;;
    *) shift ;;
  esac
done

echo "========================================================================"
echo "  VirtualCellAtHome -- 1-Paste Launcher (@advancedsuperintelligence)"
echo "========================================================================"

echo ""
echo "==> [1/4] Checking VirtualCellAtHome workspace..."
if [[ -n "$INSTALL_DIR" ]]; then
  REPO_DIR="$INSTALL_DIR"
elif [[ -f "./client/virtualcell_worker.py" ]]; then
  REPO_DIR="$(pwd)"
else
  REPO_DIR="$HOME/virtualcellathome"
fi

if [[ ! -f "$REPO_DIR/client/virtualcell_worker.py" ]]; then
  if [[ "$CHECK_ONLY" == "1" ]]; then
    echo "    [!] Workspace not present yet at $REPO_DIR (would clone in normal mode)."
  else
    if command -v git >/dev/null 2>&1; then
      git clone --depth 1 "$REPO_URL" "$REPO_DIR"
    else
      echo "    [!] git not found -- downloading source tarball..."
      mkdir -p "$REPO_DIR"
      curl -fsSL "https://github.com/advancedsuperintelligence/virtualcellathome/archive/refs/heads/main.tar.gz" \
        | tar -xz --strip-components=1 -C "$REPO_DIR"
    fi
    echo "    [OK] Downloaded VirtualCellAtHome to $REPO_DIR"
  fi
else
  echo "    [OK] Found workspace: $REPO_DIR"
fi

[[ -d "$REPO_DIR" ]] && cd "$REPO_DIR"

echo ""
echo "==> [2/4] Detecting local GPU / Apple Silicon / CPU hardware..."
PROBE_PY=""
for cand in "$REPO_DIR/.venv/bin/python" python3.12 python3.11 python3.13 python3.10 python3 python; do
  if command -v "$cand" >/dev/null 2>&1 || [[ -x "$cand" ]]; then
    PROBE_PY="$cand"
    break
  fi
done

TIER="unknown"
GPU_NAME=""
if [[ -n "$PROBE_PY" && -f "$REPO_DIR/client/detect_hardware.py" ]]; then
  HW_JSON="$("$PROBE_PY" "$REPO_DIR/client/detect_hardware.py" --json --no-torch-fallback 2>/dev/null || true)"
  if [[ -n "$HW_JSON" ]]; then
    TIER="$(printf '%s' "$HW_JSON" | "$PROBE_PY" -c "import json,sys; d=json.load(sys.stdin); print(d.get('tier','unknown'))" 2>/dev/null || echo unknown)"
    GPU_NAME="$(printf '%s' "$HW_JSON" | "$PROBE_PY" -c "import json,sys; d=json.load(sys.stdin); g=(d.get('hardware') or {}).get('primary_cuda_gpu') or {}; print(g.get('name',''))" 2>/dev/null || true)"
    echo "    [OK] Detected tier: $TIER ${GPU_NAME:+($GPU_NAME)}"
  fi
fi

if [[ "$TIER" == "cuda_16gb_to_23gb" && "$BATCH_SIZE" -gt 2 ]]; then
  echo "    [!] 16-23 GB GPU detected -- adjusting batch size from $BATCH_SIZE to 2."
  BATCH_SIZE="2"
fi

echo ""
echo "==> [3/4] Preparing Python environment..."
VENV_PY="$REPO_DIR/.venv/bin/python"

pick_compat_py() {
  for cand in "$VENV_PY" python3.12 python3.11 python3.13 python3.10 python3; do
    if command -v "$cand" >/dev/null 2>&1 || [[ -x "$cand" ]]; then
      if "$cand" -c "import sys; assert (3,10) <= sys.version_info[:2] <= (3,13)" >/dev/null 2>&1; then
        echo "$cand"
        return 0
      fi
    fi
  done
  return 1
}

if [[ "$TIER" == "apple_silicon_16gb_plus" ]]; then
  echo "    [OK] Apple Silicon (>= 16 GB) detected -- Community Beta MLX Speedrun canary."
  echo "    Attribution: MLX fixes adapted from robert-mcdermott/cellgemma-mlx (Apache-2.0) & shamsburki/organtox-nam (MIT)."
  if [[ "$CHECK_ONLY" == "1" ]]; then
    echo "    [OK] CheckOnly complete (would run client/speedrun_portable.py --backend mlx --canary-only)."
    exit 0
  fi
  if [[ ! -x "$VENV_PY" ]]; then
    if command -v uv >/dev/null 2>&1; then
      uv venv --python 3.12 "$REPO_DIR/.venv"
    else
      BASE_PY="$(pick_compat_py || echo python3)"
      "$BASE_PY" -m venv "$REPO_DIR/.venv"
    fi
  fi
  if ! "$VENV_PY" -c "import mlx, mlx_lm" >/dev/null 2>&1; then
    if command -v uv >/dev/null 2>&1; then
      uv pip install --python "$VENV_PY" mlx mlx-lm huggingface-hub numpy
    else
      "$VENV_PY" -m pip install --upgrade pip
      "$VENV_PY" -m pip install mlx mlx-lm huggingface-hub numpy
    fi
  fi
  exec "$VENV_PY" "$REPO_DIR/client/speedrun_portable.py" --backend mlx --canary-only
fi

if [[ "$TIER" != "cuda_24gb_plus" && "$TIER" != "cuda_16gb_to_23gb" && "$TIER" != "unknown" ]]; then
  echo "    [!] No NVIDIA CUDA GPU >= 16 GB VRAM detected (tier: $TIER)."
  echo "    Try instant No-GPU runs in your browser: $API_URL/studio"
  echo "    Or CPU Community Beta canary: python3 client/speedrun_portable.py --backend llamacpp --canary-only"
  exit 0
fi

RUN_PY=""
for cand in "$VENV_PY" "${VIRTUAL_ENV:+$VIRTUAL_ENV/bin/python}" "${CONDA_PREFIX:+$CONDA_PREFIX/bin/python}" python3.12 python3.11 python3.13 python3.10 python3; do
  [[ -z "$cand" ]] && continue
  if (command -v "$cand" >/dev/null 2>&1 || [[ -x "$cand" ]]) && \
     "$cand" -c "import torch, transformers; assert torch.cuda.is_available()" >/dev/null 2>&1; then
    RUN_PY="$cand"
    echo "    [OK] Reusing ready CUDA PyTorch environment: $RUN_PY"
    break
  fi
done

if [[ -z "$RUN_PY" ]]; then
  if [[ "$CHECK_ONLY" == "1" ]]; then
    echo "    [OK] CheckOnly complete -- would create .venv and install CUDA PyTorch + requirements.txt."
    exit 0
  fi
  if [[ ! -x "$VENV_PY" ]]; then
    if command -v uv >/dev/null 2>&1; then
      uv venv --python 3.12 "$REPO_DIR/.venv"
    else
      BASE_PY="$(pick_compat_py || true)"
      if [[ -z "$BASE_PY" ]]; then
        echo "    [X] PyTorch CUDA requires Python 3.10-3.13 (or uv). Install uv: curl -LsSf https://astral.sh/uv/install.sh | sh"
        exit 1
      fi
      "$BASE_PY" -m venv "$REPO_DIR/.venv"
    fi
  fi
  RUN_PY="$VENV_PY"
  TORCH_IDX="https://download.pytorch.org/whl/cu126"
  if echo "$GPU_NAME" | grep -qiE "RTX[[:space:]]*50|Blackwell|B100|B200"; then
    TORCH_IDX="https://download.pytorch.org/whl/cu128"
  fi
  if command -v uv >/dev/null 2>&1; then
    uv pip install --python "$RUN_PY" torch --index-url "$TORCH_IDX"
    uv pip install --python "$RUN_PY" -r "$REPO_DIR/client/requirements.txt"
  else
    "$RUN_PY" -m pip install --upgrade pip
    "$RUN_PY" -m pip install torch --index-url "$TORCH_IDX"
    "$RUN_PY" -m pip install -r "$REPO_DIR/client/requirements.txt"
  fi
fi

echo ""
echo "==> [4/4] Launching VirtualCellAtHome worker..."
CLEAN_HANDLE="$(printf '%s' "$HANDLE" | tr -cd 'a-zA-Z0-9._-')"
if [[ -z "$CLEAN_HANDLE" || "$CLEAN_HANDLE" == "your-handle" ]]; then
  if [[ "$CHECK_ONLY" == "1" || ! -t 0 ]]; then
    CLEAN_HANDLE="anonymous"
  else
    read -r -p "    Public volunteer handle for leaderboard credit (Enter for anonymous): " ENTERED || true
    CLEAN_HANDLE="$(printf '%s' "${ENTERED:-}" | tr -cd 'a-zA-Z0-9._-')"
    [[ -z "$CLEAN_HANDLE" ]] && CLEAN_HANDLE="anonymous"
  fi
fi

ARGS=("$REPO_DIR/client/virtualcell_worker.py" --api-url "$API_URL" --handle "$CLEAN_HANDLE" --mode "$MODE" --batch-size "$BATCH_SIZE")
[[ "$MODE" == "logit-screen" ]] && ARGS+=(--duration "$DURATION")
[[ -n "$TASK_ID" ]] && ARGS+=(--task-id "$TASK_ID")
[[ -n "$BLOCK_ID" ]] && ARGS+=(--block-id "$BLOCK_ID")
[[ -n "$DRUG" ]] && ARGS+=(--drug "$DRUG" --cell "$CELL" --dose-um "$DOSE_UM")

echo "    Command: $RUN_PY ${ARGS[*]}"
if [[ "$CHECK_ONLY" == "1" ]]; then
  echo "    [OK] CheckOnly mode complete."
  exit 0
fi

exec "$RUN_PY" "${ARGS[@]}"
