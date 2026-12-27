#!/usr/bin/env bash
if [ -z "${BASH_VERSION:-}" ]; then
  exec /usr/bin/env bash "$0" "$@"
fi
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# Prevent local proxy tools from hijacking 127.0.0.1 API / Ollama requests on macOS/Linux
unset HTTP_PROXY HTTPS_PROXY ALL_PROXY http_proxy https_proxy all_proxy
export NO_PROXY="127.0.0.1,localhost"
export no_proxy="127.0.0.1,localhost"

# macOS / cross-platform OpenMP, Apple Silicon MPS fallback, and HDF5 locking safeguards
export KMP_DUPLICATE_LIB_OK="TRUE"
export PYTORCH_ENABLE_MPS_FALLBACK="1"
export HDF5_USE_FILE_LOCKING="FALSE"

if [ -n "${PYTHONPATH:-}" ]; then
  export PYTHONPATH="${SCRIPT_DIR}/src:${PYTHONPATH}"
else
  export PYTHONPATH="${SCRIPT_DIR}/src"
fi
export SCBRIDGE_ROOT="$SCRIPT_DIR"
export TORCH_HOME="$SCRIPT_DIR/.cache/torch"
export HF_HOME="$SCRIPT_DIR/.cache/hf"
export MPLCONFIGDIR="$SCRIPT_DIR/.cache/matplotlib"
export NUMBA_CACHE_DIR="$SCRIPT_DIR/.cache/numba"
export XDG_CACHE_HOME="$SCRIPT_DIR/.cache"

USER_PORT="${PORT:-}"
export PORT="${PORT:-8000}"
export SCBRIDGE_OPEN_BROWSER=1

if [ -x ".venv/bin/python" ]; then
  PY=".venv/bin/python"
elif command -v python3 >/dev/null 2>&1; then
  PY="python3"
elif command -v python >/dev/null 2>&1; then
  PY="python"
else
  echo "[ERROR] 未找到 Python 3 环境，请先创建 .venv 并安装依赖。"
  exit 1
fi

if ! "$PY" -c "import scbridge_fm, torch, anndata, numpy, scipy, sklearn, umap, httpx, fastapi, uvicorn" >/dev/null 2>&1; then
  echo "[ERROR] 缺少运行依赖 ($PY)，请先执行: pip install -r requirements.txt && pip install --no-deps -e ."
  exit 1
fi

if [ -z "$USER_PORT" ]; then
  FREE_PORT="$("$PY" -c '
import socket, sys
for p in range(8000, 8011):
    s = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    try:
        s.bind(("127.0.0.1", p))
        sys.stdout.write(str(p))
        break
    except OSError:
        pass
    finally:
        s.close()
')"
  if [ -n "$FREE_PORT" ]; then
    if [ "$FREE_PORT" != "$PORT" ]; then
      echo "[Notice] 默认端口 ${PORT} 已被占用，已自动切换至空闲端口 ${FREE_PORT}。"
    fi
    export PORT="$FREE_PORT"
  fi
fi

if ! ls checkpoints/scbridge_*.pt >/dev/null 2>&1; then
  echo "[Notice] 未检测到可用权重文件 (checkpoints/scbridge_*.pt)。"
  echo "         可运行: $PY scripts/download_weights.py --repo mi1tsu1ki/Bioinformatics --tag v0.1.0"
  echo "         Tab 4 离线知识库与 Tab 5 实验看板仍可直接浏览。"
fi

echo "========================================================"
echo "  scBridge-FM 单细胞基因基础模型交互工作台"
echo "  访问地址: http://127.0.0.1:${PORT}"
echo "========================================================"
exec "$PY" -m uvicorn app.server:app --host 127.0.0.1 --port "$PORT"
