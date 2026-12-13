#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# Prevent local proxy tools from hijacking 127.0.0.1 API / Ollama requests on macOS/Linux
unset HTTP_PROXY HTTPS_PROXY ALL_PROXY http_proxy https_proxy all_proxy

export SCBRIDGE_ROOT="$SCRIPT_DIR"
export TORCH_HOME="$SCRIPT_DIR/.cache/torch"
export HF_HOME="$SCRIPT_DIR/.cache/hf"
export MPLCONFIGDIR="$SCRIPT_DIR/.cache/matplotlib"
export NUMBA_CACHE_DIR="$SCRIPT_DIR/.cache/numba"
export PORT="${PORT:-8000}"
export SCBRIDGE_OPEN_BROWSER=1

if [[ -x ".venv/bin/python" ]]; then
  PY=".venv/bin/python"
elif command -v python3 >/dev/null 2>&1; then
  PY="python3"
else
  echo "[ERROR] 未找到 Python 3 环境，请先创建 .venv 并安装依赖。"
  exit 1
fi

echo "========================================================"
echo "  scBridge-FM 单细胞基因基础模型交互工作台"
echo "  访问地址: http://127.0.0.1:${PORT}"
echo "========================================================"
exec "$PY" -m uvicorn app.server:app --host 127.0.0.1 --port "$PORT"
