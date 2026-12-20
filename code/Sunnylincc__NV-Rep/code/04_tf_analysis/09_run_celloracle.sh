#!/usr/bin/env bash
# Step 9 (WSL Ubuntu). Install CellOracle (first time only) and run the virtual knockout.
#
# Usage, in the Ubuntu (WSL) terminal:
#     bash 09_run_celloracle.sh
#
# The CellOracle environment is separate from nvrep and from the pySCENIC environment.
# Versions below were tested together: Python 3.10, celloracle 0.20.0, numpy 1.26,
# pandas 1.5.3, setuptools < 70 (velocyto must be built before celloracle).
set -euo pipefail

PROJ=${RGC_TF_ROOT:-$(cd "$(dirname "$0")" && pwd)}
ENV=$HOME/celloracle_env

if [ ! -x "$ENV/bin/python" ] || ! "$ENV/bin/python" -c "import celloracle" 2>/dev/null; then
  echo "== installing CellOracle (first time only, ~10 min)"
  command -v curl >/dev/null || sudo apt-get install -y curl
  command -v gcc  >/dev/null || sudo apt-get install -y build-essential
  command -v uv   >/dev/null || curl -LsSf https://astral.sh/uv/install.sh | sh
  export PATH="$HOME/.local/bin:$PATH"
  uv python install 3.10
  uv venv -p 3.10 "$ENV"
  uv pip install -p "$ENV/bin/python" "numpy<2" cython "setuptools<70" wheel
  uv pip install -p "$ENV/bin/python" --no-build-isolation velocyto
  uv pip install -p "$ENV/bin/python" celloracle "numpy<2" "setuptools<70"
fi
"$ENV/bin/python" -c "import celloracle as co; print('CellOracle', co.__version__)" 2>/dev/null | tail -1

echo "== virtual knockout started $(date)  (roughly 30-90 min)"
cd "$PROJ"
"$ENV/bin/python" 09_celloracle_ko.py 2>&1 | grep -v -E "it/s\]|%\|" | tee results_09_log.txt
echo "== done $(date). Figures and tables: $PROJ/results/09_celloracle_ko"
