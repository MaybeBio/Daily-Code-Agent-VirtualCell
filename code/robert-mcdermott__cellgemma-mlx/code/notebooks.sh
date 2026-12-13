#!/bin/bash
# Open the example notebooks in JupyterLab, using this project's Python environment.
source "$(dirname "$0")/scripts/lib.sh"
if [ ! -x "$ROOT/.venv/bin/jupyter-lab" ]; then
  echo "Run ./setup.sh first." >&2
  exit 1
fi
exec "$ROOT/.venv/bin/jupyter-lab" "${@:-notebooks/01_quickstart.ipynb}"
