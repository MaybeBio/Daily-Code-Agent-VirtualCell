#!/usr/bin/env bash
# Download the data, run the model and score it, keeping every file inside
# this project folder (the model goes to data/hf, not the shared ~/.cache).
#
#   bash scripts/run_quick.sh                      # 2B, iCCA, 200 cells per type
#   bash scripts/run_quick.sh results/all.csv --cancer-type all --max-cells-per-type 0
#
# The first argument, if it ends in .csv, is the predictions file. Everything
# after it is passed to 02_predict.py.
set -euo pipefail
cd "$(dirname "$0")/.."
export HF_HOME="$PWD/data/hf"
PY=.venv/bin/python

OUT=results/predictions.csv
if [[ "${1:-}" == *.csv ]]; then
    OUT="$1"
    shift
fi

[ -f data/gse125449.h5ad ] || "$PY" scripts/01_download.py
echo "STEP predict $(date +%T)"
"$PY" scripts/02_predict.py --out "$OUT" "$@"
echo "STEP evaluate $(date +%T)"
"$PY" scripts/03_evaluate.py --predictions "$OUT"
echo "ALL_DONE $(date +%T)"
