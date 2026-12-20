#!/bin/bash
# E1 pipeline for one CELLxGENE h5ad: prep -> UCE -> score (PCA50 / RP50 / UCE).
# usage: gb_e1_one.sh <cxg.h5ad> <species: human|mouse> <tag> [max_cells]
set -eu
export PATH=/root/miniconda3/bin:$PATH
ROOT=/root/autodl-tmp/gb
SRC=$(readlink -f "$1"); SP=$2; TAG=$3; MAX=${4:-0}
PREP=$ROOT/data/prep/$TAG.h5ad
OUT=$ROOT/work/uce_$TAG
JSON=$ROOT/work/e1_$TAG.json

if [ ! -f "$PREP" ]; then
  echo "== prep $TAG"
  python3 "$ROOT/gb_prep_cellxgene.py" "$SRC" "$PREP" ${MAX:+$MAX}
fi

if [ ! -f "$OUT/${TAG}_uce_adata.h5ad" ]; then
  echo "== uce $TAG"
  bash "$ROOT/gb_run_uce.sh" "$PREP" "$SP" "$TAG"
else
  echo "== uce $TAG already done"
fi

echo "== score $TAG"
python3 "$ROOT/uce_eval2.py" "$OUT/${TAG}_uce_adata.h5ad" "$PREP" "$JSON"
echo "== done $TAG -> $JSON"
