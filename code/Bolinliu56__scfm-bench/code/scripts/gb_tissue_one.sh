#!/bin/bash
# One tissue -> prep -> UCE -> score. Waits for nothing; designed for sequential runs.
# usage: gb_tissue_one.sh <src.h5ad> <tissue> <tag> <n_cells> <species> [label_col]
set -u
export PATH=/root/miniconda3/bin:$PATH
ROOT=/root/autodl-tmp/gb
SRC=$(readlink -f "$1"); TIS=$2; TAG=$3; N=${4:-15000}; SP=${5:-mouse}; COL=${6:-tissue}
RAW=$ROOT/data/split/$TAG.h5ad
PREP=$ROOT/data/prep/$TAG.h5ad
mkdir -p "$ROOT/data/split" "$ROOT/work" "$ROOT/logs"

if [ ! -f "$RAW" ]; then
  python3 "$ROOT/gb_subset_tissue.py" "$SRC" "$TIS" "$RAW" "$N" "$COL" || exit 3
fi
if [ ! -f "$PREP" ]; then
  python3 "$ROOT/gb_prep_cellxgene.py" "$RAW" "$PREP" "$N" >> "$ROOT/logs/${TAG}.prep.log" 2>&1 || exit 4
fi
if [ ! -f "$ROOT/work/uce_$TAG/${TAG}_uce_adata.h5ad" ]; then
  bash "$ROOT/gb_run_uce.sh" "$PREP" "$SP" "$TAG" > "$ROOT/logs/${TAG}.uce.log" 2>&1 || exit 5
fi
if [ ! -f "$ROOT/work/e1_$TAG.json" ]; then
  python3 "$ROOT/uce_eval2.py" "$ROOT/work/uce_$TAG/${TAG}_uce_adata.h5ad" "$PREP" "$ROOT/work/e1_$TAG.json" \
    > "$ROOT/logs/${TAG}.eval.log" 2>&1 || exit 6
fi
echo "done $TAG $(stat -c %s "$ROOT/work/e1_$TAG.json") bytes"
