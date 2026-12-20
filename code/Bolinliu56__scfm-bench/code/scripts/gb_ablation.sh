#!/bin/bash
# Vocabulary-ablation sweep: for each fraction of the UCE vocabulary the model may see, rebuild the
# embedding and score it against a PCA / random-projection baseline that still sees all genes.
# usage: gb_ablation.sh <prep.h5ad> <species> <tag> <n_cells> [frac1 frac2 ...]
set -u
export PATH=/root/miniconda3/bin:$PATH
ROOT=/root/autodl-tmp/gb
PREP=$(readlink -f "$1"); SP=$2; TAG=$3; NC=${4:-12000}; shift 4 || true
FRACS=${*:-1.0 0.75 0.5 0.25 0.1}
FULL=$ROOT/work/uce_$TAG/${TAG}_uce_adata.h5ad
[ -f "$FULL" ] || { echo "need full-coverage run first: $FULL"; exit 1; }

for F in $FRACS; do
  T=$(echo "$F" | sed 's/\.//g')
  STEM=ab_${TAG}_f${T}
  P=$ROOT/data/prep/$STEM
  UOUT=""
  echo "=== $(date +%H:%M:%S) frac=$F stem=$STEM"
  if [ ! -f "${P}.h5ad" ]; then
    python3 "$ROOT/gb_make_ablation.py" "$PREP" "$FULL" "$P" "$NC" "$F" 7 2>&1 | tail -1
  fi
  if [ ! -f "$UOUT" ]; then
    bash "$ROOT/gb_run_uce.sh" "${P}.h5ad" "$SP" "$STEM" > "$ROOT/logs/ab_${TAG}_f${T}.uce.log" 2>&1 || {
      echo "!!! uce failed f=$F"; tail -5 "$ROOT/logs/ab_${TAG}_f${T}.uce.log"; continue; }
  fi
  if [ -f "$ROOT/work/$STEM.json" ]; then echo "   (already scored)"; continue; fi
  UOUT=$ROOT/work/uce_$STEM/${STEM}_uce_adata.h5ad
  [ -f "$UOUT" ] || UOUT=$ROOT/work/uce_$STEM/${STEM}_uce_uce_adata.h5ad
  python3 "$ROOT/uce_eval2.py" "$UOUT" "${P}_ref.h5ad" "$ROOT/work/$STEM.json" \
      > "$ROOT/logs/ab_${TAG}_f${T}.eval.log" 2>&1 || { echo "!!! eval failed f=$F"; tail -5 "$ROOT/logs/ab_${TAG}_f${T}.eval.log"; continue; }
  echo "=== $(date +%H:%M:%S) done f=$F -> $(stat -c %s "$ROOT/work/$STEM.json") bytes"
done
echo "=== ablation sweep complete"
