#!/bin/bash
# Score the vocabulary-ablation embeddings (UCE output already exists under two possible names).
# usage: gb_ablation_eval.sh <tag> [frac1 frac2 ...]
set -u
export PATH=/root/miniconda3/bin:$PATH
ROOT=/root/autodl-tmp/gb
TAG=$1; shift || true
FRACS=${*:-1.0 0.75 0.5 0.25 0.1}
for F in $FRACS; do
  T=$(echo "$F" | sed 's/\.//g'); STEM=ab_${TAG}_f${T}
  REF=$ROOT/data/prep/${STEM}_ref.h5ad
  for cand in "$ROOT/work/uce_$STEM/${STEM}_uce_adata.h5ad" "$ROOT/work/uce_$STEM/${STEM}_uce_uce_adata.h5ad"; do
    [ -f "$cand" ] && UOUT=$cand && break
  done
  [ -f "${REF:-}" ] || { echo "!!! no ref for f=$F ($REF)"; continue; }
  [ -f "${UOUT:-}" ] || { echo "!!! no uce out for f=$F"; continue; }
  python3 "$ROOT/uce_eval2.py" "$UOUT" "$REF" "$ROOT/work/$STEM.json" > "$ROOT/logs/ab_${TAG}_f${T}.eval.log" 2>&1 \
    && echo "=== $(date +%H:%M:%S) scored f=$F -> $(stat -c %s "$ROOT/work/$STEM.json") bytes" \
    || { echo "!!! eval failed f=$F"; tail -4 "$ROOT/logs/ab_${TAG}_f${T}.eval.log"; }
done
echo "=== eval pass done"
