#!/bin/bash
# Re-score every finished dataset with per-cell predictions, then compute bootstrap CIs.
# usage: gb_eval_ci.sh [tag ...]   (default: all tags with a UCE output)
set -u
export PATH=/root/miniconda3/bin:$PATH
ROOT=/root/autodl-tmp/gb
cd "$ROOT" || exit 1
TAGS=${*:-$(ls work/uce_* -d 2>/dev/null | sed 's|work/uce_||' | grep -v '^ab_')}

for TAG in $TAGS; do
  UCE=$ROOT/work/uce_$TAG/${TAG}_uce_adata.h5ad
  PREP=$ROOT/data/prep/$TAG.h5ad
  [ -f "$UCE" ] || { echo "skip $TAG (no uce)"; continue; }
  [ -f "$PREP" ] || { echo "skip $TAG (no prep)"; continue; }
  if [ ! -f "$ROOT/work/e1_${TAG}_pred.npz" ]; then
    echo "== eval $TAG $(date +%H:%M:%S)"
    python3 "$ROOT/uce_eval2.py" "$UCE" "$PREP" "$ROOT/work/e1_$TAG.json" > "$ROOT/logs/${TAG}.eval2.log" 2>&1 \
      || { echo "!! eval failed $TAG"; continue; }
  fi
  if [ ! -f "$ROOT/work/e1_${TAG}_pred.ci.json" ]; then
    python3 "$ROOT/gb_ci.py" "$ROOT/work/e1_${TAG}_pred.npz" "$PREP" 500 > "$ROOT/logs/${TAG}.ci.log" 2>&1 \
      && echo "   ci ok $TAG" || echo "!! ci failed $TAG"
  fi
done
echo "== eval+ci batch done"
