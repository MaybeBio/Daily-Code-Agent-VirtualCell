#!/usr/bin/env bash
# Build a competition scale for one line and score every variant against it.
#   $1 LINE (jurkat|hepg2), $2 REALTAG, then the pred tags to score.
# The scale is `cell-eval2 baseline` (the 0 end) + `prep-real-bundle` (the 1 end,
# five split-half replicates), exactly as the competition builds its own.
set -u
LINE=$1; REALTAG=$2; shift 2
CE=external/ce2env/bin/cell-eval2
R=data/proc/submission/real_${LINE}_k100_${REALTAG}.h5ad
B=${BUNDLE:-data/proc/ce2/${LINE}_bundle}   # override to score against another scale
export CUDA_VISIBLE_DEVICES=""
COMMON=(--preset vcc2026 --pert-col target_gene --input-type counts
        --cache-real data/proc/ce2/cache_real_${LINE} --set de.backend=pdex)
mkdir -p data/proc/ce2
if [ ! -f "$B/manifest.json" ]; then
  echo "[$(date -u +%H:%M)] baseline arm for $LINE"
  # --baseline of prep-real-bundle is the baseline PREDICTION MATRIX, not the
  # baseline run's output directory, so the arm has to be saved with --save-pred.
  $CE baseline -ar "$R" -o data/proc/ce2/${LINE}_baseline \
      --save-pred data/proc/ce2/${LINE}_baseline_pred.h5ad "${COMMON[@]}" || exit 1
  echo "[$(date -u +%H:%M)] real bundle for $LINE (5 replicate splits)"
  $CE prep-real-bundle --real "$R" --baseline data/proc/ce2/${LINE}_baseline_pred.h5ad \
      -o "$B" --force "${COMMON[@]}" || exit 1
fi
for T in "$@"; do
  O=data/proc/ce2/${LINE}_run_${T}
  echo "[$(date -u +%H:%M)] scoring $LINE/$T"
  $CE run -ap data/proc/submission/pred_${LINE}_k100_${T}.h5ad -ar "$R" "${COMMON[@]}" --write-degenes -o "$O" || continue
  $CE score --user-agg "$O/agg_results.csv" --real-bundle "$B" -o "$O/scored.csv" || continue
done
echo "[$(date -u +%H:%M)] $LINE done"
