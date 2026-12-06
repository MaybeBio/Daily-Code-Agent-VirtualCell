#!/usr/bin/env bash
# usage: run_h1.sh "tag|pool|scale|flags" ...   H1 cell harness, seeds 11 12
cd /home/redman/laba/vcc
PY=~/mambaforge/envs/vcc/bin/python
for A in "$@"; do
  IFS='|' read NAME POOL SCALE FLAGS <<< "$A"
  T=h1_$NAME
  for E in 11 12; do
    $PY -m src.stage10_submission --line h1 --profiles $POOL --profile-scale $SCALE \
      --dispersion 0.0 --n-perts 300 --cells 400 \
      --raw-counts --skip-eval --emit-seed $E $FLAGS --tag _${T}_e$E > /dev/null 2>&1 || echo FAIL $T $E
    rm -f data/proc/submission/real_h1_k100_${T}_e$E.h5ad
    bash src/ce2_pipeline.sh h1 h1ref ${T}_e$E > /dev/null 2>&1
    rm -f data/proc/submission/pred_h1_k100_${T}_e$E.h5ad
  done
  echo "ARMDONE $T $(date -u +%H:%M)"
done
echo ALLDONE
