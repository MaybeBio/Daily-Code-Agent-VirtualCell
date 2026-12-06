#!/usr/bin/env bash
# usage: run_h1_1seed.sh SEED "tag|pool|scale|flags" ...   H1 cell harness, one seed
cd /home/redman/laba/vcc
PY=~/mambaforge/envs/vcc/bin/python
E_=$1; shift
for A in "$@"; do
  IFS='|' read NAME POOL SCALE FLAGS <<< "$A"
  T=h1_$NAME
  $PY -m src.stage10_submission --line h1 --profiles $POOL --profile-scale $SCALE \
    --dispersion 0.0 --n-perts 300 --cells 400 \
    --raw-counts --skip-eval --emit-seed $E_ $FLAGS --tag _${T}_e$E_ > /dev/null 2>&1 || echo FAIL $T $E_
  rm -f data/proc/submission/real_h1_k100_${T}_e$E_.h5ad
  bash src/ce2_pipeline.sh h1 h1ref ${T}_e$E_ > logs/ce2_${T}_e$E_.log 2>&1
  rm -f data/proc/submission/pred_h1_k100_${T}_e$E_.h5ad
  echo "ARMDONE $T e$E_ $(date -u +%H:%M)"
done
echo ALLDONE
