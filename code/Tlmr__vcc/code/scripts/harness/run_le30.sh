#!/usr/bin/env bash
# usage: SEEDS="11" LINES="jurkat hepg2" run_le30.sh "name|scale|poolJ|poolH|flags" ...
# le30 cell harnesses (Nadig 3' truths, the line's own screen left out of the pools). POOLJ/POOLH
# may contain {B}, replaced by the line's bulk pool name in flags is up to the caller.
cd /home/redman/laba/vcc
PY=~/mambaforge/envs/vcc/bin/python
SEEDS=${SEEDS:-11 12 13}; LINES=${LINES:-jurkat hepg2}
for A in "$@"; do
  IFS='|' read NAME SCALE PJ PH FJ FH <<< "$A"
  for LINE in $LINES; do
    if [ $LINE = jurkat ]; then PFX=le30; POOL=$PJ; FLAGS=$FJ; else PFX=h2; POOL=$PH; FLAGS=${FH:-$FJ}; fi
    T=${PFX}_${NAME}; TT=""
    for E in $SEEDS; do
      $PY -m src.stage10_submission --line $LINE --profiles $POOL --profile-scale $SCALE \
        --dispersion 0.0 --least-essential 0.3 --n-perts 300 --cells 400 \
        --raw-counts --skip-eval --emit-seed $E $FLAGS --tag _${T}_e$E > /dev/null 2>&1 || echo FAIL $T $E
      rm -f data/proc/submission/real_${LINE}_k100_${T}_e$E.h5ad
      TT="$TT ${T}_e$E"
    done
    if [ $LINE = jurkat ]; then
      BUNDLE=data/proc/ce2/jurkat_bundle_le30 bash src/ce2_pipeline.sh jurkat le30_s1.0 $TT > /dev/null 2>&1
    else
      BUNDLE=data/proc/ce2/hepg2_bundle_le30 bash src/ce2_pipeline.sh hepg2 h2base_e11 $TT > /dev/null 2>&1
    fi
    for t in $TT; do rm -f data/proc/submission/pred_${LINE}_k100_${t}.h5ad; done
    echo "ARMDONE $T $(date -u +%H:%M)"
  done
done
echo ALLDONE
