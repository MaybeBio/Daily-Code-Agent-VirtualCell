#!/usr/bin/env bash
# depth spread under the pin: lower values; d0 control at depth 2; then H1
cd /home/redman/laba/vcc
FJ="--exact-bulk --bulk-pool plpo7_jurkat --bulk-scale 0.38"
FH="--exact-bulk --bulk-pool plpo7_hepg2 --bulk-scale 0.38"
a() { echo "$1|1.3|e10Jpo1c2|e10Hpo1c2|$FJ $2|$FH $2"; }
SEEDS="11 12" scripts/harness/run_le30.sh "$(a q5d15 '--depth-spread 1.5 --pin-dispersion 0.5')" \
  "$(a q5d1 '--pin-dispersion 0.5')" \
  "$(a p0d2 '--depth-spread 2')" \
  "$(a q75d2 '--depth-spread 2 --pin-dispersion 0.75')"
F="--exact-bulk --bulk-pool plpo7_h1 --bulk-scale 0.30 --pin-dispersion 0.5"
scripts/harness/run_h1_1seed.sh 11 "q5d2s30|e7kpo1c2|1.3|$F --depth-spread 2" "q5d15s30|e7kpo1c2|1.3|$F --depth-spread 1.5"
echo SPIN4DONE
