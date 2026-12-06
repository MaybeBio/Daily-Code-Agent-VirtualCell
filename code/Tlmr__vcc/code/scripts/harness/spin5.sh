#!/usr/bin/env bash
# per-cell knockdown strength under the pin (--pin-strength), H1 seed 11
cd /home/redman/laba/vcc
F="--exact-bulk --depth-spread 3 --bulk-pool plpo7_h1 --pin-dispersion 0.5"
scripts/harness/run_h1_1seed_log.sh 11 "ps3s30|e7kpo1c2|1.3|$F --bulk-scale 0.30 --pin-strength 0.3" \
  "ps6s30|e7kpo1c2|1.3|$F --bulk-scale 0.30 --pin-strength 0.6" \
  "ps3s35|e7kpo1c2|1.3|$F --bulk-scale 0.35 --pin-strength 0.3" \
  "ps6s35|e7kpo1c2|1.3|$F --bulk-scale 0.35 --pin-strength 0.6"
echo SPIN5DONE
