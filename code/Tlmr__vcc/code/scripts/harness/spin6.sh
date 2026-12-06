#!/usr/bin/env bash
# panel-whitened pseudobulk pool (stage76, alpha 3 / 10) under the pin, H1 seed 11, x0.30
cd /home/redman/laba/vcc
F="--exact-bulk --depth-spread 3 --pin-dispersion 0.5 --bulk-scale 0.30"
scripts/harness/run_h1_1seed_log.sh 11 "pw3s30|e7kpo1c2|1.3|$F --bulk-pool plpo7w3_h1" \
  "pw10s30|e7kpo1c2|1.3|$F --bulk-pool plpo7w10_h1"
echo SPIN6DONE
