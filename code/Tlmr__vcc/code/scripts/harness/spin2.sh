#!/usr/bin/env bash
# Part 19: map the H1 mse curve under d0 and pinned scatter; keep the scorer's #348 log lines
cd /home/redman/laba/vcc
F="--exact-bulk --depth-spread 3 --bulk-pool plpo7_h1"
scripts/harness/run_h1_1seed_log.sh 11 "pd0s15|e7kpo1c2|1.3|$F --bulk-scale 0.15" \
  "pd0s20|e7kpo1c2|1.3|$F --bulk-scale 0.20" \
  "pp5s20|e7kpo1c2|1.3|$F --bulk-scale 0.20 --pin-dispersion 0.5" \
  "pp5s30|e7kpo1c2|1.3|$F --bulk-scale 0.30 --pin-dispersion 0.5"
echo SPIN2DONE
