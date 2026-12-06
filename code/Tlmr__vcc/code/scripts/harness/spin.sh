#!/usr/bin/env bash
# pinned scatter (Part 19): per-cell scatter at dispersion D, group totals of dispersion 0
cd /home/redman/laba/vcc
F="--exact-bulk --depth-spread 3 --bulk-pool plpo7_h1"
for S in 11; do
  scripts/harness/run_h1_1seed.sh $S "pd0s25|e7kpo1c2|1.3|$F --bulk-scale 0.25" \
    "pd0s35|e7kpo1c2|1.3|$F --bulk-scale 0.35" \
    "pp5s25|e7kpo1c2|1.3|$F --bulk-scale 0.25 --pin-dispersion 0.5" \
    "pp5s35|e7kpo1c2|1.3|$F --bulk-scale 0.35 --pin-dispersion 0.5" \
    "pp1s35|e7kpo1c2|1.3|$F --bulk-scale 0.35 --pin-dispersion 1.0" \
    "pp1s45|e7kpo1c2|1.3|$F --bulk-scale 0.45 --pin-dispersion 1.0"
done
echo SPINDONE
