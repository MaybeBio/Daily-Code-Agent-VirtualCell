#!/usr/bin/env bash
# dispersion 0.5: emitted cells' jackknife matches real cells' (scratch jk_disp: 0.00074-0.00079 vs real 0.00077-0.00081; d0 0.00049-0.00053)
cd /home/redman/laba/vcc
F="--exact-bulk --depth-spread 3 --bulk-pool e7khsh4"
for S in 11 12; do
  scripts/harness/run_h1_1seed.sh $S "d0s25|e7kpo1c2|1.3|$F --bulk-scale 0.25" \
    "d05s25|e7kpo1c2|1.3|$F --bulk-scale 0.25 --dispersion 0.5" \
    "d05s30|e7kpo1c2|1.3|$F --bulk-scale 0.30 --dispersion 0.5" \
    "d05s35|e7kpo1c2|1.3|$F --bulk-scale 0.35 --dispersion 0.5"
done
echo SDISPDONE
