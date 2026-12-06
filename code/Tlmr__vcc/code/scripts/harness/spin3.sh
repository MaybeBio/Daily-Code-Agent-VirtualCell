#!/usr/bin/env bash
# Part 19 follow-up: pin level and depth spread under the pin, Jurkat / HepG2 at x0.38, seeds 11 12
cd /home/redman/laba/vcc
FJ="--exact-bulk --bulk-pool plpo7_jurkat --bulk-scale 0.38"
FH="--exact-bulk --bulk-pool plpo7_hepg2 --bulk-scale 0.38"
a() { echo "$1|1.3|e10Jpo1c2|e10Hpo1c2|$FJ $2|$FH $2"; }
SEEDS="11 12" scripts/harness/run_le30.sh "$(a q5d3 '--depth-spread 3 --pin-dispersion 0.5')" \
  "$(a q75d3 '--depth-spread 3 --pin-dispersion 0.75')" \
  "$(a q1d3 '--depth-spread 3 --pin-dispersion 1.0')" \
  "$(a q5d2 '--depth-spread 2 --pin-dispersion 0.5')" \
  "$(a q5d4 '--depth-spread 4 --pin-dispersion 0.5')"
echo SPIN3DONE
