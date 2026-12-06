#!/usr/bin/env bash
# 26 Oct: submit pinned scatter at x0.50, then check pinned scatter on the Jurkat / HepG2 cell harnesses
cd /home/redman/laba/vcc
until grep -q "GENDONE\|GENFAIL" logs/pp5s050.log; do sleep 30; done
if grep -q GENDONE logs/pp5s050.log; then
  bash scripts/harness/submit_retry.sh data/proc/submission/final_pp5s050.vcc pp5s050 \
    "FINAL D/E/F: as epo1c2ds3bplpo7s045 + per-cell scatter at dispersion 0.5 with group totals pinned (pseudobulk unchanged), pseudobulk x0.50" > logs/submit_pp5s050.log 2>&1 &
fi
FJ="--exact-bulk --depth-spread 3 --bulk-pool plpo7_jurkat"
FH="--exact-bulk --depth-spread 3 --bulk-pool plpo7_hepg2"
SEEDS=11 scripts/harness/run_le30.sh "pd0s30|1.3|e10Jpo1c2|e10Hpo1c2|$FJ --bulk-scale 0.30|$FH --bulk-scale 0.30" \
  "pp5s30|1.3|e10Jpo1c2|e10Hpo1c2|$FJ --bulk-scale 0.30 --pin-dispersion 0.5|$FH --bulk-scale 0.30 --pin-dispersion 0.5" \
  "pp5s38|1.3|e10Jpo1c2|e10Hpo1c2|$FJ --bulk-scale 0.38 --pin-dispersion 0.5|$FH --bulk-scale 0.38 --pin-dispersion 0.5"
wait
echo CHAIN1026DONE $(date -u +%H:%M)
