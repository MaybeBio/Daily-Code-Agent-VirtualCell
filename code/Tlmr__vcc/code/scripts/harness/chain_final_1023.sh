#!/usr/bin/env bash
cd /home/redman/laba/vcc
until grep -q "FINAL1DONE" logs/final1.log; do sleep 20; done
until [ -f data/proc/bulk_profiles_plpo7F.npz ]; do sleep 20; done
bash scripts/harness/gen_final.sh epo1c2ds3bplpo7s045 ens10po1c2 1.3 --exact-bulk --depth-spread 3 --bulk-pool 'plpo7{ctx}' --bulk-scale 0.45 > logs/final2.log 2>&1 &
if grep -q "GENDONE" logs/final1.log; then
  bash scripts/harness/submit_retry.sh data/proc/submission/final_ens10c2ds3bpl7s045.vcc ens10c2ds3bpl7s045 \
    "FINAL D/E/F: as val best wScYh5D2 (0.2072): ens10c2 cells, k32 pseudobulk x0.45 with control-PC lever x0.7 on the weaker 80%, depth spread 3"
fi
wait
if grep -q "GENDONE" logs/final2.log; then
  bash scripts/harness/submit_retry.sh data/proc/submission/final_epo1c2ds3bplpo7s045.vcc epo1c2ds3bplpo7s045 \
    "FINAL D/E/F: per-screen top-axis projection (K=1) before the k32 shrink in both cells and pseudobulk; else as ens10c2ds3bpl7s045"
fi
echo CHAINDONE $(date -u +%H:%M)
