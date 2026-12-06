#!/usr/bin/env bash
# arm_submit.sh NAME GENLOG "DESC"  -- wait for the .vcc, then for allowance room and nothing in flight, then submit
cd /home/redman/laba/vcc
P=~/mambaforge/envs/vcc/bin/python
N=$1; GL=$2; D=$3
until grep -q "GENDONE $N\|GENFAIL $N" $GL; do sleep 30; done
grep -q "GENFAIL $N" $GL && { echo "[$(date -u +%H:%M)] GENFAIL $N"; exit 1; }
while true; do
  L=$($P scripts/harness/vccq.py limits 2>&1 | tr -d '\n ')
  if echo "$L" | grep -q '"limit_reached":false' && echo "$L" | grep -q '"in_flight":0' && ! pgrep -x -f ".*vcc submit.*" >/dev/null; then break; fi
  sleep 120
done
echo "[$(date -u +%H:%M)] submitting $N ($L)"
bash scripts/harness/submit_retry.sh data/proc/submission/val_$N.vcc $N "$D"
echo "[$(date -u +%H:%M)] DONE $N"
