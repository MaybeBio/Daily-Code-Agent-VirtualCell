#!/usr/bin/env bash
# submit_retry.sh FILE NAME DESC   retry until the server accepts (allowance / in-flight refusals exit 0)
V=~/mambaforge/envs/vcc/bin/vcc
F=$1; N=$2; D=$3
while true; do
  out=$($V submit "$F" -m "$N" -d "$D" --wait --poll-interval 30 2>&1); echo "$out" >> logs/submit_full.log; echo "$out" | tail -5
  if echo "$out" | grep -qi "creating submission"; then echo "[$(date -u +%H:%M)] ACCEPTED $N"; break; fi
  if echo "$out" | grep -qi "in progress"; then sleep 60; else sleep 240; fi
  echo "[$(date -u +%H:%M)] retry $N"
done
