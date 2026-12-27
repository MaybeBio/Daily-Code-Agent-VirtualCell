#!/bin/bash
# Follow-up night runner (plan in README, 24 Dec). Waits until no other overnight model job runs and it is 23:00-05:30 UK,
# then: gate (rebuild caches, must reproduce 13 Dec) -> Part A (second section) under the heavy lock -> Part B (2 more agent
# runs per condition; Claude calls, no local model) -> analysis. Gives up waiting at 06:00 UK on 27 Dec.
#   cd st-histology-agent-pilot && nohup scripts/v2_night.sh > results/v2/night.log 2>&1 &
set -u
cd "$(dirname "$0")/.." || exit 1
export PATH="$HOME/.local/bin:/opt/homebrew/bin:/usr/local/bin:/usr/bin:/bin" TZ=Europe/London
unset CLAUDECODE CLAUDE_CODE_ENTRYPOINT
PY=.venv/bin/python; LOCK=/Applications/Softwares/portfolio/.heavy.lock
mkdir -p results/v2; STATUS="$PWD/results/v2/night.status"  # absolute: the script cd's into scripts/ later
say() { echo "$(date '+%F %T') $*"; echo "$(date '+%F %T') $*" > "$STATUS"; }

say "waiting (pid $$)"
while :; do
  now=$(date +%s); hm=$((10#$(date +%H%M)))
  [ "$now" -ge "$(date -j -f '%F %T' '2026-12-27 06:00:00' +%s)" ] && { say "gave up waiting: no free night window before 27 Dec 06:00"; exit 2; }
  if pgrep -f "run_v2.py play" >/dev/null || pgrep -f "night_sampler.py" >/dev/null; then sleep 300; continue; fi
  if [ "$hm" -ge 2300 ] || [ "$hm" -lt 530 ]; then
    if mkdir "$LOCK" 2>/dev/null; then break; fi
    say "heavy lock held, waiting"
  fi
  sleep 300
done
trap 'rmdir "$LOCK" 2>/dev/null' EXIT
say "lock taken; gate"
cd scripts || exit 1
caffeinate -i ../$PY embed.py || { say "FAILED embed.py"; exit 1; }
mkdir -p ../results/v2/gate
ST_OUT=../results/v2/gate caffeinate -i ../$PY predict.py || { say "FAILED predict.py"; exit 1; }
ST_OUT=../results/v2/gate caffeinate -i ../$PY agent_prep.py || { say "FAILED agent_prep.py"; exit 1; }
if ! ../$PY v2_gate.py; then say "GATE FAILED: rebuilt caches do not reproduce 13 Dec; stopped as planned"; exit 1; fi
say "gate passed; Part A"
caffeinate -i ../$PY v2_section.py || say "FAILED v2_section.py (Part B continues)"
rmdir "$LOCK" 2>/dev/null
say "Part B: agent repeats"
for run in r2 r3; do
  for cond in measured predicted; do
    caffeinate -i ../$PY agent.py "$cond" "$run" || say "FAILED agent.py $cond $run"
  done
done
../$PY v2_analyze.py && say "DONE" || say "FAILED v2_analyze.py"
