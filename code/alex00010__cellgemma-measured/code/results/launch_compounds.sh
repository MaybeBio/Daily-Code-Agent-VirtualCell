#!/usr/bin/env bash
# Decision of 04/12 ~23:20: option (b) of the hand-over note.
# The two compounds still missing for section 2 of the methodological note (digoxin and panobinostat),
# WITHOUT permuting, one at a time. Waits for the K562 sweep to finish and for no
# python process with >1 GB left (only one run of the model at a time).
cd "$(dirname "$0")/.."   # the repo root, wherever it is
big() { tasklist 2>/dev/null | grep -i "python.exe" | awk '{gsub(/[.,]/,"",$5); if ($5+0 > 1000000) c++} END{print c+0}'; }
while ! grep -q "Saved to" results/log_sweep_k562.txt 2>/dev/null; do sleep 60; done
echo "K562 sweep closed $(date)" >> results/log_compounds.txt
while [ "$(big)" != "0" ]; do sleep 30; done
sleep 60
[ "$(big)" = "0" ] || { echo "ABORTED: there is still a big python process" >> results/log_compounds.txt; exit 1; }
for C in panobinostat digoxina; do
  echo "=== $C starts $(date) ===" >> results/log_compounds.txt
  .venv/Scripts/python scripts/atxn2_screen.py --compound "$C" --replicas 4 --tokens 3072 \
      >> results/log_compounds.txt 2>&1
  echo "=== $C finishes $(date) ===" >> results/log_compounds.txt
done
echo COMPOUNDS-DONE >> results/analysis/status.txt
