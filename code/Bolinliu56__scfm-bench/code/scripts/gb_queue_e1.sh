#!/bin/bash
# E1 queue: waits for each CELLxGENE h5ad to finish downloading, then runs prep -> UCE -> score.
# Skips any tag that already has work/e1_<tag>.json. Exits when nothing is left to do.
export PATH=/root/miniconda3/bin:$PATH
ROOT=/root/autodl-tmp/gb
cd "$ROOT" || exit 1

# path|species|tag|max_cells
QUEUE="$(cat <<'EOF'
data/cxg/Tabula_Sapiens_-_Fat.h5ad|human|ts_fat|30000
data/cxg/Tabula_Sapiens_-_Muscle.h5ad|human|ts_muscle|30000
data/cxg/Tabula_Sapiens_-_Lung.h5ad|human|ts_lung|30000
data/cxg/All_-_A_single-cell_transcriptomic_atlas_characterizes_agein.h5ad|mouse|tms_all|30000
EOF
)"

stable() {  # size unchanged over 45s AND mtime older than 60s
  local f=$1 s1 s2 mt now
  [ -f "$f" ] || return 1
  s1=$(stat -c %s "$f"); now=$(date +%s); mt=$(stat -c %Y "$f")
  [ $((now - mt)) -ge 60 ] || return 1
  sleep 45
  s2=$(stat -c %s "$f")
  [ "$s1" = "$s2" ] && [ "$s1" -gt 100000000 ]
}

for round in $(seq 1 120); do
  pending=0
  while IFS='|' read -r rel sp tag cap; do
    [ -z "$rel" ] && continue
    [ -f "work/e1_$tag.json" ] && continue
    pending=$((pending+1))
    if stable "$ROOT/$rel"; then
      echo "=== $(date +%H:%M:%S) start $tag ($sp)"
      bash gb_e1_one.sh "$rel" "$sp" "$tag" "$cap" >> "logs/e1_$tag.log" 2>&1
      echo "=== $(date +%H:%M:%S) finished $tag -> $(ls -l work/e1_$tag.json 2>/dev/null | awk '{print $5}') bytes"
    else
      echo "--- $(date +%H:%M:%S) $tag not ready ($(ls -l "$ROOT/$rel" 2>/dev/null | awk '{printf "%.2f GB", $5/1e9}'))"
    fi
  done <<< "$QUEUE"
  [ "$pending" -eq 0 ] && { echo "=== all done"; break; }
  sleep 60
done
echo "=== queue exit"
