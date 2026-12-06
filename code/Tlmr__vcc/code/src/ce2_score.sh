#!/usr/bin/env bash
# Score one or more stage10 pred h5ads with the OFFICIAL 2026 scorer (cell-eval2, vcc2026 preset)
# against a real bundle built by `cell-eval2 prep-real-bundle`, and print the competition-scaled
# members plus their average. Usage: src/ce2_score.sh LINE REALTAG PREDTAG [PREDTAG ...]
#   LINE     jurkat | hepg2         (picks the bundle data/proc/ce2/<LINE>_bundle)
#   REALTAG  tag of the real h5ad   (data/proc/submission/real_<LINE>_k100_<LINE>_<REALTAG>.h5ad)
#   PREDTAG  tag(s) of pred h5ads   (data/proc/submission/pred_<LINE>_k100_<LINE>_<PREDTAG>.h5ad)
set -u
LINE=$1; REALTAG=$2; shift 2
CE=external/ce2env/bin/cell-eval2
R=data/proc/submission/real_${LINE}_k100_${REALTAG}.h5ad
export CUDA_VISIBLE_DEVICES=""
for T in "$@"; do
  P=data/proc/submission/pred_${LINE}_k100_${T}.h5ad
  O=data/proc/ce2/${LINE}_run_${T}
  $CE run -ap "$P" -ar "$R" --preset vcc2026 --pert-col target_gene --input-type counts \
      --cache-real data/proc/ce2/cache_real_${LINE} --set de.backend=pdex -o "$O" > "$O.log" 2>&1 \
   && $CE score --user-agg "$O/agg_results.csv" --real-bundle data/proc/ce2/${LINE}_bundle \
      -o "$O/scored.csv" >> "$O.log" 2>&1 \
   && echo "== $T" && external/ce2env/bin/python - "$O/scored.csv" <<'PY'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1])
cols = [c for c in d.columns if "from_replicate" in c or c in ("metric", "avg_score", "value", "mean")]
print(d[cols].to_string(index=False))
PY
  [ $? -ne 0 ] && { echo "== $T FAILED"; tail -5 "$O.log"; }
done
