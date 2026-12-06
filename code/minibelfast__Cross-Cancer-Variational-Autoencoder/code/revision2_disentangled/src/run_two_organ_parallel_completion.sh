#!/usr/bin/env bash
set -uo pipefail
BASE=/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled
PY=${CC_VAE_PYTHON:-/mnt/data3/envs/revision/bin/python}
FOUNDATION_PY=${CC_VAE_FOUNDATION_PYTHON:-$PY}
export PYTHONHASHSEED=0
cd "$BASE/src"

run_ablation() {
  local gpu="$1" rep="$2"
  CUDA_VISIBLE_DEVICES="$gpu" "$PY" run_original_figure2_ablation4.py \
    --organs 2 --replicates "$rep" > "$BASE/logs/two_organ_ablation_rep${rep}.log" 2>&1
}
run_other() {
  export CUDA_VISIBLE_DEVICES=1
  "$PY" run_other_models_grid.py seurat --organs 2 --replicates 0,1,2 && \
  "$PY" run_other_models_grid.py scanvi --organs 2 --replicates 0,1,2 && \
  "$PY" run_other_models_grid.py scpoli --organs 2 --replicates 0,1,2
}
run_foundation() {
  export CUDA_VISIBLE_DEVICES=0
  "$FOUNDATION_PY" run_foundation_grid.py scgpt --organs 2 --replicates 0,1,2 && \
  "$FOUNDATION_PY" run_foundation_grid.py geneformer --organs 2 --replicates 0,1,2
}

run_ablation 0 0 & p_abl0=$!
run_ablation 0 1 & p_abl1=$!
run_ablation 1 2 & p_abl2=$!
run_other > "$BASE/logs/two_organ_other_models.log" 2>&1 & p_other=$!
run_foundation > "$BASE/logs/two_organ_foundation.log" 2>&1 & p_foundation=$!
status=0
for pid in "$p_abl0" "$p_abl1" "$p_abl2" "$p_other" "$p_foundation"; do
  wait "$pid" || status=1
done
if [[ "$status" -ne 0 ]]; then
  printf 'TWO_ORGAN_PARALLEL_TASK_FAILED\n'
  exit 1
fi

# The original baseline continues in its existing process on GPU 1.
for _ in $(seq 1 360); do
  count=$(find "$BASE/original_figure2_baseline/runs" -path '*organs_2*metrics.json' | wc -l)
  if [[ "$count" -eq 75 ]]; then
    break
  fi
  if ! pgrep -f '^/mnt/data3/envs/revision/bin/python run_original_figure2_baseline.py --organs 2 --replicates 0,1,2' >/dev/null; then
    printf 'TWO_ORGAN_BASELINE_STOPPED_INCOMPLETE count=%s\n' "$count"
    exit 1
  fi
  sleep 30
done
count=$(find "$BASE/original_figure2_baseline/runs" -path '*organs_2*metrics.json' | wc -l)
[[ "$count" -eq 75 ]] || { printf 'TWO_ORGAN_BASELINE_TIMEOUT\n'; exit 1; }

export CUDA_VISIBLE_DEVICES=1
"$PY" evaluate_scib_saved.py --folder both
"$PY" plot_extended_figure2.py
"$PY" validate_analysis.py
printf 'TWO_ORGAN_COMPLETION_PASS\n'
