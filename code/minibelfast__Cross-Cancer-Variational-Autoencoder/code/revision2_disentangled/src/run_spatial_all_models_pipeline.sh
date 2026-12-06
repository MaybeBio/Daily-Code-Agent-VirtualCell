#!/usr/bin/env bash
set -uo pipefail
BASE=/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled
PY=${CC_VAE_PYTHON:-/mnt/data3/envs/revision/bin/python}
FOUNDATION_PY=${CC_VAE_FOUNDATION_PYTHON:-$PY}
export PYTHONHASHSEED=0
cd "$BASE/src"

run_train() {
  local gpu="$1"; shift
  export CUDA_VISIBLE_DEVICES="$gpu"
  for method in "$@"; do
    "$PY" run_spatial_all_models.py "$method" || return 1
  done
}
run_scanvi() {
  export CUDA_VISIBLE_DEVICES=1
  for target in INT21 INT23 NCBI600 NCBI601 NCBI642 NCBI643 TENX39 TENX53; do
    "$PY" run_spatial_all_models.py scANVI --target "$target" || return 1
  done
}
run_foundation() {
  export CUDA_VISIBLE_DEVICES=0
  "$FOUNDATION_PY" run_spatial_all_models.py scgpt || return 1
  "$FOUNDATION_PY" run_spatial_all_models.py geneformer || return 1
}
run_eval() {
  export CUDA_VISIBLE_DEVICES=""
  for method in "$@"; do
    "$PY" evaluate_spatial_all_models.py "$method" || return 1
  done
}

run_train "" Harmony BBKNN Scanorama Seurat_v5 > "$BASE/logs/spatial_all_classical.log" 2>&1 & p_classical=$!
run_train 1 full no_adv no_hierarchy no_residual no_struct > "$BASE/logs/spatial_all_hd.log" 2>&1 & p_hd=$!
run_train 0 original_ccvae scvi_default scvi_matched scvi_tuned scPoli > "$BASE/logs/spatial_all_scvi.log" 2>&1 & p_scvi=$!
run_scanvi > "$BASE/logs/spatial_all_scanvi.log" 2>&1 & p_scanvi=$!
run_foundation > "$BASE/logs/spatial_all_foundation.log" 2>&1 & p_foundation=$!
status=0
for pid in "$p_classical" "$p_hd" "$p_scvi" "$p_scanvi" "$p_foundation"; do
  wait "$pid" || status=1
done
if [[ "$status" -ne 0 ]]; then
  echo SPATIAL_ALL_MODEL_TRAINING_FAILED
  exit 1
fi

run_eval Uncorrected Harmony BBKNN Scanorama Seurat_v5 scPoli scgpt geneformer > "$BASE/logs/spatial_eval_classical_foundation.log" 2>&1 & p_e1=$!
run_eval original_ccvae scvi_default > "$BASE/logs/spatial_eval_original_default.log" 2>&1 & p_e2=$!
run_eval scvi_matched scvi_tuned > "$BASE/logs/spatial_eval_matched_tuned.log" 2>&1 & p_e3=$!
run_eval full no_adv > "$BASE/logs/spatial_eval_full_noadv.log" 2>&1 & p_e4=$!
run_eval no_hierarchy no_residual > "$BASE/logs/spatial_eval_nohierarchy_noresidual.log" 2>&1 & p_e5=$!
run_eval no_struct scANVI > "$BASE/logs/spatial_eval_nostruct_scanvi.log" 2>&1 & p_e6=$!
for pid in "$p_e1" "$p_e2" "$p_e3" "$p_e4" "$p_e5" "$p_e6"; do
  wait "$pid" || status=1
done
if [[ "$status" -ne 0 ]]; then
  echo SPATIAL_ALL_MODEL_EVALUATION_FAILED
  exit 1
fi
"$PY" summarize_spatial_all_models.py
"$PY" validate_analysis.py
printf 'SPATIAL_ALL_MODELS_PASS\n'
