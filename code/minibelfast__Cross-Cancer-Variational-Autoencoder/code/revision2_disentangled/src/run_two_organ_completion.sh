#!/usr/bin/env bash
set -euo pipefail
BASE=/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled
PY=${CC_VAE_PYTHON:-/mnt/data3/envs/revision/bin/python}
FOUNDATION_PY=${CC_VAE_FOUNDATION_PYTHON:-$PY}
export CUDA_VISIBLE_DEVICES=1
export PYTHONHASHSEED=0
cd "$BASE/src"

"$PY" - <<'PY'
from run_original_figure2_grid import prepare_data
for fc in [1.2, 1.3, 1.4, 1.5, 2.0]:
    for rep in [0, 1, 2]:
        a = prepare_data(2, fc, rep)
        print("PREPARED", 2, fc, rep, a.shape, flush=True)
PY

"$PY" run_original_figure2_baseline.py --organs 2 --replicates 0,1,2 \
  --variants original_ccvae,scvi_default,Uncorrected,Harmony,BBKNN
"$PY" run_original_figure2_ablation4.py --organs 2 --replicates 0,1,2
"$PY" run_other_models_grid.py seurat --organs 2 --replicates 0,1,2
"$PY" run_other_models_grid.py scanvi --organs 2 --replicates 0,1,2
"$PY" run_other_models_grid.py scpoli --organs 2 --replicates 0,1,2
"$FOUNDATION_PY" run_foundation_grid.py scgpt --organs 2 --replicates 0,1,2
"$FOUNDATION_PY" run_foundation_grid.py geneformer --organs 2 --replicates 0,1,2

"$PY" evaluate_scib_saved.py --folder both
"$PY" plot_extended_figure2.py
"$PY" validate_analysis.py
printf 'TWO_ORGAN_COMPLETION_PASS\n'
