#!/usr/bin/env bash
set -euo pipefail
BASE=/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled
PY=${CC_VAE_PYTHON:-/mnt/data3/envs/revision/bin/python}
FOUNDATION_PY=${CC_VAE_FOUNDATION_PYTHON:-$PY}
export CUDA_VISIBLE_DEVICES=0
export PYTHONHASHSEED=0
cd "$BASE/src"
"$PY" run_original_figure2_ablation4.py --organs 2 --replicates 0,1,2
"$FOUNDATION_PY" run_foundation_grid.py scgpt --organs 2 --replicates 0,1,2
"$FOUNDATION_PY" run_foundation_grid.py geneformer --organs 2 --replicates 0,1,2
printf 'TWO_ORGAN_PARALLEL_WORKER_PASS\n'
