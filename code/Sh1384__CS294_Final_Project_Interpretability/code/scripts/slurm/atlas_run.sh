#!/bin/bash
# Atlas arm, stages 2-5 chained with Slurm dependencies (run from the repo root, after
# scripts/data/scbasecount_{select,build}.py and scripts/09_atlas_extract.py):
#   fit (GPU) -> link + select on T cells (CPU) -> steer (GPU) -> evaluate (CPU), per layer.
# usage: scripts/slurm/atlas_run.sh "5 7 9" [extract_jobid]
set -e
LAYERS=${1:-"5 7 9"}
DEP=${2:+--dependency=afterok:$2}
for L in $LAYERS; do
  j1=$(sbatch --parsable $DEP --job-name=atlas_fit_L$L scripts/slurm/gpu.sbatch scripts/09_atlas_fit.py --layer $L)
  j2=$(sbatch --parsable --dependency=afterok:$j1 --job-name=atlas_sel_L$L scripts/slurm/atlas_select.sbatch $L)
  j3=$(sbatch --parsable --dependency=afterok:$j2 --job-name=atlas_st_L$L scripts/slurm/gpu.sbatch scripts/04_steer.py \
        --run tcell_scgpt --dataset tcell --layer $L --tier 1 --dict_run tcell_scgpt_atlas --tag _atlas)
  j4=$(sbatch --parsable --dependency=afterok:$j3 --job-name=atlas_ev_L$L scripts/slurm/cpu.sbatch scripts/05_evaluate.py \
        --run tcell_scgpt --dataset tcell --layer $L --tier 1 --tag _atlas --indep szabo2019_blood_CD4_act_vs_rest.csv)
  echo "L$L: fit $j1 -> select $j2 -> steer $j3 -> eval $j4"
done
