#!/bin/bash
# Atlas arm, 1M-cell scale-up (run from the repo root after
#   python scripts/data/scbasecount_select.py --per_tissue 15 --suffix _1M
#   and downloading data/raw/scbasecount/urls_1M.txt into data/raw/scbasecount/h5ad_1M/):
# build (CPU) -> extract (GPU) -> per layer: fit (GPU) -> link + select on T cells (CPU) -> steer (GPU) -> evaluate (CPU)
# usage: scripts/slurm/atlas_run_1M.sh "7 9"
set -e
LAYERS=${1:-"7 9"}
jb=$(sbatch --parsable --mem=300G --time=12:00:00 --job-name=atlas_build1M scripts/slurm/cpu.sbatch -I \
      scripts/data/scbasecount_build.py --suffix _1M --cap 1500 --delete_raw --out data/processed/scbasecount_human_1M.h5ad)
je=$(sbatch --parsable --mem=180G --dependency=afterok:$jb --job-name=atlas_extract1M scripts/slurm/gpu.sbatch \
      scripts/09_atlas_extract.py --size 1M --run atlas1M_scgpt --layers $LAYERS --tok_per_cell 12)
echo "build $jb -> extract $je"
for L in $LAYERS; do
  j1=$(sbatch --parsable --mem=240G --time=16:00:00 --dependency=afterok:$je --job-name=atlas_fit1M_L$L scripts/slurm/gpu.sbatch \
        scripts/09_atlas_fit.py --run atlas1M_scgpt --layer $L --sae_wide_seeds 2 --sae_xl 16384 --sae_xl_k 64 --max_val 300000)
  j2=$(sbatch --parsable --mem=160G --dependency=afterok:$j1 --job-name=atlas_sel1M_L$L scripts/slurm/atlas_select.sbatch \
        $L atlas1M_scgpt tcell_scgpt_atlas1M)
  j3=$(sbatch --parsable --dependency=afterok:$j2 --job-name=atlas_st1M_L$L scripts/slurm/gpu.sbatch scripts/04_steer.py \
        --run tcell_scgpt --dataset tcell --layer $L --tier 1 --dict_run tcell_scgpt_atlas1M --tag _atlas1M)
  j4=$(sbatch --parsable --dependency=afterok:$j3 --job-name=atlas_ev1M_L$L scripts/slurm/cpu.sbatch scripts/05_evaluate.py \
        --run tcell_scgpt --dataset tcell --layer $L --tier 1 --tag _atlas1M --indep szabo2019_blood_CD4_act_vs_rest.csv)
  echo "L$L: fit $j1 -> select $j2 -> steer $j3 -> eval $j4"
done
