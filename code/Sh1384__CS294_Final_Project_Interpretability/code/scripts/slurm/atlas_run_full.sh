#!/bin/bash
# Atlas arm, FULL scBaseCount human release (streamed). Run from the repo root after
#   python scripts/data/scbasecount_select_full.py
#   for i in $(seq 0 15); do sbatch --job-name=af_x$i --exclude=GPUCACE,GPUCA6E --time=24:00:00 scripts/slurm/gpu.sbatch \
#        -I scripts/09_atlas_stream_extract.py --shard $i --n_shards 16; done
#   python scripts/09_atlas_stream_merge.py --delete_shards          (CPU job)
# per layer: fit (GPU) -> link + select on T cells (CPU) -> tier-1 steer (GPU) -> evaluate (CPU)
#                                                        -> tier-3 steer (GPU) -> evaluate (CPU)
# (as actually run: layer 9 was one sequential fit job; layer 7 pca/ica/sae_s0 in one job, the rest as 5 parallel jobs)
# usage: scripts/slurm/atlas_run_full.sh "7 9" [merge_jobid]
set -e
LAYERS=${1:-"7 9"}
DEP=${2:+--dependency=afterok:$2}
X="--exclude=GPUCACE,GPUCA6E"
for L in $LAYERS; do
  # the dictionaries of one layer are independent -> parallel GPU jobs (09_atlas_fit.py --only <regex>), 8 epochs each
  F="scripts/09_atlas_fit.py --run atlasFull_scgpt --layer $L --sae_wide_seeds 2 --sae_xl 16384 --sae_xl_k 64 --max_val 300000 --ica_max_iter 300 --only"
  j1=""
  for R in "pca|ica|sae_s0" "sae_s[12]" "sae_s[34]" "sae_w8192_s0" "sae_w8192_s1" "sae_x16384"; do
    j1="$j1:$(sbatch --parsable $X $DEP --mem=320G --time=20:00:00 --job-name=af_fit_L$L scripts/slurm/gpu.sbatch $F "$R")"
  done
  j2=$(sbatch --parsable --mem=160G --dependency=afterok$j1 --job-name=af_sel_L$L scripts/slurm/atlas_select.sbatch \
        $L atlasFull_scgpt tcell_scgpt_atlasFull)
  j3=$(sbatch --parsable $X --dependency=afterok:$j2 --job-name=af_st_L$L scripts/slurm/gpu.sbatch scripts/04_steer.py \
        --run tcell_scgpt --dataset tcell --layer $L --tier 1 --dict_run tcell_scgpt_atlasFull --tag _atlasFull)
  j4=$(sbatch --parsable --dependency=afterok:$j3 --job-name=af_ev_L$L scripts/slurm/cpu.sbatch scripts/05_evaluate.py \
        --run tcell_scgpt --dataset tcell --layer $L --tier 1 --tag _atlasFull --indep szabo2019_blood_CD4_act_vs_rest.csv)
  j5=$(sbatch --parsable $X --dependency=afterok:$j2 --job-name=af_st3_L$L scripts/slurm/gpu.sbatch scripts/04_steer.py \
        --run tcell_scgpt --dataset tcell --layer $L --tier 3 --dict_run tcell_scgpt_atlasFull --tag _atlasFull \
        --clamp_acts_run tcell_scgpt)
  j6=$(sbatch --parsable --dependency=afterok:$j5 --job-name=af_ev3_L$L scripts/slurm/cpu.sbatch scripts/05_evaluate.py \
        --run tcell_scgpt --dataset tcell --layer $L --tier 3 --tag _atlasFull --indep szabo2019_blood_CD4_act_vs_rest.csv)
  echo "L$L: fit $j1 -> select $j2 -> steer $j3 -> eval $j4 ; tier3 steer $j5 -> eval $j6"
done
