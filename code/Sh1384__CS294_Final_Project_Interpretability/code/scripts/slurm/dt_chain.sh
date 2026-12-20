#!/bin/bash
# TranscriptFormer "depth" analyses (A-E of logs/depth_brief.md): Slurm chains for stages 2-5.
# usage: scripts/slurm/dt_chain.sh <A|B|C|D|E1|E2> [after_jobid]
# Job names carry the prefix dt_. Slow GPU nodes are excluded; ICA is capped at 300 iterations (d = 2048).
set -e
cd /home/sgoudarzi/CS294_Final_Project_Interpretability
EX="--exclude=GPUCACE,GPUCA6E,GPU7130,GPU70A0"
M="--model transcriptformer --max_len 2047 --bs 16"
AL="--alphas 0.25 0.5 0.75 1 1.5 2 3 4 8"
WHAT=$1; AFTER=${2:-}
DEP=""; [ -n "$AFTER" ] && DEP="--dependency=afterok:$AFTER"
gpu() { local n=$1 d=$2; shift 2; sbatch --parsable $d $EX --job-name=dt_$n scripts/slurm/gpu.sbatch "$@"; }
cpu() { local n=$1 d=$2; shift 2; sbatch --parsable $d $EX --job-name=dt_$n scripts/slurm/cpu.sbatch "$@"; }
aok() { echo "--dependency=afterok:$1"; }

primary() {  # run dataset "layers" "tiers" "steer n-args"
  local RUN=$1 DS=$2 LAYERS=$3 TIERS=$4 NARG=$5
  for L in $LAYERS; do
    j2=$(gpu fit_${RUN}_L$L "$DEP" scripts/02_fit_dicts.py --run $RUN --layer $L --level token --ica_max_iter 300)
    j3=$(cpu sel_${RUN}_L$L "$(aok $j2)" scripts/03_select_annotate.py --run $RUN --dataset $DS --layer $L --level token)
    for T in $TIERS; do
      j4=$(gpu st${T}_${RUN}_L$L "$(aok $j3)" scripts/04_steer.py --run $RUN --dataset $DS --layer $L --level token --tier $T $M $AL $NARG)
      j5=$(cpu ev${T}_${RUN}_L$L "$(aok $j4)" scripts/05_evaluate.py --run $RUN --dataset $DS --layer $L --level token --tier $T)
      echo "$RUN L$L tier$T: fit=$j2 sel=$j3 steer=$j4 eval=$j5"
    done
  done
}

transfer() {  # run dataset tag subset
  local RUN=$1 DS=$2 TAG=$3 SUB=$4 L=7
  j4=$(gpu tr${TAG}_L$L "$DEP" scripts/04_steer.py --run $RUN --dataset $DS --dict_run tcell_transcriptformer --ref_run tcell_transcriptformer \
        --layer $L --tier 1 --tag $TAG --subset "$SUB" $M $AL --n_test 1500 --n_tgt 1500)
  j5=$(cpu trev${TAG}_L$L "$(aok $j4)" scripts/05_evaluate.py --run $RUN --dataset $DS --layer $L --tier 1 --tag $TAG --ref_run tcell_transcriptformer \
        --alpha_from results/eval/tcell_transcriptformer/L${L}_token_native_tier1_selected.parquet)
  echo "$RUN $TAG: steer=$j4 eval=$j5"
}

case $WHAT in
  A) primary pbmc_transcriptformer pbmc "3 7" "1" "--n_val 800 --n_test 1200 --n_tgt 1200" ;;
  C) primary soskic5d_transcriptformer soskic5d "3 7" "1 3" "--n_val 800 --n_test 800 --n_tgt 1500" ;;
  Bszabo)
    transfer tcell_indep_transcriptformer tcell_indep _blood "condition_detail.str.startswith('blood')"
    transfer tcell_indep_transcriptformer tcell_indep _tissue "not condition_detail.str.startswith('blood')" ;;
  Bsoskic)
    for tp in 16h 40h 5d; do
      transfer tcell_soskic_transcriptformer tcell_soskic _$tp "condition=='resting' or condition_detail.str.startswith('$tp')"
    done ;;
  D) L=7
    j1=$(gpu afit_L$L "$DEP" scripts/09_atlas_fit.py --run atlas_transcriptformer --ood_run tcell_transcriptformer --layer $L \
          --sae_wide 0 --ica_max_iter 300)
    j2=$(cpu asel_L$L "$(aok $j1)" scripts/dt_atlas_select.py $L)
    j3=$(gpu ast_L$L "$(aok $j2)" scripts/04_steer.py --run tcell_transcriptformer --dataset tcell --layer $L --tier 1 \
          --dict_run tcell_transcriptformer_atlas --tag _atlas $M $AL --n_val 800 --n_test 800 --n_tgt 1500)
    j4=$(cpu aev_L$L "$(aok $j3)" scripts/05_evaluate.py --run tcell_transcriptformer --dataset tcell --layer $L --tier 1 --tag _atlas \
          --indep szabo2019_blood_CD4_act_vs_rest.csv)
    echo "atlas L$L: fit=$j1 sel=$j2 steer=$j3 eval=$j4" ;;
  E1) L=7; RUN=tcell_transcriptformer  # cell-level dictionaries
    j2=$(gpu cfit_L$L "$DEP" scripts/02_fit_dicts.py --run $RUN --layer $L --level cell --ica_max_iter 300)
    j3=$(cpu csel_L$L "$(aok $j2)" scripts/03_select_annotate.py --run $RUN --dataset tcell --layer $L --level cell)
    j4=$(gpu cst_L$L "$(aok $j3)" scripts/04_steer.py --run $RUN --dataset tcell --layer $L --level cell --tier 1 $M $AL --n_val 800 --n_test 800 --n_tgt 1500)
    j5=$(cpu cev_L$L "$(aok $j4)" scripts/05_evaluate.py --run $RUN --dataset tcell --layer $L --level cell --tier 1 --indep szabo2019_blood_CD4_act_vs_rest.csv)
    echo "cell-level L$L: fit=$j2 sel=$j3 steer=$j4 eval=$j5" ;;
  E2) L=7; RUN=tcell_transcriptformer_rand  # random-init control: fit + select only
    j2=$(gpu rfit_L$L "$DEP" scripts/02_fit_dicts.py --run $RUN --layer $L --level token --ica_max_iter 300)
    j3=$(cpu rsel_L$L "$(aok $j2)" scripts/03_select_annotate.py --run $RUN --dataset tcell --layer $L --level token)
    echo "random-init L$L: fit=$j2 sel=$j3" ;;
esac
