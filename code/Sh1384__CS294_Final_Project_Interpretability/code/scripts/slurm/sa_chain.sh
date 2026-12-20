#!/bin/bash
# Stages 3-5 for an SAE-variant dictionary directory (scripts/15_fit_sae_variants.py output):
#   select -> tier 1 + tier 3 steering -> evaluation, chained with Slurm dependencies.
# usage: sa_chain.sh <model: scgpt|gf|tf|uce> <layer> <ARCH: BTK|L1|JR|GATED> [fit_jobid]
set -e
cd /home/sgoudarzi/CS294_Final_Project_Interpretability
M=$1; L=$2; A=$3; FIT=$4
EX="--exclude=GPUCACE,GPUCA6E,GPU7130,GPU70A0"
T3X=""
case $M in
  scgpt) RUN=tcell_scgpt; MA=""; TAG=_sae$A ;;
  gf)    RUN=tcell_geneformer; TAG=_sae$A
         MA="--level token --model geneformer --max_len 2048 --bs 64 --alphas 0.25 0.5 1 2 3 4 6 8 12 16 24 32"; T3X="--n_val 700 --n_test 700" ;;
  tf)    RUN=tcell_transcriptformer; TAG=_native_sae$A
         MA="--level token --model transcriptformer --max_len 2047 --bs 16 --alphas 0.25 0.5 0.75 1 1.5 2 3 4 8 --n_val 800 --n_test 800 --n_tgt 1500" ;;
  uce)   RUN=tcell_uce; TAG=_sae$A
         MA="--level token --model uce --bs 64 --alphas 0.25 0.5 1 2 3 4 6 8 16 --n_val 800 --n_test 800 --n_tgt 1500" ;;
esac
DR=${RUN}_sae$A
N=${M}_${A}_L$L
dep=""; [ -n "$FIT" ] && dep="--dependency=afterok:$FIT"
sel=$(sbatch --parsable $dep --job-name=sa_sel_$N scripts/slurm/cpu.sbatch scripts/03_select_annotate.py --run $RUN --dataset tcell --layer $L --dict_run $DR)
for T in 1 3; do
  X=""; [ $T = 3 ] && X="$T3X"
  st=$(sbatch --parsable --dependency=afterok:$sel --job-name=sa_st${T}_$N $EX scripts/slurm/gpu.sbatch scripts/04_steer.py --run $RUN --dataset tcell --layer $L --tier $T --dict_run $DR --clamp_acts_run $RUN --tag $TAG $MA $X)
  ev=$(sbatch --parsable --dependency=afterok:$st --job-name=sa_ev${T}_$N scripts/slurm/cpu.sbatch scripts/05_evaluate.py --run $RUN --dataset tcell --layer $L --tier $T --tag $TAG --indep szabo2019_blood_CD4_act_vs_rest.csv)
  echo "chain $N tier$T sel=$sel st=$st ev=$ev" | tee -a logs/sa_jobids.txt
done
