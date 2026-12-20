#!/bin/bash
# Chain stages 2-5 for one run over several layers via Slurm dependencies.
# usage: scripts/run_pipeline.sh RUN DATASET "LAYERS" LEVEL "TIERS" [extra 05 args, e.g. --indep file.csv] [AFTER_JOBID]
# optional env (all default to empty = unchanged behaviour): MODEL (passed to 04 as --model), STEER_ARGS (extra 04 args,
# e.g. "--max_len 2048 --bs 64"), JOB_PREFIX (prepended to job names), SBATCH_EXTRA (extra sbatch options, e.g. --mem=160G)
set -e
MX=""; [ -n "$MODEL" ] && MX="--model $MODEL"; PFX=${JOB_PREFIX:-}; SBX=${SBATCH_EXTRA:-}
RUN=$1; DS=$2; LAYERS=$3; LEVEL=${4:-token}; TIERS=${5:-1}; EVX=${6:-}; AFTER=${7:-}
cd "$(dirname "$0")/.."
mkdir -p logs
DEP=""; [ -n "$AFTER" ] && DEP="--dependency=afterok:$AFTER"
for L in $LAYERS; do
  T=${RUN}_L${L}_${LEVEL}
  J2=$(sbatch --parsable $DEP $SBX --job-name=${PFX}fit_$T scripts/slurm/gpu.sbatch scripts/02_fit_dicts.py --run $RUN --layer $L --level $LEVEL)
  J3=$(sbatch --parsable --dependency=afterok:$J2 $SBX --job-name=${PFX}sel_$T scripts/slurm/cpu.sbatch scripts/03_select_annotate.py --run $RUN --dataset $DS --layer $L --level $LEVEL)
  for TIER in $TIERS; do
    J4=$(sbatch --parsable --dependency=afterok:$J3 $SBX --job-name=${PFX}st${TIER}_$T scripts/slurm/gpu.sbatch scripts/04_steer.py --run $RUN --dataset $DS --layer $L --level $LEVEL --tier $TIER $MX $STEER_ARGS)
    J5=$(sbatch --parsable --dependency=afterok:$J4 $SBX --job-name=${PFX}ev${TIER}_$T scripts/slurm/cpu.sbatch scripts/05_evaluate.py --run $RUN --dataset $DS --layer $L --level $LEVEL --tier $TIER $EVX)
    echo "$T tier$TIER: fit=$J2 sel=$J3 steer=$J4 eval=$J5"
  done
done
