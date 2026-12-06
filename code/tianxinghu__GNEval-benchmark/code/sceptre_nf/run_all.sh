#!/bin/bash
# Submit the full sceptre Nextflow chain for a million-cell dataset.

set -euo pipefail
cd "$(dirname "$0")/.."

DATASET="${1:?usage: run_all.sh <dataset> [pair_pod_size] [time_per_pair]}"

PAIR_POD_SIZE="${2:-250}"
TIME_PER_PAIR="${3:-200s}"
N_CALIBRATION_PAIRS="${N_CALIBRATION_PAIRS:-5000}"
SLURM_QUEUE="${SLURM_QUEUE:-week-long-cpu}"
NF_QUEUE_SIZE="${NF_QUEUE_SIZE:-200}"   # concurrent pods == cores in use

echo "dataset=$DATASET  pair_pod_size=$PAIR_POD_SIZE  time_per_pair=$TIME_PER_PAIR"

J1=$(sbatch --parsable sceptre_nf/run_streaming.sbatch "$DATASET")
echo "  [1] streaming      job $J1"

J2=$(sbatch --parsable --dependency=afterok:"$J1" \
     sceptre_nf/run_build_inputs.sbatch "$DATASET")
echo "  [2] build_inputs   job $J2  (after $J1)"

J3=$(sbatch --parsable --dependency=afterok:"$J2" \
     --export=ALL,SKIP_BUILD=1,PAIR_POD_SIZE="$PAIR_POD_SIZE",TIME_PER_PAIR="$TIME_PER_PAIR",N_CALIBRATION_PAIRS="$N_CALIBRATION_PAIRS",SLURM_QUEUE="$SLURM_QUEUE",NF_QUEUE_SIZE="$NF_QUEUE_SIZE" \
     sceptre_nf/run_nf.sbatch "$DATASET" slurm)
echo "  [3] nextflow       job $J3  (after $J2)"

echo
echo "track:  squeue -j $J1,$J2,$J3"
echo "logs:   logs/scepstream.$J1.out  logs/scepodm.$J2.out  logs/scepnf.$J3.out"
