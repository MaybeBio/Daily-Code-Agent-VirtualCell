#!/bin/bash
#SBATCH --job-name=tf_profile_esm
#SBATCH --output=profile_esm_v2_%j.out
#SBATCH --error=profile_esm_v2_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:a100:1
#SBATCH --mem=64G
#SBATCH --time=01:00:00

set -e

cd /orcd/scratch/orcd/008/anishar/tf_sapiens_pilot

source /orcd/software/core/001/pkg/miniforge/26.7.2-0/etc/profile.d/conda.sh

conda activate /home/anishar/.conda/envs/transcriptformer

nvidia-smi

nvidia-smi \
    --query-gpu=timestamp,index,utilization.gpu,utilization.memory,memory.used,memory.total,power.draw \
    --format=csv -l 1 > gpu_util_${SLURM_JOB_ID}.csv &

MONITOR_PID=$!

trap 'kill "$MONITOR_PID" 2>/dev/null || true' EXIT

python -u profile_training_v2.py
