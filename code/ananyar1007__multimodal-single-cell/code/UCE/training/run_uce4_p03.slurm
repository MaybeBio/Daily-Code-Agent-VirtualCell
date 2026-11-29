#!/bin/bash
#SBATCH --job-name=uce4-P03
#SBATCH --partition=pi_manoli
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=01:00:00
#SBATCH --output=training/uce4_p03_%j.out
#SBATCH --error=training/uce4_p03_%j.err

set -euo pipefail

module load miniforge
conda activate uce-env
cd ~/projects/UCE

OUT="training/uce4_p03_${SLURM_JOB_ID}"
mkdir -p "$OUT"

nvidia-smi

nvidia-smi \
    --query-gpu=timestamp,utilization.gpu,utilization.memory,memory.used,power.draw \
    --format=csv -lms 200 > "$OUT/gpu_util.csv" &

MONITOR_PID=$!
trap 'kill "$MONITOR_PID" 2>/dev/null || true' EXIT

python -u late_fusion_experiment/profile_uce4_p03.py \
    --manifest training/uce_training_files.txt \
    --embedding-source esm2 \
    --max-cells 240 \
    --num-datasets 1 \
    --layers 4 \
    --model-dim 1280 \
    --heads 20 \
    --epochs 1 \
    --batch-size 12 \
    --grad-accum 2 \
    --chunk-size 1000 \
    --seed 42 \
    --lr 0.0001 \
    --max-steps 8 \
    --save-every 0 \
    --output-dir "$OUT"
