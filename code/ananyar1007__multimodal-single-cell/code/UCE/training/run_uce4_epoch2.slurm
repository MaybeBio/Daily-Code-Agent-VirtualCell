#!/bin/bash
#SBATCH --job-name=uce4-epoch2
#SBATCH --partition=pi_manoli
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=7-00:00:00
#SBATCH --output=training/uce4_epoch2_%j.out
#SBATCH --error=training/uce4_epoch2_%j.err

set -euo pipefail

module load miniforge
conda activate uce-env

cd ~/projects/UCE

SOURCE="${EMBEDDING_SOURCE:?Set EMBEDDING_SOURCE}"
PREVIOUS="training/uce4_500k_${SOURCE}/${SOURCE}_uce4_smoke.pt"
OUT="training/uce4_500k_${SOURCE}_epoch2"

test -s "$PREVIOUS"
mkdir -p "$OUT"

python -u late_fusion_experiment/train_uce4_chunked.py \
    --manifest training/uce_training_files.txt \
    --embedding-source "$SOURCE" \
    --max-cells 500000 \
    --num-datasets 249 \
    --layers 4 \
    --model-dim 1280 \
    --heads 20 \
    --epochs 1 \
    --batch-size 12 \
    --grad-accum 2 \
    --chunk-size 1000 \
    --seed 42 \
    --lr 0.0001 \
    --max-steps 0 \
    --save-every 1000 \
    --init-from "$PREVIOUS" \
    --output-dir "$OUT"
