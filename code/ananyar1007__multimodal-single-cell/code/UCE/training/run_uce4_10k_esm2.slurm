#!/bin/bash
#SBATCH --job-name=uce4-10k-esm
#SBATCH --partition=pi_manoli
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=training/uce4_10k_esm2_%j.out
#SBATCH --error=training/uce4_10k_esm2_%j.err

set -euo pipefail

module load miniforge
conda activate uce-env

cd ~/projects/UCE

python late_fusion_experiment/train_uce4_fixed.py \
    --manifest training/uce_training_files.txt \
    --embedding-source esm2 \
    --layers 4 \
    --model-dim 1280 \
    --heads 20 \
    --max-cells 10000 \
    --num-datasets 100 \
    --batch-size 6 \
    --grad-accum 4 \
    --epochs 1 \
    --max-steps 0 \
    --lr 0.0001 \
    --seed 42 \
    --output-dir training/uce4_10k_esm2
