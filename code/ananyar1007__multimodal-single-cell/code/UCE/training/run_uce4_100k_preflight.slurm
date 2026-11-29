#!/bin/bash
#SBATCH --job-name=uce4-100k-check
#SBATCH --partition=pi_manoli
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=02:00:00
#SBATCH --output=training/uce4_100k_check_%j.out
#SBATCH --error=training/uce4_100k_check_%j.err

set -euo pipefail

module load miniforge
conda activate uce-env
cd ~/projects/UCE

python late_fusion_experiment/train_uce4_fixed.py \
    --manifest training/uce_training_files.txt \
    --embedding-source esm2 \
    --max-cells 100000 \
    --num-datasets 249 \
    --seed 42 \
    --dry-run
