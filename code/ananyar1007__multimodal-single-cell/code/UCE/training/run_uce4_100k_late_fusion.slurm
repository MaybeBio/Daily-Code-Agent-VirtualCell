#!/bin/bash
#SBATCH --job-name=uce4-100k-lf
#SBATCH --partition=pi_manoli
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=training/uce4_100k_lf_%j.out
#SBATCH --error=training/uce4_100k_lf_%j.err

set -euo pipefail

module load miniforge
conda activate uce-env

cd ~/projects/UCE

python late_fusion_experiment/train_uce4_fixed.py \
    --manifest training/uce_training_files.txt \
    --embedding-source late_fusion \
    --lf-embeddings late_fusion_experiment/matched_lf_embeddings.npy \
    --lf-token-indices late_fusion_experiment/matched_token_indices.npy \
    --layers 4 \
    --model-dim 1280 \
    --heads 20 \
    --max-cells 100000 \
    --num-datasets 249 \
    --batch-size 12 \
    --grad-accum 2 \
    --epochs 1 \
    --max-steps 0 \
    --lr 0.0001 \
    --seed 42 \
    --output-dir training/uce4_100k_late_fusion
