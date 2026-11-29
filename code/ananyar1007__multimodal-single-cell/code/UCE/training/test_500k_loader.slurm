#!/bin/bash
#SBATCH --job-name=uce500k-data
#SBATCH --partition=pi_manoli
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --output=training/test_500k_loader_%j.out
#SBATCH --error=training/test_500k_loader_%j.err

set -euo pipefail
module load miniforge
conda activate uce-env
cd ~/projects/UCE

/usr/bin/time -v python late_fusion_experiment/train_uce4_chunked.py \
    --manifest training/uce_training_files.txt \
    --embedding-source esm2 \
    --max-cells 500000 \
    --num-datasets 249 \
    --batch-size 12 \
    --seed 42 \
    --dry-run
