#!/bin/bash
#SBATCH --job-name=tf_late_500k
#SBATCH --output=late500k_%j.out
#SBATCH --error=late500k_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=64G
#SBATCH --time=72:00:00

set -e

cd /orcd/scratch/orcd/008/anishar/tf_sapiens_pilot

source /orcd/software/core/001/pkg/miniforge/26.7.2-0/etc/profile.d/conda.sh
conda activate /home/anishar/.conda/envs/transcriptformer

python -u train_scaling.py --embedding late --size 500000 --epochs 1 --accumulation 8
