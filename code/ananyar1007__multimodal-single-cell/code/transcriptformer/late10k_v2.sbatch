#!/bin/bash
#SBATCH --job-name=tf_late_v2
#SBATCH --output=late10k_%j.out
#SBATCH --error=late10k_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=64G
#SBATCH --time=06:00:00

set -e
cd /orcd/scratch/orcd/008/anishar/tf_sapiens_pilot
source /orcd/software/core/001/pkg/miniforge/26.7.2-0/etc/profile.d/conda.sh
conda activate /home/anishar/.conda/envs/transcriptformer
python -u train_late.py --name late_fusion_v2 --epochs 1 --accumulation 8
