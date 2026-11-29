#!/bin/bash
#SBATCH --job-name=tf_preflight
#SBATCH --partition=mit_normal
#SBATCH --output=preflight_%j.out
#SBATCH --error=preflight_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00

set -e

cd /orcd/scratch/orcd/008/anishar/tf_sapiens_pilot

source /orcd/software/core/001/pkg/miniforge/26.7.2-0/etc/profile.d/conda.sh
conda activate /home/anishar/.conda/envs/transcriptformer

python -u preflight_scaling.py
