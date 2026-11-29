#!/bin/bash
#SBATCH --job-name=uce500k-ram
#SBATCH --partition=pi_manoli
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=02:00:00
#SBATCH --output=training/benchmark_chunked_memory_%j.out
#SBATCH --error=training/benchmark_chunked_memory_%j.err

set -euo pipefail

module load miniforge
conda activate uce-env

cd ~/projects/UCE

/usr/bin/time -v python training/benchmark_chunked_memory.py
