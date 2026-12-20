#!/bin/bash
#SBATCH --job-name=data_katko
#SBATCH --partition=cpu_high_mem,cpu_batch_high_mem,cpu_batch,cpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=4:00:00
#SBATCH --output=/home/sgoudarzi/CS294_Final_Project_Interpretability/logs/%x_%j.log
cd /home/sgoudarzi/CS294_Final_Project_Interpretability
export PYTHONUNBUFFERED=1 PYTHONPATH=$PWD/src
/home/sgoudarzi/miniconda/bin/python -u scripts/data/prep_katko_multiome.py
