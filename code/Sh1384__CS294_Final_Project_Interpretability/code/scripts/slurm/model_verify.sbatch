#!/bin/bash
#SBATCH --job-name=model_verify
#SBATCH --partition=goodarzilab_gpu_priority,gpu_batch_high_mem,gpu_batch,gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --output=/home/sgoudarzi/CS294_Final_Project_Interpretability/logs/%x_%j.log
# usage: sbatch scripts/slurm/model_verify.sbatch [scgpt|geneformer]
MODEL=${1:-scgpt}
cd /home/sgoudarzi/CS294_Final_Project_Interpretability
export PYTHONUNBUFFERED=1 PYTHONPATH=$PWD/src
nvidia-smi --query-gpu=name,memory.total --format=csv
/home/sgoudarzi/miniconda/bin/python -u -m pytest tests/test_model_${MODEL}.py -q -p no:cacheprovider
echo "PYTEST_EXIT=$?"
/home/sgoudarzi/miniconda/bin/python -u scripts/slurm/model_verify.py --model $MODEL \
    --out logs/model_verify_${MODEL}_${SLURM_JOB_ID}.json
echo "VERIFY_EXIT=$?"
