#!/bin/bash
#SBATCH --job-name=atlas_sel
#SBATCH --partition=cpu_high_mem,cpu_batch_high_mem,cpu_batch,cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=8:00:00
#SBATCH --output=/home/sgoudarzi/CS294_Final_Project_Interpretability/logs/%x_%j.log
# usage: sbatch --job-name=atlas_sel_L9 scripts/slurm/atlas_select.sbatch 9 [atlas_run] [combined_dict_run]
# links the atlas dictionaries + in-distribution references into results/dicts/tcell_scgpt_atlas/L<l>_token and
# scores every dictionary there on the Cano-Gamez TRAIN cells (03_select_annotate.py --dict_run).
cd /home/sgoudarzi/CS294_Final_Project_Interpretability
export PYTHONUNBUFFERED=1 PYTHONPATH=$PWD/src
set -e
/home/sgoudarzi/miniconda/bin/python -u scripts/09_atlas_link.py --layers "$1" \
    --atlas_run "${2:-atlas_scgpt}" --combined "${3:-tcell_scgpt_atlas}"
/home/sgoudarzi/miniconda/bin/python -u scripts/03_select_annotate.py --run tcell_scgpt --dataset tcell --layer "$1" \
    --dict_run "${3:-tcell_scgpt_atlas}"
echo "EXIT=$? $(date +%H:%M:%S)"
