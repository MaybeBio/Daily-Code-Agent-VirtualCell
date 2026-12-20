#!/usr/bin/env bash
# SLURM template: fine-tune SpatialFormer for cell-cell co-localisation on one slide.
# Adjust the partition, account, resources and paths to your cluster and data.
#SBATCH --job-name=spatialformer_finetune
#SBATCH --partition=<partition>
#SBATCH --account=<project_account>
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gpus-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --time=2-00:00:00
#SBATCH --output=spatialformer_finetune_%j.out

set -euo pipefail

DATA_DIR="<path/to/MERFISH_Lung>"          # Vizgen MERFISH Human Lung Cancer Patient 1
CHECKPOINT="pair_input_checkpoint_5k"   # released-model name (downloaded from the Hub) or a local .ckpt path

# Modes: zero_shot | probe | lora | full_tune
python downstream/cell_cell_communication/cell_cell_communication_zero_shot_multi_platform.py \
    --fine_tune_mode lora --rank 64 --lora_alpha 128 \
    --radius 30 \
    --cell_by_gene_path "$DATA_DIR/HumanLungCancerPatient1_cell_by_gene.csv" \
    --cell_meta_path "$DATA_DIR/HumanLungCancerPatient1_cell_metadata.csv" \
    --sample_name MERFISH_Lung --tissue Lung --condition Disease \
    --checkpoint "$CHECKPOINT" \
    --batch_size 32 --max_cells 10000 \
    --output_dir results/MERFISH_Lung
