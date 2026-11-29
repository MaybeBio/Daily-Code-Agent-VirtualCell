#!/bin/bash
#SBATCH --job-name=uce-resume-test
#SBATCH --partition=pi_manoli
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=02:00:00
#SBATCH --output=training/test_resume_%j.out
#SBATCH --error=training/test_resume_%j.err

set -euo pipefail

module load miniforge
conda activate uce-env
cd ~/projects/UCE

OUT=training/uce4_resume_test_esm2
mkdir -p "$OUT"

COMMON=(
    --manifest training/uce_training_files.txt
    --embedding-source esm2
    --max-cells 1000
    --num-datasets 10
    --batch-size 12
    --grad-accum 2
    --chunk-size 1000
    --seed 42
    --epochs 1
    --save-every 2
    --output-dir "$OUT"
)

echo "TEST 1: Train through optimizer step 2"
python late_fusion_experiment/train_uce4_chunked.py \
    "${COMMON[@]}" --max-steps 2

test -s "$OUT/esm2_latest.pt"

echo "TEST 2: Resume and continue through optimizer step 4"
python late_fusion_experiment/train_uce4_chunked.py \
    "${COMMON[@]}" --max-steps 4 \
    --resume-from "$OUT/esm2_latest.pt"

echo "SUCCESS: Checkpoint and resume test completed"
