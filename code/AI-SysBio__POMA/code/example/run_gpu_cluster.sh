#!/usr/bin/env bash
# End-to-End Multi-GPU LoRA & Large-Scale Pretraining Launcher for POMA & LogiCA-POMA
# Supports SLURM (`sbatch scripts/run_gpu_cluster.sh`) or direct `bash scripts/run_gpu_cluster.sh`.
#SBATCH --job-name=poma-lora-scaleup
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:4
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=logs/poma_gpu_scaleup_%j.out

set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${REPO_DIR}"
mkdir -p logs

PYTHON_BIN="${PYTHON_BIN:-$(command -v python3 || command -v python)}"
NGPUS="${NGPUS:-$( (nvidia-smi -L 2>/dev/null || true) | wc -l | tr -d '[:space:]' )}"

echo "=== POMA & LogiCA-POMA GPU Cluster Scale-Up ==="
echo "Repository : ${REPO_DIR}"
echo "Python     : ${PYTHON_BIN}"
echo "GPUs found : ${NGPUS}"

# 1. Fast sanity check of LoRA + Perceiver Multi-Token Resampler + Paratope-Epitope Cross-Attention
"${PYTHON_BIN}" scripts/15_gpu_cluster_scaleup.py --smoke-test

# 2. Launch distributed multi-GPU or single-GPU training
if [ "${NGPUS}" -ge 2 ]; then
  torchrun --standalone --nproc_per_node="${NGPUS}" \
    scripts/15_gpu_cluster_scaleup.py \
    --stage all \
    --epochs 15 \
    --batch-size 256 \
    --lora-rank 16 \
    --lora-alpha 32.0
elif [ "${NGPUS}" -eq 1 ]; then
  "${PYTHON_BIN}" scripts/15_gpu_cluster_scaleup.py \
    --stage all \
    --epochs 15 \
    --batch-size 256 \
    --lora-rank 16 \
    --lora-alpha 32.0 \
    --device cuda:0
else
  echo "No CUDA GPUs detected; running CPU multi-token scale-up pipeline (Steps 14a-14d)..."
  "${PYTHON_BIN}" scripts/14a_scaleup_admet_pretraining.py
  "${PYTHON_BIN}" scripts/14b_scaleup_pmo_optimization.py
  "${PYTHON_BIN}" scripts/14c_scaleup_antibodies_clinical_and_flab.py
  "${PYTHON_BIN}" scripts/14d_scaleup_abrank_and_aintibody.py
fi

# 3. Regenerate publication figures & tables after scale-up
"${PYTHON_BIN}" scripts/09_generate_figures_and_tables.py
echo "=== POMA GPU Cluster Scale-Up Complete ==="
