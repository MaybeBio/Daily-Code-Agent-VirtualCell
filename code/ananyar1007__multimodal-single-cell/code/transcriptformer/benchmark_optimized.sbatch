#!/bin/bash
#SBATCH --job-name=tf_benchmark
#SBATCH --output=benchmark_%j.out
#SBATCH --error=benchmark_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:a100:1
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --partition=pi_manoli

set -e

cd /orcd/scratch/orcd/008/anishar/tf_sapiens_pilot

source /orcd/software/core/001/pkg/miniforge/26.7.2-0/etc/profile.d/conda.sh
conda activate /home/anishar/.conda/envs/transcriptformer

nvidia-smi

mkdir -p benchmark_results

run_benchmark() {
    precision=$1
    batch=$2

    echo "========================================"
    echo "Precision: $precision | Batch: $batch"
    echo "========================================"

    nvidia-smi \
        --query-gpu=timestamp,index,utilization.gpu,utilization.memory,memory.used,memory.total,power.draw \
        --format=csv -l 1 \
        > benchmark_results/gpu_${precision}_batch${batch}_${SLURM_JOB_ID}.csv &

    MONITOR_PID=$!

    if python -u benchmark_optimized.py \
        --precision "$precision" \
        --batch-size "$batch" \
        --warmup 16 \
        --cells 128
    then
        echo "SUCCESS: $precision batch $batch"
    else
        echo "FAILED: $precision batch $batch"
    fi

    kill "$MONITOR_PID" 2>/dev/null || true
    wait "$MONITOR_PID" 2>/dev/null || true
}

run_benchmark fp32 1
run_benchmark bf16 1
run_benchmark fp32 4
run_benchmark bf16 2
run_benchmark bf16 4
run_benchmark bf16 8

echo "BENCHMARK SWEEP FINISHED"
