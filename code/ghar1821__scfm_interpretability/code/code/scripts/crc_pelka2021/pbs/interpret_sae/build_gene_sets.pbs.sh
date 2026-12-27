#!/bin/bash
# Per-gene statistics for every SAE feature (feature_gene_stats.parquet, feature_activity.csv).
#
# Reads the gene_stats.npz parts from aggregate_activations and feature_max.npy
# from merge_and_score.
#
# Submit: qsub -v LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path> build_gene_sets.pbs.sh

#PBS -N pelka_build_gene_sets
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=02:00:00
#PBS -l ncpus=16
#PBS -l mem=64GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -r y
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# Resources leave room for runs with many active (feature, gene) pairs.
# UCE repeats genes within a cell, so its runs have the most.

set -euo pipefail

echo "=== Pelka CRC build gene sets ==="
date

source /g/data/gz33/beyond_gene_ontology/.venv-sae/bin/activate

: "${LAYER:?LAYER must be set explicitly — submit with: qsub -v LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path> build_gene_sets.pbs.sh}"
: "${ANALYSIS_OUTPUT_DIR:?ANALYSIS_OUTPUT_DIR must be set explicitly — submit with: qsub -v LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path> build_gene_sets.pbs.sh}"

N_JOBS=8    # must match aggregate_activations' -J upper bound + 1

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
OUTPUT_DIR="${ANALYSIS_OUTPUT_DIR}/layer_${LAYER}"

echo "--- Build gene sets: layer ${LAYER}, ${N_JOBS} Stage 1 tasks ---"
cd "${CODE_DIR}"

python -m interpret_sae.build_gene_sets \
    --output_dir "${OUTPUT_DIR}" \
    --n_jobs     "${N_JOBS}"

echo "=== Build gene sets complete ==="
echo "Output: ${OUTPUT_DIR}/feature_gene_stats.parquet, feature_activity.csv"
date
