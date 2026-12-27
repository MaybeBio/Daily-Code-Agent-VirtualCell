#!/bin/bash
# Merge the per-cell parts from aggregate_activations, then score tumour cells
# against normal cells with AUROC, separately within each cell type.
#
# Reads only aggregate_activations' output, so it works for every model.
#
# Submit: qsub -v LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path> merge_and_score.pbs.sh

#PBS -N pelka_merge_and_score
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=02:00:00
#PBS -l ncpus=28
#PBS -l mem=110GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -r y
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# The normal queue gives about 4GB per core, so 110GB needs 28 cores.
# The AUROC step uses all of them through joblib.

set -euo pipefail

echo "=== Pelka CRC merge and score ==="
date

source /g/data/gz33/beyond_gene_ontology/.venv-sae/bin/activate

: "${LAYER:?LAYER must be set explicitly — submit with: qsub -v LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path> merge_and_score.pbs.sh}"
: "${ANALYSIS_OUTPUT_DIR:?ANALYSIS_OUTPUT_DIR must be set explicitly — submit with: qsub -v LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path> merge_and_score.pbs.sh}"

N_JOBS=8              # must match aggregate_activations' -J upper bound + 1
AUROC_THRESHOLD=0.7
MIN_CELLS=5

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
# Each condition label is its own group, scored against CONTROL_LABEL.
# COMPARE_WITHIN runs one comparison per cell type, against the control cells of that type.
CONTROL_LABEL="normal"
CELL_METADATA="/g/data/gz33/beyond_gene_ontology/data/pelka_crc_HG2HCCCXY_cell_metadata.csv"
COMPARE_WITHIN="comparison_cell_type"

OUTPUT_DIR="${ANALYSIS_OUTPUT_DIR}/layer_${LAYER}"

# One BLAS thread per worker, since joblib already runs one worker per core.
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

echo "--- Merge and score: layer ${LAYER}, ${N_JOBS} Stage 1 tasks ---"
cd "${CODE_DIR}"

python -m interpret_sae.merge_and_score \
    --output_dir      "${OUTPUT_DIR}" \
    --n_jobs          "${N_JOBS}" \
    --control_label   "${CONTROL_LABEL}" \
    --cell_metadata   "${CELL_METADATA}" \
    --compare_within  "${COMPARE_WITHIN}" \
    --auroc_threshold "${AUROC_THRESHOLD}" \
    --min_cells       "${MIN_CELLS}"

echo "=== Merge and score complete ==="
echo "Matrix:    ${OUTPUT_DIR}/cell_activation_matrix.npy"
echo "Per-group: ${OUTPUT_DIR}/analysis_per_group/"
date
