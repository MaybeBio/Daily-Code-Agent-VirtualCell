#!/bin/bash
#SBATCH --job-name=celloracle
#SBATCH --cpus-per-task=8
#SBATCH --mem=300G
#SBATCH --time=24:00:00
#SBATCH --output=celloracle_%j.out
#SBATCH --error=celloracle_%j.err

set -euo pipefail

# Resolve paths from this script's own directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

SCRIPT="${SCRIPT_DIR}/celloracle_global.py"
DATA_DIR="${CELLORACLE_DATA_DIR:-${SCRIPT_DIR}/data}"
OUTPUT_ROOT="${CELLORACLE_OUTPUT_DIR:-${SCRIPT_DIR}/outputs/celloracle}"


# Usage:
#   run_celloracle.sbatch DATASET [SPECIES] [KNN_K]
if [[ $# -lt 1 || $# -gt 3 ]]; then
    echo "Usage: $0 DATASET [SPECIES] [KNN_K]"
    echo "  SPECIES: human or mouse"
    echo "  KNN_K: optional fixed KNN size"
    exit 1
fi

DATASET="$1"

# Species
if [[ $# -ge 2 ]]; then
    SPECIES="$2"
else
    if [[ "${DATASET}" == "WholeBrain_ExcitatoryNeuron" ]]; then
        SPECIES="mouse"
    else
        SPECIES="human"
    fi
fi

if [[ "${SPECIES}" != "human" && "${SPECIES}" != "mouse" ]]; then
    echo "ERROR: SPECIES must be 'human' or 'mouse'; got '${SPECIES}'."
    exit 1
fi

# Optional fixed KNN.
KNN_K="${3:-}"

INPUT_DIR="${DATA_DIR}/${DATASET}/sceptre_input"

MATRIX="${INPUT_DIR}/response_matrix.mtx"
GENES="${INPUT_DIR}/response_ids.txt"
CELLS="${INPUT_DIR}/cell_ids.txt"

OUTPUT_DIR="${OUTPUT_ROOT}/${DATASET}"
mkdir -p "${OUTPUT_DIR}"

# Check required files.
if [[ ! -f "${SCRIPT}" ]]; then
    echo "ERROR: CellOracle Python script not found: ${SCRIPT}"
    exit 1
fi

for FILE in "${MATRIX}" "${GENES}" "${CELLS}"; do
    if [[ ! -f "${FILE}" ]]; then
        echo "ERROR: Missing input file: ${FILE}"
        exit 1
    fi
done

echo "========================================"
echo "CellOracle global GRN"
echo "Dataset: ${DATASET}"
echo "Species: ${SPECIES}"

if [[ -n "${KNN_K}" ]]; then
    echo "KNN: fixed k=${KNN_K}"
else
    echo "KNN: fraction-based"
fi

echo "Script directory: ${SCRIPT_DIR}"
echo "Data directory: ${DATA_DIR}"
echo "Output directory: ${OUTPUT_DIR}"
echo "Job ID: ${SLURM_JOB_ID:-NA}"
echo "Node: $(hostname)"
echo "Start: $(date)"
echo "========================================"

CMD=(
    python "${SCRIPT}"
    --matrix "${MATRIX}"
    --genes "${GENES}"
    --cells "${CELLS}"
    --output-dir "${OUTPUT_DIR}"
    --dataset "${DATASET}"
    --species "${SPECIES}"
    --n-jobs "${SLURM_CPUS_PER_TASK:-8}"
)

if [[ -n "${KNN_K}" ]]; then
    CMD+=(--knn-k "${KNN_K}")
fi

"${CMD[@]}"

echo "========================================"
echo "Dataset ${DATASET} finished"
echo "Finished: $(date)"
echo "========================================"
