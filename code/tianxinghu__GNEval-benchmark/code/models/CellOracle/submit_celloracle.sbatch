#!/bin/bash

set -euo pipefail

# Resolve paths from this script's own directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

DATA_DIR="${CELLORACLE_DATA_DIR:-${SCRIPT_DIR}/data}"
JOB_SCRIPT="${SCRIPT_DIR}/run_celloracle.sbatch"
LOG_DIR="${SCRIPT_DIR}/logs"

# Benchmark-specific KNN safeguard.
KNN_CELL_THRESHOLD=300000
KNN_K_LARGE=500

mkdir -p "${LOG_DIR}"

if [[ ! -f "${JOB_SCRIPT}" ]]; then
    echo "ERROR: Job script not found: ${JOB_SCRIPT}"
    exit 1
fi

if [[ ! -d "${DATA_DIR}" ]]; then
    echo "ERROR: Data directory not found: ${DATA_DIR}"
    exit 1
fi

# Find immediate dataset directories.
mapfile -t DATASETS < <(
    find "${DATA_DIR}" \
        -mindepth 1 \
        -maxdepth 1 \
        -type d \
        ! -name ".ipynb_checkpoints" \
        -printf "%f\n" \
        | sort
)

echo "Found ${#DATASETS[@]} dataset directories."

for DATASET in "${DATASETS[@]}"; do

    INPUT_DIR="${DATA_DIR}/${DATASET}/sceptre_input"

    MATRIX="${INPUT_DIR}/response_matrix.mtx"
    GENES="${INPUT_DIR}/response_ids.txt"
    CELLS="${INPUT_DIR}/cell_ids.txt"

    if [[ ! -f "${MATRIX}" || ! -f "${GENES}" || ! -f "${CELLS}" ]]; then
        echo "Skipping ${DATASET}: required sceptre_input files not found."
        continue
    fi

    # Species
    if [[ "${DATASET}" == "WholeBrain_ExcitatoryNeuron" ]]; then
        SPECIES="mouse"
    else
        SPECIES="human"
    fi

    # Number of cells = number of non-empty IDs in cell_ids.txt.
    N_CELLS=$(grep -cve '^[[:space:]]*$' "${CELLS}")

    if (( N_CELLS > KNN_CELL_THRESHOLD )); then
        KNN_K="${KNN_K_LARGE}"

        echo "Submitting: ${DATASET}"
        echo "  Cells: ${N_CELLS}"
        echo "  Species: ${SPECIES}"
        echo "  KNN: fixed k=${KNN_K}"

        sbatch \
            --chdir="${SCRIPT_DIR}" \
            --job-name="celloracle_${DATASET}" \
            --output="${LOG_DIR}/celloracle_${DATASET}_%j.out" \
            --error="${LOG_DIR}/celloracle_${DATASET}_%j.err" \
            "${JOB_SCRIPT}" \
            "${DATASET}" \
            "${SPECIES}" \
            "${KNN_K}"
    else
        echo "Submitting: ${DATASET}"
        echo "  Cells: ${N_CELLS}"
        echo "  Species: ${SPECIES}"
        echo "  KNN: fraction-based"

        sbatch \
            --chdir="${SCRIPT_DIR}" \
            --job-name="celloracle_${DATASET}" \
            --output="${LOG_DIR}/celloracle_${DATASET}_%j.out" \
            --error="${LOG_DIR}/celloracle_${DATASET}_%j.err" \
            "${JOB_SCRIPT}" \
            "${DATASET}" \
            "${SPECIES}"
    fi

done
