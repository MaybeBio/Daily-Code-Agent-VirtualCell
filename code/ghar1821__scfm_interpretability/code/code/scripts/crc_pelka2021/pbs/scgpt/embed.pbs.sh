#!/bin/bash
# Extract scGPT token embeddings for one layer of Pelka CRC, in one job.
# Writes SCGPT_ROOT/token_embds/layer_<LAYER>/embeddings.zarr.
#
# Needs the tokenised dataset from tokenise.pbs.sh.
#   qsub -v LAYER=<n> embed.pbs.sh
# With RANDOM_INIT_SEED set, it uses untrained weights and writes to
# token_embds_random_init_seed<N>/ instead.
#
# Extraction cannot resume: a killed job starts again from an empty store.
# The store is marked complete only if its row count matches the count
# predicted from the tokenised dataset.

#PBS -N pelka_scgpt_embed
#PBS -P gz33
#PBS -q gpuvolta
#PBS -l walltime=08:00:00
#PBS -l ncpus=12
#PBS -l ngpus=1
#PBS -l mem=96GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# The walltime leaves a wide margin because the job cannot resume.
# mem=96GB is the most one GPU can request on gpuvolta.

set -euo pipefail

: "${LAYER:?LAYER must be set explicitly — submit with: qsub -v LAYER=<n> embed.pbs.sh}"

echo "=== Pelka CRC scGPT embed — layer ${LAYER} ==="
date

module load cuda/12.6.2

source /g/data/gz33/beyond_gene_ontology/.venv-scgpt/bin/activate

# ---------------------------------------------------------------------------
# Paths — edit before submitting
# ---------------------------------------------------------------------------

DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
OUTPUT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021"
CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
SCGPT_MODEL_DIR="${DATA_DIR}/scGPT_pancancer"

# Set RANDOM_INIT_SEED to use untrained weights instead of the pretrained model.
RANDOM_INIT_SEED="${RANDOM_INIT_SEED:-}"

# The gene cap per cell (MAX_LEN) is set in tokenise.pbs.sh, not here.

# DataLoader settings. A batch of 32 fits a V100's 32GB.
# The batch size changes the embeddings only at rounding level.
BATCH_SIZE="${BATCH_SIZE:-32}"
NUM_WORKERS="${NUM_WORKERS:-4}"
PREFETCH_FACTOR="${PREFETCH_FACTOR:-4}"

# ---------------------------------------------------------------------------
# Derived paths
# ---------------------------------------------------------------------------

DATASET_NAME="crc_pelka2021"
OUTPUT_PREFIX="${DATASET_NAME}"
SCGPT_ROOT="${OUTPUT_ROOT}/scgpt"
TOKENISED_DATA="${SCGPT_ROOT}/tokens/${OUTPUT_PREFIX}.dataset"
if [[ -n "${RANDOM_INIT_SEED}" ]]; then
    DEST_FOLDER="${SCGPT_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}"
else
    DEST_FOLDER="${SCGPT_ROOT}/token_embds/layer_${LAYER}"
fi

RANDOM_INIT_ARGS=()
if [[ -n "${RANDOM_INIT_SEED}" ]]; then
    RANDOM_INIT_ARGS=(--random_init --random_init_seed "${RANDOM_INIT_SEED}")
fi

# ---------------------------------------------------------------------------
# Extract embeddings for the whole dataset
# ---------------------------------------------------------------------------

echo "--- Extracting layer ${LAYER} embeddings (whole dataset, single job) ---"
mkdir -p "${DEST_FOLDER}"

cd "${CODE_DIR}"

# tokenise.py writes each cell's tissue (tumour or normal) to the 'condition' column.
python -m token_embedding.scgpt.get_token_embds \
    --condition_key   condition \
    --dataset_name    "${DATASET_NAME}" \
    --tokenised_data  "${TOKENISED_DATA}" \
    --dest_folder     "${DEST_FOLDER}" \
    --model_dir       "${SCGPT_MODEL_DIR}" \
    --batch_size      "${BATCH_SIZE}" \
    --layer           "${LAYER}" \
    --num_workers     "${NUM_WORKERS}" \
    --prefetch_factor "${PREFETCH_FACTOR}" \
    --device          "cuda" \
    "${RANDOM_INIT_ARGS[@]}"

echo "=== Layer ${LAYER} complete ==="
echo "Output: ${DEST_FOLDER}/embeddings.zarr"
date
