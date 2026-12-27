#!/bin/bash
# Extract Geneformer token embeddings for one layer of Pelka CRC, in one job.
# Writes GENEFORMER_ROOT/token_embds/layer_<LAYER>/embeddings.zarr.
#
# Needs the tokenised dataset from tokenise.pbs.sh.
#   qsub -v LAYER=11 embed.pbs.sh
# With RANDOM_INIT_SEED set, it uses untrained weights and writes to
# token_embds_random_init_seed<N>/ instead.

#PBS -N pelka_geneformer_embed
#PBS -P gz33
#PBS -q gpuhopper
#PBS -l walltime=24:00:00
#PBS -l ncpus=12
#PBS -l ngpus=1
#PBS -l mem=100GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# The walltime is far above the expected run time of under an hour.
# Extraction cannot resume, so a job killed at the limit has to start again.

set -euo pipefail

: "${LAYER:?LAYER must be set explicitly — submit with: qsub -v LAYER=<n> embed.pbs.sh}"

echo "=== Pelka CRC Geneformer embed — layer ${LAYER} ==="
date

module load cuda/12.6.2

source /g/data/gz33/beyond_gene_ontology/.venv-geneformer/bin/activate

# ---------------------------------------------------------------------------
# Paths — edit before submitting
# ---------------------------------------------------------------------------

DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
OUTPUT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021"
CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
# The cancer-tuned Geneformer: V2-104M further pretrained on cancer cells.
# It has 12 layers of 768 dims and uses the same gc104M dictionaries as V2-316M.
MODEL_PATH="${DATA_DIR}/Geneformer/Geneformer-V2-104M_CLcancer"
TOKEN_DICT_PATH="${DATA_DIR}/Geneformer/geneformer/token_dictionary_gc104M.pkl"

# Set RANDOM_INIT_SEED to use untrained weights instead of the pretrained model.
RANDOM_INIT_SEED="${RANDOM_INIT_SEED:-}"

# DataLoader settings. They affect speed only, not the output.
NUM_WORKERS="${NUM_WORKERS:-4}"
PREFETCH_FACTOR="${PREFETCH_FACTOR:-4}"

# ---------------------------------------------------------------------------
# Derived paths
# ---------------------------------------------------------------------------

DATASET_NAME="crc_pelka2021"
OUTPUT_PREFIX="${DATASET_NAME}"
GENEFORMER_ROOT="${OUTPUT_ROOT}/geneformer"
TOKENISED_DATA="${GENEFORMER_ROOT}/tokens/${OUTPUT_PREFIX}.dataset"
if [[ -n "${RANDOM_INIT_SEED}" ]]; then
    DEST_FOLDER="${GENEFORMER_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}"
else
    DEST_FOLDER="${GENEFORMER_ROOT}/token_embds/layer_${LAYER}"
fi

BATCH_SIZE="${BATCH_SIZE:-128}"

RANDOM_INIT_ARGS=()
if [[ -n "${RANDOM_INIT_SEED}" ]]; then
    RANDOM_INIT_ARGS=(--random_init --random_init_seed "${RANDOM_INIT_SEED}")
fi

# ---------------------------------------------------------------------------
# Extract embeddings for every cell
# ---------------------------------------------------------------------------

echo "--- Extracting layer ${LAYER} embeddings, all cells in one job ---"
mkdir -p "${DEST_FOLDER}"

cd "${CODE_DIR}"

# tokenise.pbs.sh stores each cell's tissue (tumour or normal) in the 'condition' column.
python -m token_embedding.geneformer.get_token_embds \
    --condition_key   condition \
    --dataset_name    "${DATASET_NAME}" \
    --tokenised_data  "${TOKENISED_DATA}" \
    --dest_folder     "${DEST_FOLDER}" \
    --model_path      "${MODEL_PATH}" \
    --token_dict_path "${TOKEN_DICT_PATH}" \
    --batch_size      "${BATCH_SIZE}" \
    --layer           "${LAYER}" \
    --num_workers     "${NUM_WORKERS}" \
    --prefetch_factor "${PREFETCH_FACTOR}" \
    --device          cuda \
    ${RANDOM_INIT_ARGS[@]+"${RANDOM_INIT_ARGS[@]}"}

echo "=== Embed complete ==="
echo "Output: ${DEST_FOLDER}/embeddings.zarr"
date
