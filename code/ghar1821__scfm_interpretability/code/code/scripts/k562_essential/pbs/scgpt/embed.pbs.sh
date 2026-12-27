#!/bin/bash
# Extract scGPT token embeddings for one layer of K562 Perturb-seq, in one job.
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

#PBS -N k562_scgpt_embed
#PBS -P gz33
#PBS -q gpuhopper
#PBS -l walltime=24:00:00
#PBS -l ncpus=12
#PBS -l ngpus=1
#PBS -l mem=100GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/k562/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/k562/

# Layer 11 took 2h16m on gpuhopper. The walltime leaves a wide margin because the job cannot resume.
# To run on gpuvolta instead, also lower mem to 96GB (the per-GPU limit there) and raise the walltime.

set -euo pipefail

: "${LAYER:?LAYER must be set explicitly — submit with: qsub -v LAYER=<n> embed.pbs.sh}"

echo "=== K562 scGPT embed — layer ${LAYER} ==="
date

module load cuda/12.6.2

source /g/data/gz33/beyond_gene_ontology/.venv-scgpt/bin/activate

# ---------------------------------------------------------------------------
# Paths — edit before submitting
# ---------------------------------------------------------------------------

DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
OUTPUT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/k562_essential"
CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
SCGPT_MODEL_DIR="${DATA_DIR}/scGPT_human"

# Set RANDOM_INIT_SEED to use untrained weights instead of the pretrained model.
RANDOM_INIT_SEED="${RANDOM_INIT_SEED:-}"

# The gene cap per cell (MAX_LEN) is set in tokenise.pbs.sh, not here.

# DataLoader settings. They affect speed only, not the output.
BATCH_SIZE="${BATCH_SIZE:-128}"
NUM_WORKERS="${NUM_WORKERS:-4}"
PREFETCH_FACTOR="${PREFETCH_FACTOR:-4}"

# ---------------------------------------------------------------------------
# Derived paths
# ---------------------------------------------------------------------------

DATASET_NAME="k562_essential"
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

# The K562 tokenised dataset used here names the perturbed-gene column perturbed_gene_symbol.
# The current tokenise.py names it condition, so change this if you re-tokenise.
python -m token_embedding.scgpt.get_token_embds \
    --condition_key   perturbed_gene_symbol \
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
