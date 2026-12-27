#!/bin/bash
# Tokenise the preprocessed Pelka CRC data into per-cell scGPT gene-token sequences.
#
# Reads the .h5ad written by code/notebooks/crc_pelka2021/preprocess_pelka_data.ipynb.
# Run this before pbs/scgpt/embed.pbs.sh.

#PBS -N pelka_scgpt_tokenise
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=4:00:00
#PBS -l ncpus=20
#PBS -l mem=120GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

set -euo pipefail

echo "=== Pelka CRC scGPT tokenise ==="
date

source /g/data/gz33/beyond_gene_ontology/.venv-scgpt/bin/activate

# The tokenizer builds its output with HF datasets, which caches under HF_HOME.
# The home directory's quota is too small, so the cache goes on scratch.
export HF_HOME="/scratch/gz33/gp1713/beyond_gene_ontology/hf_cache"

# ---------------------------------------------------------------------------
# Paths — edit before submitting
# ---------------------------------------------------------------------------

OUTPUT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021"
CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
SCGPT_MODEL_DIR="${DATA_DIR}/scGPT_pancancer"

# ---------------------------------------------------------------------------
# Derived paths
# ---------------------------------------------------------------------------

DATASET_NAME="crc_pelka2021"
OUTPUT_PREFIX="${DATASET_NAME}"
SCGPT_ROOT="${OUTPUT_ROOT}/scgpt"
PREPROCESSED_H5AD="${DATA_DIR}/pelka_crc_HG2HCCCXY_scgpt_preprocessed.h5ad"

# 1200 is scGPT_pancancer's pretraining sequence length (max_seq_len in args.json).
# Cells with more expressed genes keep a random 1200 of them, as in pretraining.
# The cap is set at tokenisation so every layer and control sees the same genes per cell.
# SEED fixes which genes are kept.
MAX_LEN=1200
SEED=0

cd "${CODE_DIR}"

echo "--- Tokenising for scGPT ---"
python -m token_embedding.scgpt.tokenise \
    --dataset_name       "${DATASET_NAME}" \
    --preprocessed_h5ad  "${PREPROCESSED_H5AD}" \
    --output_folder      "${SCGPT_ROOT}" \
    --output_prefix      "${OUTPUT_PREFIX}" \
    --model_dir          "${SCGPT_MODEL_DIR}" \
    --gene_symbol_col    feature_name \
    --condition_key      disease \
    --max_len            "${MAX_LEN}" \
    --seed               "${SEED}"

echo "=== Tokenise complete ==="
echo "Tokenised dataset: ${SCGPT_ROOT}/tokens/${OUTPUT_PREFIX}.dataset"
date
