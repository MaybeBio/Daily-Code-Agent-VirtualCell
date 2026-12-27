#!/bin/bash
# Tokenise the preprocessed K562 data into per-cell scGPT gene-token sequences.
#
# Reads the .h5ad written by code/notebooks/k562_essential/scgpt_preprocessing.ipynb.
# Run this before pbs/scgpt/embed.pbs.sh.

#PBS -N k562_scgpt_tokenise
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=4:00:00
#PBS -l ncpus=20
#PBS -l mem=120GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/k562/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/k562/

set -euo pipefail

echo "=== K562 scGPT tokenise ==="
date

source /g/data/gz33/beyond_gene_ontology/.venv-scgpt/bin/activate

# The tokenizer builds its output with HF datasets, which caches under HF_HOME.
# The home directory's quota is too small, so the cache goes on scratch.
export HF_HOME="/scratch/gz33/gp1713/beyond_gene_ontology/hf_cache"

# ---------------------------------------------------------------------------
# Paths — edit before submitting
# ---------------------------------------------------------------------------

OUTPUT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/k562_essential"
CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
SCGPT_MODEL_DIR="${DATA_DIR}/scGPT_human"

# ---------------------------------------------------------------------------
# Derived paths
# ---------------------------------------------------------------------------

DATASET_NAME="k562_essential"
OUTPUT_PREFIX="${DATASET_NAME}"
SCGPT_ROOT="${OUTPUT_ROOT}/scgpt"
PREPROCESSED_H5AD="${DATA_DIR}/${OUTPUT_PREFIX}_scgpt_preprocessed.h5ad"

# 1200 is scGPT_human's pretraining sequence length (max_seq_len in args.json).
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
    --condition_key      gene \
    --max_len            "${MAX_LEN}" \
    --seed               "${SEED}"

echo "=== Tokenise complete ==="
echo "Tokenised dataset: ${SCGPT_ROOT}/tokens/${OUTPUT_PREFIX}.dataset"
date
