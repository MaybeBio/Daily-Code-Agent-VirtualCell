#!/bin/bash
# Tokenise Pelka CRC (flowcell HG2HCCCXY, unsorted samples; colon adenocarcinoma
# vs normal) into a Geneformer dataset.
#
# Needs the Geneformer dictionary files from envs/geneformer/download_model_data.py.
# The copies bundled with the geneformer package are Git LFS pointers, not data.

#PBS -N pelka_geneformer_tokenise
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=4:00:00
#PBS -l ncpus=20
#PBS -l mem=50GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

set -euo pipefail

echo "=== Pelka CRC Geneformer tokenise ==="
date

source /g/data/gz33/beyond_gene_ontology/.venv-geneformer/bin/activate

# The tokenizer builds its output with HF datasets, which caches under HF_HOME.
# The home directory's quota is too small, so the cache goes on scratch.
export HF_HOME="/scratch/gz33/gp1713/beyond_gene_ontology/hf_cache"

# ---------------------------------------------------------------------------
# Paths — edit before submitting
# ---------------------------------------------------------------------------

DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
INPUT_H5AD="${DATA_DIR}/pelka_crc_HG2HCCCXY_geneformer.h5ad"
OUTPUT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021"
CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
GENE_MEDIAN_FILE="${DATA_DIR}/Geneformer/geneformer/gene_median_dictionary_gc104M.pkl"
TOKEN_DICTIONARY_FILE="${DATA_DIR}/Geneformer/geneformer/token_dictionary_gc104M.pkl"
GENE_MAPPING_FILE="${DATA_DIR}/Geneformer/geneformer/ensembl_mapping_dict_gc104M.pkl"

# ---------------------------------------------------------------------------
# Derived paths
# ---------------------------------------------------------------------------

DATASET_NAME="crc_pelka2021"
OUTPUT_PREFIX="${DATASET_NAME}"
GENEFORMER_ROOT="${OUTPUT_ROOT}/geneformer"
INPUT_FOLDER="${GENEFORMER_ROOT}/adata_to_tokenise"
TOKENISED_DATA="${GENEFORMER_ROOT}/tokens/${OUTPUT_PREFIX}.dataset"

# The disease column becomes the dataset's 'condition' column, which embed.pbs.sh reads.
OBS_MAP="obs_names=obs_names,disease=condition"

# ---------------------------------------------------------------------------
# Step 1: Stage h5ad
# ---------------------------------------------------------------------------

echo "--- Step 1: Preparing h5ad ---"
mkdir -p "${INPUT_FOLDER}"
cp -f "${INPUT_H5AD}" "${INPUT_FOLDER}/${OUTPUT_PREFIX}.h5ad"
echo "Prepared: ${INPUT_FOLDER}/${OUTPUT_PREFIX}.h5ad"

# ---------------------------------------------------------------------------
# Step 2: Tokenise
# ---------------------------------------------------------------------------

echo "--- Step 2: Tokenising ---"
# Lets python -m find the token_embedding package from any working directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"
python -m token_embedding.geneformer.tokenise \
    --dataset_name  "${DATASET_NAME}" \
    --input_folder  "${INPUT_FOLDER}" \
    --output_folder "${GENEFORMER_ROOT}" \
    --output_prefix "${OUTPUT_PREFIX}" \
    --nproc         "${NCPUS}" \
    --obs_map       "${OBS_MAP}" \
    --gene_median_file      "${GENE_MEDIAN_FILE}" \
    --token_dictionary_file "${TOKEN_DICTIONARY_FILE}" \
    --gene_mapping_file     "${GENE_MAPPING_FILE}"

echo "=== Tokenise complete ==="
echo "Tokenised dataset: ${TOKENISED_DATA}"
date
