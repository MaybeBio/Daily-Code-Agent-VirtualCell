#!/bin/bash
# Train an SAE on the token embeddings of one layer of Pelka CRC.
# Shared by all three models; only the paths, the SAE config and --model_name differ.
# Submit: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n> train_sae.pbs.sh
# Valid layers: Geneformer-V2-104M_CLcancer 0-12, scGPT_pancancer 1-12, UCE 1-33.

#PBS -N pelka_train_sae
#PBS -P gz33
#PBS -q gpuvolta
#PBS -l walltime=24:00:00
#PBS -l ncpus=12
#PBS -l ngpus=1
#PBS -l mem=96GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# Training cannot resume, so the walltime leaves a wide margin.

set -euo pipefail

module load cuda/12.6.2

source /g/data/gz33/beyond_gene_ontology/.venv-sae/bin/activate

# ---------------------------------------------------------------------------
# Paths — edit before submitting
# ---------------------------------------------------------------------------

: "${MODEL:?MODEL must be set explicitly — submit with: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n> train_sae.pbs.sh}"
: "${LAYER:?LAYER must be set explicitly — submit with: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n> train_sae.pbs.sh}"

# Set RANDOM_INIT_SEED to train on the embeddings from untrained weights.
# It must match the seed those embeddings were extracted with.
RANDOM_INIT_SEED="${RANDOM_INIT_SEED:-}"

# ACTIVATION_BUFFER_SIZE and NUM_WORKERS change the shuffle order, and so the
# trained weights. Keep them the same across runs you compare.
# PREFETCH_FACTOR affects speed only.
ACTIVATION_BUFFER_SIZE=100000
NUM_WORKERS="${NUM_WORKERS:-8}"
PREFETCH_FACTOR="${PREFETCH_FACTOR:-4}"

echo "=== Pelka CRC SAE training: ${MODEL} layer ${LAYER} ==="
date

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
GENEFORMER_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/geneformer"
SCGPT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/scgpt"
UCE_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/uce"

case "${MODEL}" in
    geneformer)
        if [[ -n "${RANDOM_INIT_SEED}" ]]; then
            ZARR_STORE="${GENEFORMER_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}/embeddings.zarr"
            SAVE_DIR="${GENEFORMER_ROOT}/sae_models_random_init_seed${RANDOM_INIT_SEED}/geneformer_layer_${LAYER}"
        else
            ZARR_STORE="${GENEFORMER_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
            SAVE_DIR="${GENEFORMER_ROOT}/sae_models/geneformer_layer_${LAYER}"
        fi
        # The cancer model's embeddings are 768 dims, not V2-316M's 1152.
CONFIG="${CODE_DIR}/train_sae/config_geneformer_cancer.json"
        MODEL_NAME="Geneformer"
        ;;
    scgpt)
        if [[ -n "${RANDOM_INIT_SEED}" ]]; then
            ZARR_STORE="${SCGPT_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}/embeddings.zarr"
            SAVE_DIR="${SCGPT_ROOT}/sae_models_random_init_seed${RANDOM_INIT_SEED}/scgpt_layer_${LAYER}"
        else
            ZARR_STORE="${SCGPT_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
            SAVE_DIR="${SCGPT_ROOT}/sae_models/scgpt_layer_${LAYER}"
        fi
        CONFIG="${CODE_DIR}/train_sae/config_scgpt.json"
        MODEL_NAME="scGPT"
        ;;
    uce)
        if [[ -n "${RANDOM_INIT_SEED}" ]]; then
            ZARR_STORE="${UCE_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}/embeddings.zarr"
            SAVE_DIR="${UCE_ROOT}/sae_models_random_init_seed${RANDOM_INIT_SEED}/uce_layer_${LAYER}"
        else
            ZARR_STORE="${UCE_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
            SAVE_DIR="${UCE_ROOT}/sae_models/uce_layer_${LAYER}"
        fi
        CONFIG="${CODE_DIR}/train_sae/config_uce.json"
        MODEL_NAME="UCE"
        ;;
    *)
        echo "Unknown MODEL: ${MODEL} (expected geneformer, scgpt or uce)" >&2
        exit 1
        ;;
esac

# ---------------------------------------------------------------------------

cd "${CODE_DIR}"

python -m train_sae.train_sae \
    --config        "${CONFIG}" \
    --zarr_store    "${ZARR_STORE}" \
    --save_dir      "${SAVE_DIR}" \
    --model_name    "${MODEL_NAME}" \
    --layer         "${LAYER}" \
    --device        cuda \
    --log_steps     10 \
    --activation_buffer_size "${ACTIVATION_BUFFER_SIZE}" \
    --num_workers     "${NUM_WORKERS}" \
    --prefetch_factor "${PREFETCH_FACTOR}"

echo "=== Layer ${LAYER} training complete ==="
echo "Saved to: ${SAVE_DIR}"
date
