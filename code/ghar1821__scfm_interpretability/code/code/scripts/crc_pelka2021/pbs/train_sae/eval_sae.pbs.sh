#!/bin/bash
# Evaluate a trained SAE on the token embeddings of one layer of Pelka CRC.
# Shared by all three models.
# Submit: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n> eval_sae.pbs.sh
# Valid layers: Geneformer-V2-104M_CLcancer 0-12, scGPT_pancancer 1-12, UCE 1-33.

#PBS -N pelka_eval_sae
#PBS -P gz33
#PBS -q gpuvolta
#PBS -l walltime=24:00:00
#PBS -l ncpus=12
#PBS -l ngpus=1
#PBS -l mem=96GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

set -euo pipefail

module load cuda/12.6.2

source /g/data/gz33/beyond_gene_ontology/.venv-sae/bin/activate

# ---------------------------------------------------------------------------
# Paths — edit before submitting
# ---------------------------------------------------------------------------

: "${MODEL:?MODEL must be set explicitly — submit with: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n> eval_sae.pbs.sh}"
: "${LAYER:?LAYER must be set explicitly — submit with: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n> eval_sae.pbs.sh}"

# Set RANDOM_INIT_SEED to evaluate the SAE trained on embeddings from untrained weights.
RANDOM_INIT_SEED="${RANDOM_INIT_SEED:-}"

echo "=== Pelka CRC SAE evaluation: ${MODEL} layer ${LAYER} ==="
date

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
GENEFORMER_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/geneformer"
SCGPT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/scgpt"
UCE_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/uce"

BUFFER_BATCH_SIZE=5120

# Evaluates every row of the layer, and nested random samples of 10%, 20%, ... 90%
# of the rows, in one pass. Each sample's metrics are under "eval_res_by_sample" in the JSON.
# FRACTIONS is colon-separated because qsub -v splits on commas:
#   qsub -v MODEL=uce,LAYER=32,FRACTIONS=0.05:0.5:1.0 eval_sae.pbs.sh
FRACTIONS="${FRACTIONS:-0.1:0.2:0.3:0.4:0.5:0.6:0.7:0.8:0.9:1.0}"
SAMPLE_SEED="${SAMPLE_SEED:-0}"

case "${MODEL}" in
    geneformer)
        if [[ -n "${RANDOM_INIT_SEED}" ]]; then
            ZARR_STORE="${GENEFORMER_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${GENEFORMER_ROOT}/sae_models_random_init_seed${RANDOM_INIT_SEED}/geneformer_layer_${LAYER}/trainer_0"
            EVAL_OUT_DIR="${GENEFORMER_ROOT}/eval_results_random_init_seed${RANDOM_INIT_SEED}"
        else
            ZARR_STORE="${GENEFORMER_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${GENEFORMER_ROOT}/sae_models/geneformer_layer_${LAYER}/trainer_0"
            EVAL_OUT_DIR="${GENEFORMER_ROOT}/eval_results"
        fi
        ;;
    scgpt)
        if [[ -n "${RANDOM_INIT_SEED}" ]]; then
            ZARR_STORE="${SCGPT_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${SCGPT_ROOT}/sae_models_random_init_seed${RANDOM_INIT_SEED}/scgpt_layer_${LAYER}/trainer_0"
            EVAL_OUT_DIR="${SCGPT_ROOT}/eval_results_random_init_seed${RANDOM_INIT_SEED}"
        else
            ZARR_STORE="${SCGPT_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${SCGPT_ROOT}/sae_models/scgpt_layer_${LAYER}/trainer_0"
            EVAL_OUT_DIR="${SCGPT_ROOT}/eval_results"
        fi
        ;;
    uce)
        if [[ -n "${RANDOM_INIT_SEED}" ]]; then
            ZARR_STORE="${UCE_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${UCE_ROOT}/sae_models_random_init_seed${RANDOM_INIT_SEED}/uce_layer_${LAYER}/trainer_0"
            EVAL_OUT_DIR="${UCE_ROOT}/eval_results_random_init_seed${RANDOM_INIT_SEED}"
        else
            ZARR_STORE="${UCE_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${UCE_ROOT}/sae_models/uce_layer_${LAYER}/trainer_0"
            EVAL_OUT_DIR="${UCE_ROOT}/eval_results"
        fi
        ;;
    *)
        echo "Unknown MODEL: ${MODEL} (expected geneformer, scgpt or uce)" >&2
        exit 1
        ;;
esac

# ---------------------------------------------------------------------------

OUTPUT_FILE="${EVAL_OUT_DIR}/layer_${LAYER}.json"

mkdir -p "${EVAL_OUT_DIR}"

cd "${CODE_DIR}"

python -m train_sae.eval_sae \
    --ae_path           "${AE_PATH}" \
    --zarr_store        "${ZARR_STORE}" \
    --layer             "${LAYER}" \
    --output_filename   "${OUTPUT_FILE}" \
    --buffer_batch_size "${BUFFER_BATCH_SIZE}" \
    --fractions         ${FRACTIONS//:/ } \
    --sample_seed       "${SAMPLE_SEED}" \
    --device            cuda

echo "=== Layer ${LAYER} evaluation complete ==="
echo "Results: ${OUTPUT_FILE}"
date
