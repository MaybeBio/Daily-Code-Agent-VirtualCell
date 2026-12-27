#!/bin/bash
# aggregate_activations.pbs.sh for the scrambled-label control, on gpuhopper.
#
# Submit: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path>,JOB_OFFSET=0,SCRAMBLE_SEED=<n> aggregate_activations_scrambled.pbs.sh
#
# The shuffle puts nearly every cell in every task, so the per-cell accumulators
# are about 46GB for Geneformer and 51GB for UCE. They stay on the GPU and do
# not fit a 32GB V100. scGPT's control fits and uses aggregate_activations.pbs.sh.

#PBS -N k562_aggregate_activations_scrambled
#PBS -P gz33
#PBS -q gpuhopper
#PBS -l walltime=24:00:00
#PBS -l ncpus=12
#PBS -l ngpus=1
#PBS -l mem=128GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -J 0-7
#PBS -r y
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/k562/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/k562/

# mem=128GB covers copying the accumulators to host memory to save them.

set -euo pipefail

: "${JOB_OFFSET:?JOB_OFFSET must be set explicitly by the submitting orchestrator}"
JOB_INDEX=$((JOB_OFFSET + PBS_ARRAY_INDEX))

echo "=== K562 aggregate activations (scrambled control) — job ${JOB_INDEX} (chunk offset ${JOB_OFFSET}, array task ${PBS_ARRAY_INDEX}) ==="
date

module load cuda/12.6.2

source /g/data/gz33/beyond_gene_ontology/.venv-sae/bin/activate

# ---------------------------------------------------------------------------
# Paths — edit before submitting
# ---------------------------------------------------------------------------

: "${MODEL:?MODEL must be set explicitly — submit with: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path>,JOB_OFFSET=0,SCRAMBLE_SEED=<n> aggregate_activations_scrambled.pbs.sh}"
: "${LAYER:?LAYER must be set explicitly — submit with: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path>,JOB_OFFSET=0,SCRAMBLE_SEED=<n> aggregate_activations_scrambled.pbs.sh}"
: "${ANALYSIS_OUTPUT_DIR:?ANALYSIS_OUTPUT_DIR must be set explicitly — submit with: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER=<n>,ANALYSIS_OUTPUT_DIR=<path>,JOB_OFFSET=0,SCRAMBLE_SEED=<n> aggregate_activations_scrambled.pbs.sh}"

# Set RANDOM_INIT_SEED to use the SAE trained on embeddings from untrained weights.
RANDOM_INIT_SEED="${RANDOM_INIT_SEED:-}"

# Every task builds the same shuffled row order from this seed and labels its
# activations with its own slice of it, so together the tasks use every
# metadata row once.
: "${SCRAMBLE_SEED:?SCRAMBLE_SEED must be set explicitly — this script is only for the scrambled control}"

N_JOBS=8   # must match the -J upper bound + 1, and --n_jobs in merge_and_score and build_gene_sets

# Token rows per forward pass. An H200 has room for a larger batch than a V100.
BATCH_SIZE=65536

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
GENEFORMER_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/k562_essential/geneformer"
SCGPT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/k562_essential/scgpt"
UCE_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/k562_essential/uce"

case "${MODEL}" in
    geneformer)
        if [[ -n "${RANDOM_INIT_SEED}" ]]; then
            ZARR_STORE="${GENEFORMER_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${GENEFORMER_ROOT}/sae_models_random_init_seed${RANDOM_INIT_SEED}/geneformer_layer_${LAYER}/trainer_0"
        else
            ZARR_STORE="${GENEFORMER_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${GENEFORMER_ROOT}/sae_models/geneformer_layer_${LAYER}/trainer_0"
        fi
        ;;
    scgpt)
        if [[ -n "${RANDOM_INIT_SEED}" ]]; then
            ZARR_STORE="${SCGPT_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${SCGPT_ROOT}/sae_models_random_init_seed${RANDOM_INIT_SEED}/scgpt_layer_${LAYER}/trainer_0"
        else
            ZARR_STORE="${SCGPT_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${SCGPT_ROOT}/sae_models/scgpt_layer_${LAYER}/trainer_0"
        fi
        ;;
    uce)
        if [[ -n "${RANDOM_INIT_SEED}" ]]; then
            ZARR_STORE="${UCE_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${UCE_ROOT}/sae_models_random_init_seed${RANDOM_INIT_SEED}/uce_layer_${LAYER}/trainer_0"
        else
            ZARR_STORE="${UCE_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
            AE_PATH="${UCE_ROOT}/sae_models/uce_layer_${LAYER}/trainer_0"
        fi
        ;;
    *)
        echo "Unknown MODEL: ${MODEL} (expected geneformer, scgpt or uce)" >&2
        exit 1
        ;;
esac

OUTPUT_DIR="${ANALYSIS_OUTPUT_DIR}/layer_${LAYER}"

# ---------------------------------------------------------------------------

echo "--- Aggregate activations: ${MODEL} layer ${LAYER} (job ${JOB_INDEX} of ${N_JOBS}) ---"
mkdir -p "${OUTPUT_DIR}"

cd "${CODE_DIR}"

SCRAMBLE_ARGS=()
if [[ -n "${SCRAMBLE_SEED}" ]]; then
    echo "Scrambled control: seed ${SCRAMBLE_SEED}"
    SCRAMBLE_ARGS=(--scramble_seed "${SCRAMBLE_SEED}")
fi

python -m interpret_sae.aggregate_activations \
    --zarr_store "${ZARR_STORE}" \
    --layer      "${LAYER}" \
    --ae_path    "${AE_PATH}" \
    --output_dir "${OUTPUT_DIR}" \
    --job_index  "${JOB_INDEX}" \
    --n_jobs     "${N_JOBS}" \
    --batch_size "${BATCH_SIZE}" \
    --device     cuda \
    "${SCRAMBLE_ARGS[@]}"

echo "=== Job ${JOB_INDEX} complete ==="
echo "Output: ${OUTPUT_DIR}/activation_parts/part_${JOB_INDEX}"
date
