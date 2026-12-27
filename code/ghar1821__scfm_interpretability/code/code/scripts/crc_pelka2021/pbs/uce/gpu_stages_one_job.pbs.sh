#!/bin/bash
# Run embed, train_sae and aggregate_activations of the UCE pipeline for one
# layer in a single gpuvolta job.
#
# submit_pipeline.pbs.sh submits these as separate jobs, so each one waits in
# the queue. This job runs them back to back on one GPU instead. It runs, in order:
#   1. embed: extract the layer's token embeddings (embeddings.zarr) and write
#      the layer's ORA background genes.
#   2. train_sae: train the SAE on those embeddings (trainer_0/ae.pt).
#   3. aggregate_activations: parts 0 to 7, one after another, with n_jobs=8.
#      This writes the same activation_parts/part_<k>/ folders as the 8-task
#      array job, so merge_and_score and build_gene_sets read them unchanged.
#
# eval_sae, the SAE health check, is not part of this job. It runs afterwards
# as its own job (../train_sae/eval_sae.pbs.sh). Nothing else in the pipeline
# reads its output, so if it fails, only that check has to be repeated.
#
# Every output goes to the same path the normal pipeline uses.
# Each stage is skipped if its output already exists, using the same checks as
# submit_pipeline.pbs.sh. So after a failure or a walltime kill, submitting this
# job again carries on from the first stage that did not finish.
#
# Run prepare.pbs.sh first. merge_and_score.pbs.sh and build_gene_sets.pbs.sh
# run after this job, on the normal queue.
# submit_pipeline_one_gpu_job.sh submits all of them with the right dependencies.
#
# Submit on its own with:
#   qsub -v LAYER=11 gpu_stages_one_job.pbs.sh

#PBS -N pelka_uce_gpu_stages
#PBS -P gz33
#PBS -q gpuvolta
#PBS -l walltime=48:00:00
#PBS -l ncpus=12
#PBS -l ngpus=1
#PBS -l mem=96GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# walltime=48h is the longest gpuvolta allows for a 1-GPU job.
# A job killed at the walltime keeps every stage it finished.
# The stage that was running starts again from scratch on resubmit.

set -euo pipefail

: "${LAYER:?LAYER must be set explicitly. Submit with: qsub -v LAYER=<n> gpu_stages_one_job.pbs.sh}"

echo "=== Pelka CRC UCE GPU stages in one job: layer ${LAYER} ==="
date

module load cuda/12.6.2

# ---------------------------------------------------------------------------
# Paths. These match the separate stage scripts, so the outputs land in the
# same places.
# ---------------------------------------------------------------------------

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
UCE_DIR="/g/data/gz33/beyond_gene_ontology/data/UCE"
DATASET_NAME="crc_pelka2021"
PREPARED_DIR="/g/data/gz33/beyond_gene_ontology/data/uce_prepared/${DATASET_NAME}"
UCE_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/${DATASET_NAME}/uce"
BACKGROUND_CSV="/g/data/gz33/beyond_gene_ontology/output/${DATASET_NAME}/background_genes_uce_layer_${LAYER}.csv"

# Embedding extraction needs UCE, which only .venv-uce has.
# Every later stage uses .venv-sae.
UCE_PYTHON="/g/data/gz33/beyond_gene_ontology/.venv-uce/bin/python"
SAE_PYTHON="/g/data/gz33/beyond_gene_ontology/.venv-sae/bin/python"

# Lets `python -m <module>` find the project's code without changing directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

EMBEDDINGS_DIR="${UCE_ROOT}/token_embds/layer_${LAYER}"
ZARR_STORE="${EMBEDDINGS_DIR}/embeddings.zarr"
SAE_DIR="${UCE_ROOT}/sae_models/uce_layer_${LAYER}"
AE_PATH="${SAE_DIR}/trainer_0"
ANALYSIS_LAYER_DIR="${UCE_ROOT}/analysis_v2/layer_${LAYER}"

# ---------------------------------------------------------------------------
# 1. embed. Same settings as embed.pbs.sh.
# SEED fixes which genes are drawn for each cell. It must match embed.pbs.sh,
# so every layer of this dataset sees the same genes per cell.
# ---------------------------------------------------------------------------

# A finished store has completed: True in its zarr attrs.
# A store left by a killed job has no such attr and must be extracted again.
# So this tests the attr, not whether the folder exists.
embed_done() {
    "${UCE_PYTHON}" -c \
        "import zarr,sys; sys.exit(0 if zarr.open_group(sys.argv[1],mode='r').attrs.get('completed') else 1)" \
        "$1" 2>/dev/null
}

if embed_done "${ZARR_STORE}"; then
    echo "--- embed: skipped, ${ZARR_STORE} is already complete ---"
else
    echo "--- embed: extracting layer ${LAYER} ---"
    date
    # UCE reads ./model_files/... relative to the working directory, even at
    # import time, so this step runs from inside the UCE checkout.
    # The subshell keeps that directory change to this step only.
    (
        cd "${UCE_DIR}"
        PYTHONPATH="${CODE_DIR}:${UCE_DIR}" "${UCE_PYTHON}" -m token_embedding.uce.get_token_embds \
            --dataset_name    "${DATASET_NAME}" \
            --prepared_dir    "${PREPARED_DIR}" \
            --uce_dir         "${UCE_DIR}" \
            --dest_folder     "${EMBEDDINGS_DIR}" \
            --layer           "${LAYER}" \
            --seed            0 \
            --background_csv  "${BACKGROUND_CSV}" \
            --num_workers     8 \
            --prefetch_factor 4 \
            --device          cuda
    )
fi

# ---------------------------------------------------------------------------
# 2. train_sae. Same settings as train_sae.pbs.sh.
# ACTIVATION_BUFFER_SIZE and NUM_WORKERS change the shuffle, and with it the
# trained weights, so they must stay identical to train_sae.pbs.sh.
# ---------------------------------------------------------------------------

if [[ -e "${AE_PATH}/ae.pt" ]]; then
    echo "--- train_sae: skipped, ${AE_PATH}/ae.pt already exists ---"
else
    echo "--- train_sae: layer ${LAYER} ---"
    date
    "${SAE_PYTHON}" -m train_sae.train_sae \
        --config                 "${CODE_DIR}/train_sae/config_uce.json" \
        --zarr_store             "${ZARR_STORE}" \
        --save_dir               "${SAE_DIR}" \
        --model_name             UCE \
        --layer                  "${LAYER}" \
        --device                 cuda \
        --log_steps              10 \
        --activation_buffer_size 100000 \
        --num_workers            8 \
        --prefetch_factor        4
fi

# ---------------------------------------------------------------------------
# 3. aggregate_activations, parts 0 to 7 in sequence.
# Same settings as aggregate_activations.pbs.sh.
# N_JOBS must stay 8, because merge_and_score.pbs.sh and build_gene_sets.pbs.sh
# expect 8 parts.
# aggregate_activations.py writes gene_stats.npz last, so a part that has it
# is finished.
# ---------------------------------------------------------------------------

N_JOBS=8
mkdir -p "${ANALYSIS_LAYER_DIR}"

for ((JOB_INDEX = 0; JOB_INDEX < N_JOBS; JOB_INDEX++)); do
    PART_DIR="${ANALYSIS_LAYER_DIR}/activation_parts/part_${JOB_INDEX}"
    if [[ -e "${PART_DIR}/gene_stats.npz" ]]; then
        echo "--- aggregate_activations part ${JOB_INDEX}: skipped, already finished ---"
        continue
    fi
    echo "--- aggregate_activations part ${JOB_INDEX} of ${N_JOBS} ---"
    date
    "${SAE_PYTHON}" -m interpret_sae.aggregate_activations \
        --zarr_store "${ZARR_STORE}" \
        --layer      "${LAYER}" \
        --ae_path    "${AE_PATH}" \
        --output_dir "${ANALYSIS_LAYER_DIR}" \
        --job_index  "${JOB_INDEX}" \
        --n_jobs     "${N_JOBS}" \
        --batch_size 16384 \
        --device     cuda
done

echo "=== embed, train_sae and aggregate_activations for layer ${LAYER} complete ==="
date
