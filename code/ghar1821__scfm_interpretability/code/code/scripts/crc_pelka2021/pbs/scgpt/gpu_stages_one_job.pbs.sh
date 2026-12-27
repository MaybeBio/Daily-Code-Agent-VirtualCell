#!/bin/bash
# Run embed, train_sae and aggregate_activations of the scGPT pipeline for one
# layer in a single gpuvolta job.
#
# submit_pipeline.pbs.sh submits these as separate jobs, so each one waits in
# the queue. This job runs them back to back on one GPU instead. It runs, in order:
#   1. embed: extract the layer's token embeddings (embeddings.zarr).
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
# Run tokenise.pbs.sh first. merge_and_score.pbs.sh and build_gene_sets.pbs.sh
# run after this job, on the normal queue.
# submit_pipeline_one_gpu_job.sh submits all of them with the right dependencies.
#
# Submit on its own with:
#   qsub -v LAYER=11 gpu_stages_one_job.pbs.sh
#
# This is the real pipeline only. The random-init and scrambled-label controls
# still go through submit_pipeline.pbs.sh.

#PBS -N pelka_scgpt_gpu_stages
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

echo "=== Pelka CRC scGPT GPU stages in one job: layer ${LAYER} ==="
date

module load cuda/12.6.2

# ---------------------------------------------------------------------------
# Paths. These match the separate stage scripts, so the outputs land in the
# same places.
# ---------------------------------------------------------------------------

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
SCGPT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/scgpt"

# Embedding extraction needs the scGPT package, which only .venv-scgpt has.
# Every later stage uses .venv-sae.
SCGPT_PYTHON="/g/data/gz33/beyond_gene_ontology/.venv-scgpt/bin/python"
SAE_PYTHON="/g/data/gz33/beyond_gene_ontology/.venv-sae/bin/python"

# Lets `python -m <module>` find the project's code without changing directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

TOKENISED_DATA="${SCGPT_ROOT}/tokens/crc_pelka2021.dataset"
EMBEDDINGS_DIR="${SCGPT_ROOT}/token_embds/layer_${LAYER}"
ZARR_STORE="${EMBEDDINGS_DIR}/embeddings.zarr"
SAE_DIR="${SCGPT_ROOT}/sae_models/scgpt_layer_${LAYER}"
AE_PATH="${SAE_DIR}/trainer_0"
ANALYSIS_LAYER_DIR="${SCGPT_ROOT}/analysis_v2/layer_${LAYER}"

# ---------------------------------------------------------------------------
# 1. embed. Same settings as embed.pbs.sh on gpuvolta.
# ---------------------------------------------------------------------------

# A finished store has completed: True in its zarr attrs.
# A store left by a killed job has no such attr and must be extracted again.
# So this tests the attr, not whether the folder exists.
embed_done() {
    "${SCGPT_PYTHON}" -c \
        "import zarr,sys; sys.exit(0 if zarr.open_group(sys.argv[1],mode='r').attrs.get('completed') else 1)" \
        "$1" 2>/dev/null
}

if embed_done "${ZARR_STORE}"; then
    echo "--- embed: skipped, ${ZARR_STORE} is already complete ---"
else
    echo "--- embed: extracting layer ${LAYER} ---"
    date
    mkdir -p "${EMBEDDINGS_DIR}"
    "${SCGPT_PYTHON}" -m token_embedding.scgpt.get_token_embds \
        --condition_key   condition \
        --dataset_name    crc_pelka2021 \
        --tokenised_data  "${TOKENISED_DATA}" \
        --dest_folder     "${EMBEDDINGS_DIR}" \
        --model_dir       "${DATA_DIR}/scGPT_pancancer" \
        --batch_size      32 \
        --layer           "${LAYER}" \
        --num_workers     4 \
        --prefetch_factor 4 \
        --device          cuda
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
        --config                 "${CODE_DIR}/train_sae/config_scgpt.json" \
        --zarr_store             "${ZARR_STORE}" \
        --save_dir               "${SAE_DIR}" \
        --model_name             scGPT \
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
