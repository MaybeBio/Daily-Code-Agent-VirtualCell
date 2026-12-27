#!/bin/bash
# Run embed, train_sae and aggregate_activations of the Geneformer pipeline for
# one layer in a single CPU job, on the normal queue.
#
# The same stages as the GPU pipeline, for when the GPU queues are full.
# It runs, in order:
#   1. embed: extract the layer's token embeddings (embeddings.zarr).
#   2. train_sae: train the SAE on those embeddings (trainer_0/ae.pt).
#   3. aggregate_activations: parts 0 to 7, one after another, with n_jobs=8.
#      This writes the same activation_parts/part_<k>/ folders as the 8-task
#      array job, so merge_and_score and build_gene_sets read them unchanged.
#
# eval_sae, the SAE health check, is not part of this job. It runs afterwards
# as its own CPU job (eval_sae_cpu.pbs.sh). Nothing else in the pipeline
# reads its output, so if it fails, only that check has to be repeated.
#
# Every output goes to the same path the GPU pipeline uses.
# Each stage is skipped if its output already exists, using the same checks as
# submit_pipeline.pbs.sh. After a failure or a walltime kill, submitting this
# job again carries on from the first stage that did not finish.
#
# Results differ slightly from a GPU run.
# On a GPU, SAE training computes in bfloat16 (dictionary_learning's autocast).
# On a CPU the library turns autocast off, so it computes in float32.
# The SAE inputs are rounded to bfloat16 either way.
# Embeddings also differ between CPU and GPU, but only at rounding level.
#
# Run tokenise.pbs.sh first. submit_pipeline_cpu.sh submits this job and the
# ones after it with the right dependencies.
#
# Submit on its own with:
#   qsub -v LAYER=4 cpu_stages_one_job.pbs.sh

#PBS -N pelka_geneformer_cpu_stages
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=48:00:00
#PBS -l ncpus=24
#PBS -l mem=95GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# ncpus=24 and mem=95GB are half a normal-queue node, which starts sooner than a whole node.
# A job killed at the walltime keeps every stage it finished.
# The stage that was running starts again from scratch on resubmit.

set -euo pipefail

: "${LAYER:?LAYER must be set explicitly. Submit with: qsub -v LAYER=<n> cpu_stages_one_job.pbs.sh}"

echo "=== Pelka CRC Geneformer CPU stages in one job: layer ${LAYER} ==="
date

# ---------------------------------------------------------------------------
# Paths. These match the separate stage scripts, so the outputs land in the
# same places.
# ---------------------------------------------------------------------------

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
GENEFORMER_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/geneformer"

# Embedding extraction needs Geneformer, which only .venv-geneformer has.
# Every later stage uses .venv-sae.
GENEFORMER_PYTHON="/g/data/gz33/beyond_gene_ontology/.venv-geneformer/bin/python"
SAE_PYTHON="/g/data/gz33/beyond_gene_ontology/.venv-sae/bin/python"

# Lets `python -m <module>` find the project's code without changing directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

# Gadi sets OMP_NUM_THREADS=1, which limits PyTorch to one thread.
# Each stage here runs one PyTorch process, so give it every core of the job.
# PyTorch sets its DataLoader worker processes to one thread each by itself.
# PBS_NCPUS is the job's ncpus, set by PBS.
export OMP_NUM_THREADS="${PBS_NCPUS}"
export MKL_NUM_THREADS="${PBS_NCPUS}"
echo "PyTorch threads: ${OMP_NUM_THREADS}"

TOKENISED_DATA="${GENEFORMER_ROOT}/tokens/crc_pelka2021.dataset"
EMBEDDINGS_DIR="${GENEFORMER_ROOT}/token_embds/layer_${LAYER}"
ZARR_STORE="${EMBEDDINGS_DIR}/embeddings.zarr"
SAE_DIR="${GENEFORMER_ROOT}/sae_models/geneformer_layer_${LAYER}"
AE_PATH="${SAE_DIR}/trainer_0"
ANALYSIS_LAYER_DIR="${GENEFORMER_ROOT}/analysis_v2/layer_${LAYER}"

# ---------------------------------------------------------------------------
# 1. embed. Same settings as embed.pbs.sh, except the device and batch size.
# Batch size 32 rather than the GPU's 128 keeps memory well under the 95GB
# request: Geneformer keeps every layer's output and each head's attention
# weights for the whole batch. Padding is masked, so the batch size changes
# the embeddings only at rounding level.
# ---------------------------------------------------------------------------

# A finished store has completed: True in its zarr attrs.
# A store left by a killed job has no such attr and must be extracted again.
# So this tests the attr, not whether the folder exists.
embed_done() {
    "${GENEFORMER_PYTHON}" -c \
        "import zarr,sys; sys.exit(0 if zarr.open_group(sys.argv[1],mode='r').attrs.get('completed') else 1)" \
        "$1" 2>/dev/null
}

if embed_done "${ZARR_STORE}"; then
    echo "--- embed: skipped, ${ZARR_STORE} is already complete ---"
else
    echo "--- embed: extracting layer ${LAYER} ---"
    date
    mkdir -p "${EMBEDDINGS_DIR}"
    "${GENEFORMER_PYTHON}" -m token_embedding.geneformer.get_token_embds \
        --condition_key   condition \
        --dataset_name    crc_pelka2021 \
        --tokenised_data  "${TOKENISED_DATA}" \
        --dest_folder     "${EMBEDDINGS_DIR}" \
        --model_path      "${DATA_DIR}/Geneformer/Geneformer-V2-104M_CLcancer" \
        --token_dict_path "${DATA_DIR}/Geneformer/geneformer/token_dictionary_gc104M.pkl" \
        --batch_size      32 \
        --layer           "${LAYER}" \
        --num_workers     4 \
        --prefetch_factor 4 \
        --device          cpu
fi

# ---------------------------------------------------------------------------
# 2. train_sae. Same settings as ../train_sae/train_sae.pbs.sh, except the device.
# ACTIVATION_BUFFER_SIZE and NUM_WORKERS change the shuffle, and with it the
# trained weights, so they must stay identical to train_sae.pbs.sh.
# ---------------------------------------------------------------------------

if [[ -e "${AE_PATH}/ae.pt" ]]; then
    echo "--- train_sae: skipped, ${AE_PATH}/ae.pt already exists ---"
else
    echo "--- train_sae: layer ${LAYER} ---"
    date
    "${SAE_PYTHON}" -m train_sae.train_sae \
        --config                 "${CODE_DIR}/train_sae/config_geneformer_cancer.json" \
        --zarr_store             "${ZARR_STORE}" \
        --save_dir               "${SAE_DIR}" \
        --model_name             Geneformer \
        --layer                  "${LAYER}" \
        --device                 cpu \
        --log_steps              10 \
        --activation_buffer_size 100000 \
        --num_workers            8 \
        --prefetch_factor        4
fi

# ---------------------------------------------------------------------------
# 3. aggregate_activations, parts 0 to 7 in sequence.
# Same settings as ../interpret_sae/aggregate_activations.pbs.sh, except the device.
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
        --device     cpu
done

echo "=== embed, train_sae and aggregate_activations for layer ${LAYER} complete ==="
date
