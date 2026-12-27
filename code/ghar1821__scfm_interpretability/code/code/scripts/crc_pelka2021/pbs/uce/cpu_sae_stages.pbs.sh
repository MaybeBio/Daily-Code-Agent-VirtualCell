#!/bin/bash
# Train the UCE SAE for one layer of Pelka CRC and aggregate its activations,
# in a single CPU job on the normal queue.
#
# The layer's embeddings must already be extracted (cpu_embed.pbs.sh).
# This job runs, in order:
#   1. train_sae: train the SAE on the embeddings (trainer_0/ae.pt).
#   2. aggregate_activations: parts 0 to 7, one after another, with n_jobs=8.
#      This writes the same activation_parts/part_<k>/ folders as the 8-task
#      array job, so merge_and_score and build_gene_sets read them unchanged.
#
# eval_sae, the SAE health check, runs afterwards as its own CPU job
# (eval_sae_cpu.pbs.sh). Nothing else in the pipeline reads its output, so if
# it fails, only that check has to be repeated.
# submit_pipeline_cpu.sh submits all of them with the right dependencies.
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
#
# Submit on its own with:
#   qsub -v LAYER=11 cpu_sae_stages.pbs.sh

#PBS -N pelka_uce_cpu_sae_stages
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=48:00:00
#PBS -l ncpus=24
#PBS -l mem=95GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# ncpus=24 and mem=95GB are half a normal-queue node, which starts sooner than a whole node.
# walltime=48h is the longest the normal queue allows at this size.
# A job killed at the walltime keeps every stage it finished.

set -euo pipefail

: "${LAYER:?LAYER must be set explicitly. Submit with: qsub -v LAYER=<n> cpu_sae_stages.pbs.sh}"

echo "=== Pelka CRC UCE train_sae and aggregate on CPU: layer ${LAYER} ==="
date

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
UCE_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/uce"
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

ZARR_STORE="${UCE_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
SAE_DIR="${UCE_ROOT}/sae_models/uce_layer_${LAYER}"
AE_PATH="${SAE_DIR}/trainer_0"
ANALYSIS_LAYER_DIR="${UCE_ROOT}/analysis_v2/layer_${LAYER}"

# ---------------------------------------------------------------------------
# 1. train_sae. Same settings as ../train_sae/train_sae.pbs.sh, except the device.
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
        --device                 cpu \
        --log_steps              10 \
        --activation_buffer_size 100000 \
        --num_workers            8 \
        --prefetch_factor        4
fi

# ---------------------------------------------------------------------------
# 2. aggregate_activations, parts 0 to 7 in sequence.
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

echo "=== train_sae and aggregate_activations for layer ${LAYER} complete ==="
date
