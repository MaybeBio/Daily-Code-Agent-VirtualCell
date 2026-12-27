#!/bin/bash
# Evaluate a trained Geneformer SAE for one layer of Pelka CRC, on CPU (normal queue).
#
# This is the CPU version of ../train_sae/eval_sae.pbs.sh, with the same
# settings apart from the device and the resources. It writes
# eval_results/layer_<n>.json, the SAE health check: whether the SAE collapsed
# (frac_alive, l0, frac_variance_explained) on all of the layer's token rows
# and on nested random 10%, 20%, ... 90% samples of them.
#
# Nothing else in the pipeline reads its output, so it runs as its own job
# and nothing waits on it. submit_pipeline_cpu.sh submits it after
# cpu_stages_one_job.pbs.sh has succeeded.
#
# Submit on its own with:
#   qsub -v LAYER=11 eval_sae_cpu.pbs.sh

#PBS -N pelka_geneformer_eval_sae_cpu
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=48:00:00
#PBS -l ncpus=24
#PBS -l mem=95GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# ncpus=24 and mem=95GB are half a normal-queue node, which starts sooner than a whole node.

set -euo pipefail

: "${LAYER:?LAYER must be set explicitly. Submit with: qsub -v LAYER=<n> eval_sae_cpu.pbs.sh}"

echo "=== Pelka CRC Geneformer SAE evaluation on CPU: layer ${LAYER} ==="
date

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
GENEFORMER_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/geneformer"
SAE_PYTHON="/g/data/gz33/beyond_gene_ontology/.venv-sae/bin/python"

# Lets `python -m <module>` find the project's code without changing directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

# Gadi sets OMP_NUM_THREADS=1, which limits PyTorch to one thread.
# eval_sae.py runs one copy of the SAE per sample size, 10 copies at once,
# each in its own Python thread, and each of those gets OMP_NUM_THREADS
# threads of its own. So the job's cores are split evenly between the copies.
# N_SAE_COPIES must match how many sample sizes are passed to --fractions below.
# PBS_NCPUS is the job's ncpus, set by PBS.
N_SAE_COPIES=10
THREADS_PER_COPY=$(( PBS_NCPUS / N_SAE_COPIES ))
if (( THREADS_PER_COPY < 1 )); then
    THREADS_PER_COPY=1
fi
export OMP_NUM_THREADS="${THREADS_PER_COPY}"
export MKL_NUM_THREADS="${THREADS_PER_COPY}"
echo "PyTorch threads per SAE copy: ${OMP_NUM_THREADS} (${PBS_NCPUS} cores, ${N_SAE_COPIES} copies)"

ZARR_STORE="${GENEFORMER_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
AE_PATH="${GENEFORMER_ROOT}/sae_models/geneformer_layer_${LAYER}/trainer_0"
EVAL_DIR="${GENEFORMER_ROOT}/eval_results"
EVAL_RESULT="${EVAL_DIR}/layer_${LAYER}.json"

mkdir -p "${EVAL_DIR}"

"${SAE_PYTHON}" -m train_sae.eval_sae \
    --ae_path           "${AE_PATH}" \
    --zarr_store        "${ZARR_STORE}" \
    --layer             "${LAYER}" \
    --output_filename   "${EVAL_RESULT}" \
    --buffer_batch_size 5120 \
    --fractions         0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0 \
    --sample_seed       0 \
    --device            cpu

echo "=== Layer ${LAYER} evaluation complete ==="
echo "Results: ${EVAL_RESULT}"
date
