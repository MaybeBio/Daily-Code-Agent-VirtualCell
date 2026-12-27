#!/bin/bash
# Extract UCE token embeddings for one layer of Pelka CRC on CPU (normal queue).
#
# This is the CPU version of embed.pbs.sh, with the same settings apart from
# the device and the resources. It writes, for the layer:
#   1. token_embds/layer_<n>/embeddings.zarr, every gene token's embedding.
#   2. The layer's ORA background genes,
#      output/crc_pelka2021/background_genes_uce_layer_<n>.csv.
#
# SAE training and aggregate_activations run afterwards as their own CPU job
# (cpu_sae_stages.pbs.sh), and eval_sae as another (eval_sae_cpu.pbs.sh).
# Embedding is kept apart because it is by far the longest stage on CPU.
# submit_pipeline_cpu.sh submits all of them with the right dependencies.
#
# The job does nothing if the layer's store is already complete.
# A store left by a killed job is extracted again from scratch, because the
# extractor has no resume.
#
# Embeddings differ from a GPU run only at rounding level.
#
# Run prepare.pbs.sh first.
#
# Submit on its own with:
#   qsub -v LAYER=11 cpu_embed.pbs.sh

#PBS -N pelka_uce_cpu_embed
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
# The extractor runs UCE's layers 1 to LAYER only, so later layers take longer.

set -euo pipefail

: "${LAYER:?LAYER must be set explicitly. Submit with: qsub -v LAYER=<n> cpu_embed.pbs.sh}"

echo "=== Pelka CRC UCE embed on CPU: layer ${LAYER} ==="
date

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
UCE_DIR="/g/data/gz33/beyond_gene_ontology/data/UCE"
DATASET_NAME="crc_pelka2021"
PREPARED_DIR="/g/data/gz33/beyond_gene_ontology/data/uce_prepared/${DATASET_NAME}"
UCE_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/${DATASET_NAME}/uce"
BACKGROUND_CSV="/g/data/gz33/beyond_gene_ontology/output/${DATASET_NAME}/background_genes_uce_layer_${LAYER}.csv"
UCE_PYTHON="/g/data/gz33/beyond_gene_ontology/.venv-uce/bin/python"

EMBEDDINGS_DIR="${UCE_ROOT}/token_embds/layer_${LAYER}"
ZARR_STORE="${EMBEDDINGS_DIR}/embeddings.zarr"

# Gadi sets OMP_NUM_THREADS=1, which limits PyTorch to one thread.
# Give the one PyTorch process every core of the job.
# PyTorch sets its DataLoader worker processes to one thread each by itself.
# PBS_NCPUS is the job's ncpus, set by PBS.
export OMP_NUM_THREADS="${PBS_NCPUS}"
export MKL_NUM_THREADS="${PBS_NCPUS}"
echo "PyTorch threads: ${OMP_NUM_THREADS}"

# A finished store has completed: True in its zarr attrs.
# A store left by a killed job has no such attr and must be extracted again.
# So this tests the attr, not whether the folder exists.
if "${UCE_PYTHON}" -c \
    "import zarr,sys; sys.exit(0 if zarr.open_group(sys.argv[1],mode='r').attrs.get('completed') else 1)" \
    "${ZARR_STORE}" 2>/dev/null; then
    echo "--- embed: skipped, ${ZARR_STORE} is already complete ---"
    exit 0
fi

# Same settings as embed.pbs.sh, except the device.
# SEED fixes which genes are drawn for each cell. It must match embed.pbs.sh,
# so every layer of this dataset sees the same genes per cell.
# UCE reads ./model_files/... relative to the working directory, even at
# import time, so this runs from inside the UCE checkout.
echo "--- embed: extracting layer ${LAYER} ---"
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
    --device          cpu

echo "=== Layer ${LAYER} embedding complete ==="
echo "Output:     ${ZARR_STORE}"
echo "Background: ${BACKGROUND_CSV}"
date
