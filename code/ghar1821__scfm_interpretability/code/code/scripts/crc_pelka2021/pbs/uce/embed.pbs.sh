#!/bin/bash
# Extract UCE token embeddings for one layer of Pelka CRC, in one job.
#   qsub -v LAYER=<n> embed.pbs.sh
# Run prepare.pbs.sh first.
#
# Uses UCE's 33-layer model. Layers are 1-33; 32 is the second-to-last.
# Every cell gives 1,024 rows, one per drawn gene token. Copies of a repeated
# gene are kept as separate rows.
#
# The batch size is fixed at UCE's 25 inside the extractor. UCE's padding mask
# lets padding affect real tokens, so a different batch size changes the embeddings.
#
# Extraction cannot resume, so the walltime leaves a wide margin.
# mem=96GB is the most one GPU can request on gpuvolta.

#PBS -N pelka_uce_embed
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

: "${LAYER:?LAYER must be set explicitly — submit with: qsub -v LAYER=<n> embed.pbs.sh}"

echo "=== Pelka CRC UCE embed — layer ${LAYER} ==="
date

module load cuda/12.6.2
source /g/data/gz33/beyond_gene_ontology/.venv-uce/bin/activate

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
UCE_DIR="/g/data/gz33/beyond_gene_ontology/data/UCE"
DATASET_NAME="crc_pelka2021"
PREPARED_DIR="/g/data/gz33/beyond_gene_ontology/data/uce_prepared/${DATASET_NAME}"
UCE_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/${DATASET_NAME}/uce"

# Fixes which genes are drawn for each cell. Keep it the same for every layer.
SEED=0

# The ORA background is every gene this job embeds, written one file per layer.
BACKGROUND_DIR="/g/data/gz33/beyond_gene_ontology/output/${DATASET_NAME}"

NUM_WORKERS="${NUM_WORKERS:-8}"
PREFETCH_FACTOR="${PREFETCH_FACTOR:-4}"

# Set RANDOM_INIT_SEED to use untrained weights instead of the pretrained model.
RANDOM_INIT_SEED="${RANDOM_INIT_SEED:-}"
RANDOM_INIT_ARGS=()
if [[ -n "${RANDOM_INIT_SEED}" ]]; then
    DEST_FOLDER="${UCE_ROOT}/token_embds_random_init_seed${RANDOM_INIT_SEED}/layer_${LAYER}"
    BACKGROUND_CSV="${BACKGROUND_DIR}/background_genes_uce_random_init_seed${RANDOM_INIT_SEED}_layer_${LAYER}.csv"
    RANDOM_INIT_ARGS=(--random_init --random_init_seed "${RANDOM_INIT_SEED}")
else
    DEST_FOLDER="${UCE_ROOT}/token_embds/layer_${LAYER}"
    BACKGROUND_CSV="${BACKGROUND_DIR}/background_genes_uce_layer_${LAYER}.csv"
fi

# UCE reads ./model_files/... relative to the working directory, so it runs from
# inside its checkout, with that checkout and our code on the import path.
cd "${UCE_DIR}"
export PYTHONPATH="${CODE_DIR}:${UCE_DIR}"

python -m token_embedding.uce.get_token_embds \
    --dataset_name    "${DATASET_NAME}" \
    --prepared_dir    "${PREPARED_DIR}" \
    --uce_dir         "${UCE_DIR}" \
    --dest_folder     "${DEST_FOLDER}" \
    --layer           "${LAYER}" \
    --seed            "${SEED}" \
    --background_csv  "${BACKGROUND_CSV}" \
    --num_workers     "${NUM_WORKERS}" \
    --prefetch_factor "${PREFETCH_FACTOR}" \
    --device          cuda \
    ${RANDOM_INIT_ARGS[@]+"${RANDOM_INIT_ARGS[@]}"}

echo "=== Layer ${LAYER} complete ==="
echo "Output:     ${DEST_FOLDER}/embeddings.zarr"
echo "Background: ${BACKGROUND_CSV}"
date
