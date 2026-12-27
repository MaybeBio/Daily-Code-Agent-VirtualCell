#!/bin/bash
# Run UCE's own preprocessing on Perez lupus, once per dataset.
#   qsub prepare.pbs.sh
# submit_pipeline.pbs.sh submits this before any embedding job.
#
# Writes to PREPARED_DIR:
#   - <dataset>.h5ad, our input to UCE;
#   - uce_files/, the files UCE makes from it (counts, and each gene's token,
#     chromosome and position). It is emptied at the start of every run;
#   - prepare_params.json, written last, which marks the run as finished.
# Each embed job draws each cell's genes from these files with a fixed seed.
#
# UCE's preprocessing holds several dense copies of the count matrix at once,
# hence the large memory request.

#PBS -N perez_uce_prepare
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=06:00:00
#PBS -l ncpus=12
#PBS -l mem=190GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/perez_lupus/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/perez_lupus/

set -euo pipefail

echo "=== Perez lupus UCE prepare ==="
date

# envs/uce/setup.sh builds the venv; envs/uce/fetch_uce.sh fetches UCE into UCE_DIR.
source /g/data/gz33/beyond_gene_ontology/.venv-uce/bin/activate

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
UCE_DIR="/g/data/gz33/beyond_gene_ontology/data/UCE"

DATASET_NAME="perez_lupus"
INPUT_H5AD="${DATA_DIR}/perez_lupus_batch4_asian_geneformer.h5ad"
PREPARED_DIR="/g/data/gz33/beyond_gene_ontology/data/uce_prepared/${DATASET_NAME}"

# UCE reads ./model_files/... relative to the working directory, so it runs from
# inside its checkout, with that checkout and our code on the import path.
cd "${UCE_DIR}"
export PYTHONPATH="${CODE_DIR}:${UCE_DIR}"

python -m token_embedding.uce.prepare \
    --input_h5ad      "${INPUT_H5AD}" \
    --gene_symbol_col feature_name \
    --condition_key   disease \
    --dataset_name    "${DATASET_NAME}" \
    --uce_dir         "${UCE_DIR}" \
    --output_dir      "${PREPARED_DIR}"

echo "=== Prepare complete ==="
echo "Prepared files: ${PREPARED_DIR}"
date
