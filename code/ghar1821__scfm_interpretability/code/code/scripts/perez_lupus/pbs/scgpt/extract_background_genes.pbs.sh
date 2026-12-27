#!/bin/bash
# Write the ORA background for Perez lupus scGPT: every gene the model
# was given, read from the tokenised dataset's genes column (extract_background_genes/scgpt.py).
#
# Needs pbs/scgpt/tokenise.pbs.sh to have run, and its output to still be on
# scratch. Run once per dataset; the list is the same for every layer.
#
# Submit: qsub extract_background_genes.pbs.sh

#PBS -N perez_scgpt_background
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=1:00:00
#PBS -l ncpus=4
#PBS -l mem=16GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/perez_lupus/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/perez_lupus/

# The whole genes column is loaded into one int64 array, with room for pyarrow's working copy.

set -euo pipefail

echo "=== Perez lupus scGPT background genes ==="
date

source /g/data/gz33/beyond_gene_ontology/.venv-scgpt/bin/activate

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"

# Same paths as pbs/scgpt/tokenise.pbs.sh writes to.
TOKENS_DIR="/scratch/gz33/gp1713/beyond_gene_ontology/perez_lupus/scgpt/tokens"
TOKENISED_DATA="${TOKENS_DIR}/perez_lupus.dataset"
GENE_ID_TO_ENSEMBL="${TOKENS_DIR}/gene_id_to_ensembl.json"
OUTPUT_CSV="/g/data/gz33/beyond_gene_ontology/output/perez_lupus/background_genes_scgpt.csv"

cd "${CODE_DIR}"

python -m extract_background_genes.scgpt \
    --tokenised_data     "${TOKENISED_DATA}"     \
    --gene_id_to_ensembl "${GENE_ID_TO_ENSEMBL}" \
    --output_csv         "${OUTPUT_CSV}"

echo "=== Background genes complete ==="
echo "Output: ${OUTPUT_CSV}"
date
