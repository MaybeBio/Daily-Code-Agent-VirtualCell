#!/bin/bash
# Write the ORA background for Pelka CRC Geneformer: every gene the model
# was given, read from the tokenised dataset's input_ids (extract_background_genes/geneformer.py).
#
# Needs pbs/geneformer/tokenise.pbs.sh to have run, and its output to still be
# on scratch. Run once per dataset; the list is the same for every layer.
#
# Submit: qsub extract_background_genes.pbs.sh

#PBS -N pelka_geneformer_background
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=1:00:00
#PBS -l ncpus=8
#PBS -l mem=32GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

# The whole input_ids column is loaded into one int64 array, and pyarrow
# may hold a second copy while removing duplicates.

set -euo pipefail

echo "=== Pelka CRC Geneformer background genes ==="
date

source /g/data/gz33/beyond_gene_ontology/.venv-geneformer/bin/activate

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
DATA_DIR="/g/data/gz33/beyond_gene_ontology/data"
TOKEN_DICTIONARY_FILE="${DATA_DIR}/Geneformer/geneformer/token_dictionary_gc104M.pkl"

# Same paths as pbs/geneformer/tokenise.pbs.sh writes to
TOKENISED_DATA="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/geneformer/tokens/crc_pelka2021.dataset"
OUTPUT_CSV="/g/data/gz33/beyond_gene_ontology/output/crc_pelka2021/background_genes_geneformer.csv"

cd "${CODE_DIR}"

python -m extract_background_genes.geneformer \
    --tokenised_data  "${TOKENISED_DATA}"        \
    --token_dict_path "${TOKEN_DICTIONARY_FILE}" \
    --output_csv      "${OUTPUT_CSV}"

echo "=== Background genes complete ==="
echo "Output: ${OUTPUT_CSV}"
date
