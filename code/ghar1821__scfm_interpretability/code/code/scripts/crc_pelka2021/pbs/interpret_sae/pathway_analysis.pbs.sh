#!/bin/bash
# GO and KEGG over-representation analysis (ORA) on every SAE feature of one Pelka CRC run.
#
# For each feature, genes active on fewer than 10 tokens are dropped, the rest are
# ranked by mean_activation_active from feature_gene_stats.parquet, and ORA runs on
# the top 50, 100 and 200. Writes <LAYER_DIR>/pathway_analysis/ora_top<N>/annotations.csv.
# ora_top200 is written last.
#
# Needs on /g/data:
#   - the GO/KEGG library JSONs under data/judge_feature_annotation/gene_set_libraries/;
#   - data/judge_feature_annotation/ensembl_to_symbol_crc_pelka2021.csv;
#   - output/crc_pelka2021/background_genes_<MODEL>.csv, written by
#     pbs/<model>/extract_background_genes.pbs.sh (for UCE, built from the
#     per-layer files by pbs/uce/submit_pathway_analysis.pbs.sh).
#
# Submit: qsub -v MODEL=<geneformer|scgpt|uce>,LAYER_DIR=<path> pathway_analysis.pbs.sh
# (or use <model>/submit_pathway_analysis.pbs.sh, which loops over every run)

#PBS -N pelka_pathway_analysis
#PBS -P gz33
#PBS -q normal
#PBS -l walltime=04:00:00
#PBS -l ncpus=48
#PBS -l mem=190GB
#PBS -l storage=gdata/gz33+scratch/gz33
#PBS -r y
#PBS -o /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/
#PBS -e /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/

set -euo pipefail

echo "=== Pelka CRC pathway analysis ==="
date

source /g/data/gz33/beyond_gene_ontology/.venv-sae/bin/activate

: "${MODEL:?MODEL must be set explicitly — submit with: qsub -v MODEL=<model>,LAYER_DIR=<path> pathway_analysis.pbs.sh}"
: "${LAYER_DIR:?LAYER_DIR must be set explicitly — submit with: qsub -v MODEL=<model>,LAYER_DIR=<path> pathway_analysis.pbs.sh}"

CODE_DIR="/g/data/gz33/beyond_gene_ontology/code"
JUDGE_DATA_DIR="/g/data/gz33/beyond_gene_ontology/data/judge_feature_annotation"
BACKGROUND_CSV="/g/data/gz33/beyond_gene_ontology/output/crc_pelka2021/background_genes_${MODEL}.csv"

# Lets python -m find the interpret_sae package from any working directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

echo "--- ${MODEL}: ${LAYER_DIR}, ${PBS_NCPUS} workers ---"

python -m interpret_sae.judge_feature_annotation.run_pathway_analysis \
    --gene_stats     "${LAYER_DIR}/feature_gene_stats.parquet" \
    --background_csv "${BACKGROUND_CSV}" \
    --library_dir    "${JUDGE_DATA_DIR}/gene_set_libraries" \
    --ensembl_map    "${JUDGE_DATA_DIR}/ensembl_to_symbol_crc_pelka2021.csv" \
    --output_dir     "${LAYER_DIR}/pathway_analysis" \
    --n_workers      "${PBS_NCPUS}"

echo "=== Pathway analysis complete ==="
echo "Output: ${LAYER_DIR}/pathway_analysis/{ora_top50,ora_top100,ora_top200}/annotations.csv"
date
