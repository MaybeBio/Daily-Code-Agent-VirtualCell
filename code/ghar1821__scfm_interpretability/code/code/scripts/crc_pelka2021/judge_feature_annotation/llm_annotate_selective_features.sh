#!/bin/bash
# LLM annotation of the selective features of every pretrained Pelka CRC run, on
# the Mac, with Claude (claude-sonnet-5-5). A feature is selective if its AUROC is
# at least AUROC_THRESHOLD for at least one group (colon adenocarcinoma vs normal
# within a cell type).
#
# For each run (model and layer):
#   1. build_selective_gene_sets.py finds the selective features and writes each
#      one's top 50 genes, the same genes ORA used.
#   2. run_llm_annotations.py asks Claude to annotate each selective feature from
#      those genes alone (context-free prompt).
#
# Needs, per run, in its backup snapshot ${RESULTS_DIR}/<model>/layer_<N>/${SNAPSHOT}/,
# copied down from Gadi:
#   all_auroc_scores.parquet     from merge_and_score
#   feature_gene_stats.parquet   from build_gene_sets, the same file ORA ranked genes from
# A run without them is skipped.
# Also needs each model's ORA background, copied down from Gadi (for UCE, one file per layer).
#
# Usage:  ./llm_annotate_selective_features.sh   (needs ANTHROPIC_API_KEY)
#
# Each run's selective features go through the batch API as one job, one run after
# another. Responses are cached under each run's output folder, so if it stops
# partway, running it again only sends what is missing. A run whose annotations CSV
# already exists is skipped.
#
# Output, under ${OUTPUT_ROOT}/<model>/layer_<N>/:
#   gene_sets_selective.csv                  the selective features and their top 50 genes
#   anthropic/annotations_selective.csv      Claude's annotation of each selective feature
#   anthropic/cache/                         the cached responses

set -euo pipefail

PROVIDER="anthropic"

# ---------------------------------------------------------------------------
# Paths — edit before running
# ---------------------------------------------------------------------------

REPO="/Users/putri.g/Documents/GitHub/beyond_gene_ontology"
VENV="${REPO}/.venv"
CODE_DIR="${REPO}/code"
RESULTS_DIR="${REPO}/output/pipeline_out/crc_pelka2021_run_results"
# The backup snapshot each run's AUROC scores and per-feature gene stats are read from.
SNAPSHOT="20261126_142307"
OUTPUT_ROOT="${REPO}/output/pipeline_out/crc_pelka2021_llm_annotation"
ENSEMBL_MAP="${REPO}/data/judge_feature_annotation/ensembl_to_symbol_crc_pelka2021.csv"

# AUROC a feature needs for at least one group to be selective.
AUROC_THRESHOLD=0.7
# Genes per selective feature, as in ORA.
TOP_K=50

# Runs as <model folder>:<layer>.
RUNS=(geneformer:4 geneformer:11 scgpt:4 scgpt:11 uce:11 uce:32)

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------

source "${VENV}/bin/activate"
# Lets python -m find the interpret_sae package from any working directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

echo "=== Pelka CRC: LLM annotation of selective features (${PROVIDER}) ==="
date

for RUN in "${RUNS[@]}"; do
    MODEL="${RUN%%:*}"
    LAYER="${RUN##*:}"
    RUN_DIR="${RESULTS_DIR}/${MODEL}/layer_${LAYER}/${SNAPSHOT}"
    SELECTIVE_GENE_SETS_CSV="${OUTPUT_ROOT}/${MODEL}/layer_${LAYER}/gene_sets_selective.csv"
    PROVIDER_DIR="${OUTPUT_ROOT}/${MODEL}/layer_${LAYER}/${PROVIDER}"
    SELECTIVE_ANNOTATIONS_CSV="${PROVIDER_DIR}/annotations_selective.csv"

    # UCE writes its ORA background per layer; the other models have one file.
    if [[ "${MODEL}" == "uce" ]]; then
        BACKGROUND_CSV="${REPO}/output/crc_pelka2021_background_genes_uce/background_genes_uce_layer_${LAYER}.csv"
    else
        BACKGROUND_CSV="${REPO}/output/crc_pelka2021_background_genes_${MODEL}.csv"
    fi

    echo ""
    echo "=== ${MODEL} layer ${LAYER} ==="
    if [[ -f "${SELECTIVE_ANNOTATIONS_CSV}" ]]; then
        echo "  skipped, ${SELECTIVE_ANNOTATIONS_CSV} already exists"
        continue
    fi
    if [[ ! -f "${RUN_DIR}/all_auroc_scores.parquet" || ! -f "${RUN_DIR}/feature_gene_stats.parquet" ]]; then
        echo "  skipped, all_auroc_scores.parquet or feature_gene_stats.parquet not in ${RUN_DIR} yet"
        continue
    fi

    # 1. Find the selective features and write each one's top genes.
    python -m interpret_sae.judge_feature_annotation.build_selective_gene_sets \
        --auroc_scores    "${RUN_DIR}/all_auroc_scores.parquet"                       \
        --auroc_threshold "${AUROC_THRESHOLD}"                                        \
        --gene_stats      "${RUN_DIR}/feature_gene_stats.parquet"                     \
        --background_csv  "${BACKGROUND_CSV}"                                         \
        --ensembl_map     "${ENSEMBL_MAP}"                                            \
        --top_k           "${TOP_K}"                                                  \
        --output          "${SELECTIVE_GENE_SETS_CSV}"

    # 2. Ask Claude to annotate each selective feature from its genes.
    python -m interpret_sae.judge_feature_annotation.run_llm_annotations \
        --gene_sets       "${SELECTIVE_GENE_SETS_CSV}"                      \
        --cache_dir       "${PROVIDER_DIR}/cache"                           \
        --output          "${SELECTIVE_ANNOTATIONS_CSV}"
    date
done

echo ""
echo "=== All runs complete ==="
