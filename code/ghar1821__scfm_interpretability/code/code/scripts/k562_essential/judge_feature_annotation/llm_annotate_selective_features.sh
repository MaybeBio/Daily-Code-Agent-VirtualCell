#!/bin/bash
# LLM annotation of the selective features of every pretrained K562 run, on the Mac.
# A feature is selective if its AUROC is at least AUROC_THRESHOLD for at least one
# group.
#
# For each run (model and layer):
#   1. build_selective_gene_sets.py finds the selective features and writes each
#      one's top 50 genes, the same genes ORA uses.
#   2. run_llm_annotations.py asks the LLM to annotate each selective feature from
#      those genes alone (context-free prompt).
#
# Usage:  ./llm_annotate_selective_features.sh   (needs ANTHROPIC_API_KEY)
#
# Each run's selective features go through Anthropic's batch API as one job,
# one run after another, so the script can take hours.
# Responses are cached under each run's output folder, so if it stops partway,
# running it again only sends what is missing. A run whose selective-feature
# annotations CSV already exists is skipped.
#
# Output, under ${OUTPUT_ROOT}/<model>/layer_<N>/:
#   gene_sets_selective.csv                 the selective features and their top 50 genes
#   anthropic/annotations_selective.csv     the LLM's annotation of each selective feature
#   anthropic/cache/                        the cached LLM responses

set -euo pipefail

PROVIDER="anthropic"

# ---------------------------------------------------------------------------
# Paths — edit before running
# ---------------------------------------------------------------------------

REPO="/Users/putri.g/Documents/GitHub/beyond_gene_ontology"
VENV="${REPO}/.venv"
CODE_DIR="${REPO}/code"
RESULTS_DIR="${REPO}/output/pipeline_out/k562_essential_run_results"
OUTPUT_ROOT="${REPO}/output/pipeline_out/k562_essential_llm_annotation"
ENSEMBL_MAP="${REPO}/data/judge_feature_annotation/ensembl_to_symbol.csv"

# The backup snapshot each run's AUROC scores and per-feature gene stats are read from.
SNAPSHOT="20261126_194734"
# AUROC a feature needs for at least one group to be selective.
AUROC_THRESHOLD=0.7
# Genes per selective feature, as in ORA.
TOP_K=50

# Runs as <model folder>:<layer>.
RUNS=(geneformer:6 geneformer:12 geneformer:17 scgpt:4 scgpt:8 scgpt:11 uce:11 uce:22 uce:32)

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------

source "${VENV}/bin/activate"
# Lets python -m find the interpret_sae package from any working directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

echo "=== LLM annotation of selective features (${PROVIDER}) ==="
date

for RUN in "${RUNS[@]}"; do
    MODEL="${RUN%%:*}"
    LAYER="${RUN##*:}"
    RUN_DIR="${RESULTS_DIR}/${MODEL}/layer_${LAYER}/${SNAPSHOT}"
    SELECTIVE_GENE_SETS_CSV="${OUTPUT_ROOT}/${MODEL}/layer_${LAYER}/gene_sets_selective.csv"
    PROVIDER_DIR="${OUTPUT_ROOT}/${MODEL}/layer_${LAYER}/${PROVIDER}"
    SELECTIVE_ANNOTATIONS_CSV="${PROVIDER_DIR}/annotations_selective.csv"

    echo ""
    echo "=== ${MODEL} layer ${LAYER} ==="
    if [[ -f "${SELECTIVE_ANNOTATIONS_CSV}" ]]; then
        echo "  skipped, ${SELECTIVE_ANNOTATIONS_CSV} already exists"
        continue
    fi

    # 1. Find the selective features and write each one's top genes.
    python -m interpret_sae.judge_feature_annotation.build_selective_gene_sets \
        --auroc_scores    "${RUN_DIR}/all_auroc_scores.parquet"             \
        --auroc_threshold "${AUROC_THRESHOLD}"                              \
        --gene_stats      "${RUN_DIR}/feature_gene_stats.parquet"           \
        --background_csv  "${REPO}/output/background_genes_${MODEL}.csv"    \
        --ensembl_map     "${ENSEMBL_MAP}"                                  \
        --top_k           "${TOP_K}"                                        \
        --output          "${SELECTIVE_GENE_SETS_CSV}"

    # 2. Ask the LLM to annotate each selective feature from its genes.
    python -m interpret_sae.judge_feature_annotation.run_llm_annotations \
        --gene_sets       "${SELECTIVE_GENE_SETS_CSV}"                      \
        --cache_dir       "${PROVIDER_DIR}/cache"                           \
        --output          "${SELECTIVE_ANNOTATIONS_CSV}"
    date
done

echo ""
echo "=== All runs complete ==="
