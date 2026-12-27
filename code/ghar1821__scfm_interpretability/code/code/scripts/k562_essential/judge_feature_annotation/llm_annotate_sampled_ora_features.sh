#!/bin/bash
# LLM annotation of randomly sampled ORA-annotated features, for every pretrained
# K562 run, on the Mac. The LLM annotations are later compared with the ORA terms
# of the same features.
#
# For each run (model and layer):
#   1. build_sampled_ora_gene_sets.py draws N_SAMPLED features at random from those ORA
#      (top 50 genes) annotated with a GO term, and N_SAMPLED from those it
#      annotated with a KEGG term (seed 42). A feature drawn for both is kept once.
#      It writes each sampled feature's top 50 genes, the same genes ORA used.
#   2. run_llm_annotations.py asks the LLM to annotate each sampled feature from
#      those genes alone (context-free prompt).
#
# Usage:  ./llm_annotate_sampled_ora_features.sh   (needs ANTHROPIC_API_KEY)
#
# Each run's sampled features go through Anthropic's batch API as one job,
# one run after another, so the script can take hours.
# Responses are cached under each run's output folder, so if it stops partway,
# running it again only sends what is missing. A run whose sampled-feature
# annotations CSV already exists is skipped.
#
# Output, under ${OUTPUT_ROOT}/<model>/layer_<N>/:
#   gene_sets_ora_sample.csv                 the sampled features and their top 50 genes
#   anthropic/annotations_ora_sample.csv     the LLM's annotation of each sampled feature
#   anthropic/cache/                         the cached LLM responses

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

# The backup snapshot each run's per-feature gene stats and ORA results are read from.
SNAPSHOT="20261126_194734"
# Features sampled per run from the GO-annotated ones, and again from the
# KEGG-annotated ones.
N_SAMPLED=100
# Genes per sampled feature, as in ORA.
TOP_K=50

# Runs as <model folder>:<layer>.
RUNS=(geneformer:6 geneformer:12 geneformer:17 scgpt:4 scgpt:8 scgpt:11 uce:11 uce:22 uce:32)

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------

source "${VENV}/bin/activate"
# Lets python -m find the interpret_sae package from any working directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

echo "=== LLM annotation of sampled ORA-annotated features (${PROVIDER}) ==="
date

for RUN in "${RUNS[@]}"; do
    MODEL="${RUN%%:*}"
    LAYER="${RUN##*:}"
    RUN_DIR="${RESULTS_DIR}/${MODEL}/layer_${LAYER}/${SNAPSHOT}"
    ORA_ANNOTATIONS_CSV="${RUN_DIR}/pathway_analysis/ora_top50/annotations.csv"
    SAMPLED_GENE_SETS_CSV="${OUTPUT_ROOT}/${MODEL}/layer_${LAYER}/gene_sets_ora_sample.csv"
    PROVIDER_DIR="${OUTPUT_ROOT}/${MODEL}/layer_${LAYER}/${PROVIDER}"
    SAMPLED_ANNOTATIONS_CSV="${PROVIDER_DIR}/annotations_ora_sample.csv"

    echo ""
    echo "=== ${MODEL} layer ${LAYER} ==="
    if [[ -f "${SAMPLED_ANNOTATIONS_CSV}" ]]; then
        echo "  skipped, ${SAMPLED_ANNOTATIONS_CSV} already exists"
        continue
    fi

    # 1. Sample the ORA-annotated features and write each one's top genes.
    python -m interpret_sae.judge_feature_annotation.build_sampled_ora_gene_sets \
        --gene_stats      "${RUN_DIR}/feature_gene_stats.parquet"           \
        --background_csv  "${REPO}/output/background_genes_${MODEL}.csv"    \
        --ora_annotations "${ORA_ANNOTATIONS_CSV}"                          \
        --n_sampled       "${N_SAMPLED}"                                    \
        --ensembl_map     "${ENSEMBL_MAP}"                                  \
        --top_k           "${TOP_K}"                                        \
        --output          "${SAMPLED_GENE_SETS_CSV}"

    # 2. Ask the LLM to annotate each sampled feature from its genes.
    python -m interpret_sae.judge_feature_annotation.run_llm_annotations \
        --gene_sets       "${SAMPLED_GENE_SETS_CSV}"                        \
        --cache_dir       "${PROVIDER_DIR}/cache"                           \
        --output          "${SAMPLED_ANNOTATIONS_CSV}"
    date
done

echo ""
echo "=== All runs complete ==="
