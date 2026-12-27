#!/bin/bash
# SapBERT comparison of the LLM annotations with the ORA terms of the randomly
# sampled ORA-annotated features, for every pretrained K562 run, on the Mac.
#
# For each run (model and layer), score_llm_vs_ora.py scores each sampled
# feature's LLM annotation against each of its ORA terms (GO and/or KEGG, GO IDs
# stripped) and calibrates the similarity as in Hu et al. 2025: its percentile
# against the LLM annotation's similarity to every other term in the same library,
# a percentile of 95 or more counting as a close match, plus a random-term baseline.
#
# Run llm_annotate_sampled_ora_features.sh first. The sample is redrawn here from
# the same ORA results with the same N_SAMPLED (and the fixed seed), so both must
# match what that script used.
#
# Usage:  ./sapbert_score_sampled_ora_features.sh
#
# SapBERT runs on Apple's GPU (DEVICE=mps). A run
# whose scores CSV already exists is skipped, and so is a run with no LLM
# annotations of its sampled features yet.
#
# Output: ${OUTPUT_ROOT}/<model>/layer_<N>/anthropic/sapbert_ora_sample.csv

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
LIBRARY_DIR="${REPO}/data/judge_feature_annotation/gene_set_libraries"

# The ORA results the features were sampled from, and the sample size, as in
# llm_annotate_sampled_ora_features.sh.
ORA_SNAPSHOT="20261126_194734"
N_SAMPLED=100
DEVICE="mps"

# Runs as <model folder>:<layer>.
RUNS=(geneformer:6 geneformer:12 geneformer:17 scgpt:4 scgpt:8 scgpt:11 uce:11 uce:22 uce:32)

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------

source "${VENV}/bin/activate"
# Lets python -m find the interpret_sae package from any working directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

echo "=== SapBERT scores of sampled ORA-annotated features (${PROVIDER}) ==="
date

for RUN in "${RUNS[@]}"; do
    MODEL="${RUN%%:*}"
    LAYER="${RUN##*:}"
    ORA_ANNOTATIONS_CSV="${RESULTS_DIR}/${MODEL}/layer_${LAYER}/${ORA_SNAPSHOT}/pathway_analysis/ora_top50/annotations.csv"
    PROVIDER_DIR="${OUTPUT_ROOT}/${MODEL}/layer_${LAYER}/${PROVIDER}"
    SAMPLED_ANNOTATIONS_CSV="${PROVIDER_DIR}/annotations_ora_sample.csv"
    SCORES_CSV="${PROVIDER_DIR}/sapbert_ora_sample.csv"

    echo ""
    echo "=== ${MODEL} layer ${LAYER} ==="
    if [[ -f "${SCORES_CSV}" ]]; then
        echo "  skipped, ${SCORES_CSV} already exists"
        continue
    fi
    if [[ ! -f "${SAMPLED_ANNOTATIONS_CSV}" ]]; then
        echo "  skipped, no LLM annotations yet (${SAMPLED_ANNOTATIONS_CSV})"
        continue
    fi

    python -m interpret_sae.judge_feature_annotation.score_llm_vs_ora \
        --llm_annotations "${SAMPLED_ANNOTATIONS_CSV}"                      \
        --ora_annotations "${ORA_ANNOTATIONS_CSV}"                          \
        --n_sampled       "${N_SAMPLED}"                                    \
        --library_dir     "${LIBRARY_DIR}"                                  \
        --device          "${DEVICE}"                                       \
        --output          "${SCORES_CSV}"
    date
done

echo ""
echo "=== All runs complete ==="
