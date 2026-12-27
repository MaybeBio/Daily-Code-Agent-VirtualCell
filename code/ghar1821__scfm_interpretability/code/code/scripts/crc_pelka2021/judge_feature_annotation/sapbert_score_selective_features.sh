#!/bin/bash
# SapBERT comparison of the LLM annotations with the ORA terms of the selective
# features, for every pretrained Pelka CRC run, on the Mac.
#
# Anthropic annotations only, as in llm_annotate_selective_features.sh.
#
# For each run (model and layer), score_llm_vs_ora.py scores each selective
# feature's LLM annotation against each of its ORA terms (GO and/or KEGG, each
# against its own library, GO IDs stripped) and calibrates the similarity as in Hu
# et al. 2025: its percentile against the LLM annotation's similarity to every other
# term in the same library, a percentile of 95 or more counting as a close match,
# plus a random-term baseline. Selective features ORA gave no term get no rows.
#
# Run llm_annotate_selective_features.sh first.
#
# Usage:  ./sapbert_score_selective_features.sh
#
# SapBERT runs on Apple's GPU (DEVICE=mps). A run
# whose scores CSV already exists is skipped, and so is a run with no LLM
# annotations of its selective features yet.
#
# Output: ${OUTPUT_ROOT}/<model>/layer_<N>/anthropic/sapbert_selective.csv

set -euo pipefail

PROVIDER="anthropic"

# ---------------------------------------------------------------------------
# Paths — edit before running
# ---------------------------------------------------------------------------

REPO="/Users/putri.g/Documents/GitHub/beyond_gene_ontology"
VENV="${REPO}/.venv"
CODE_DIR="${REPO}/code"
# The runs' backups, pulled down from Gadi, and the snapshot the ORA results are read from.
RESULTS_DIR="${REPO}/output/pipeline_out/crc_pelka2021_run_results"
SNAPSHOT="20261126_142307"
OUTPUT_ROOT="${REPO}/output/pipeline_out/crc_pelka2021_llm_annotation"
LIBRARY_DIR="${REPO}/data/judge_feature_annotation/gene_set_libraries"

DEVICE="mps"

# Runs as <model folder>:<layer>.
RUNS=(geneformer:4 geneformer:11 scgpt:4 scgpt:11 uce:11 uce:32)

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------

source "${VENV}/bin/activate"
# Lets python -m find the interpret_sae package from any working directory.
export PYTHONPATH="${CODE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"

echo "=== Pelka CRC: SapBERT scores of selective features (${PROVIDER}) ==="
date

for RUN in "${RUNS[@]}"; do
    MODEL="${RUN%%:*}"
    LAYER="${RUN##*:}"
    ORA_ANNOTATIONS_CSV="${RESULTS_DIR}/${MODEL}/layer_${LAYER}/${SNAPSHOT}/pathway_analysis/ora_top50/annotations.csv"
    PROVIDER_DIR="${OUTPUT_ROOT}/${MODEL}/layer_${LAYER}/${PROVIDER}"
    SELECTIVE_ANNOTATIONS_CSV="${PROVIDER_DIR}/annotations_selective.csv"
    SCORES_CSV="${PROVIDER_DIR}/sapbert_selective.csv"

    echo ""
    echo "=== ${MODEL} layer ${LAYER} ==="
    if [[ -f "${SCORES_CSV}" ]]; then
        echo "  skipped, ${SCORES_CSV} already exists"
        continue
    fi
    if [[ ! -f "${SELECTIVE_ANNOTATIONS_CSV}" ]]; then
        echo "  skipped, no LLM annotations yet (${SELECTIVE_ANNOTATIONS_CSV})"
        continue
    fi

    python -m interpret_sae.judge_feature_annotation.score_llm_vs_ora \
        --llm_annotations "${SELECTIVE_ANNOTATIONS_CSV}"                    \
        --ora_annotations "${ORA_ANNOTATIONS_CSV}"                          \
        --library_dir     "${LIBRARY_DIR}"                                  \
        --device          "${DEVICE}"                                       \
        --output          "${SCORES_CSV}"
    date
done

echo ""
echo "=== All runs complete ==="
