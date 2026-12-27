#!/bin/bash
# Run the unit tests of every uv env, each in its own venv.
# An env whose venv has not been built is skipped. Exits non-zero if any test fails.
#   bash envs/run_tests.sh

set -uo pipefail   # no -e: a failure in one env must not stop the others

SELF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SELF_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

RESULTS=()
OVERALL_STATUS=0

run_env_tests() {
    local label="$1"
    local venv="$2"
    shift 2

    if [[ ! -x "${venv}/bin/pytest" ]]; then
        echo "=== ${label}: ${venv}/bin/pytest not found, skipping (venv not built yet) ==="
        echo ""
        RESULTS+=("SKIP  ${label}")
        return
    fi

    echo "=== ${label}: ${venv}/bin/pytest $* ==="
    if "${venv}/bin/pytest" "$@"; then
        RESULTS+=("PASS  ${label}")
    else
        RESULTS+=("FAIL  ${label}")
        OVERALL_STATUS=1
    fi
    echo ""
}

run_env_tests "main        (.venv)"           ".venv"           code/interpret_sae/judge_feature_annotation/
run_env_tests "geneformer  (.venv-geneformer)" ".venv-geneformer" code/token_embedding/tests/ code/token_embedding/geneformer/ code/extract_background_genes/
run_env_tests "scgpt       (.venv-scgpt)"     ".venv-scgpt"     code/token_embedding/scgpt/
run_env_tests "sae         (.venv-sae)"       ".venv-sae"       code/train_sae/ code/interpret_sae/ --ignore=code/interpret_sae/judge_feature_annotation
# ORA runs on Gadi in .venv-sae, so its tests run in that env too.
run_env_tests "sae ORA     (.venv-sae)"       ".venv-sae"       code/interpret_sae/judge_feature_annotation/tests/test_ora.py code/interpret_sae/judge_feature_annotation/tests/test_run_pathway_analysis.py
# Needs UCE's checkout and model files too (bash envs/uce/fetch_uce.sh data/UCE).
run_env_tests "uce         (.venv-uce)"       ".venv-uce"       code/token_embedding/uce/tests/

echo "=== Summary ==="
printf '%s\n' "${RESULTS[@]}"

exit "${OVERALL_STATUS}"
