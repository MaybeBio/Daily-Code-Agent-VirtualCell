#!/bin/bash
# Build the Geneformer environment (.venv-geneformer) at the repo root.
# Linux only. The tokenise, embed and background-gene jobs use this env.
# On Gadi, install uv into $HOME first: curl -LsSf https://astral.sh/uv/install.sh | sh
# Run it on a login node: uv fetches Geneformer from huggingface.co, and compute nodes have no internet.
#   bash envs/geneformer/setup.sh

set -euo pipefail

if ! command -v uv >/dev/null 2>&1; then
    echo "error: 'uv' not found on PATH — install it first (Gadi: curl -LsSf" >&2
    echo "       https://astral.sh/uv/install.sh | sh, then re-open your shell)." >&2
    exit 1
fi

SELF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SELF_DIR}/../.." && pwd)"

# UV_PROJECT_ENVIRONMENT must be absolute to land outside the envs/ project folder.
export UV_PROJECT_ENVIRONMENT="${REPO_ROOT}/.venv-geneformer"

echo "Building ${UV_PROJECT_ENVIRONMENT} from ${SELF_DIR}/pyproject.toml ..."
uv sync --project "${SELF_DIR}"

echo ""
echo "Done. Activate with:"
echo "  source ${UV_PROJECT_ENVIRONMENT}/bin/activate"
