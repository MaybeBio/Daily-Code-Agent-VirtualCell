#!/bin/bash
# Build the scGPT environment (.venv-scgpt) at the repo root.
# Linux with CUDA. On a Mac, use setup_mac.sh instead.
# On Gadi, install uv into $HOME first: curl -LsSf https://astral.sh/uv/install.sh | sh
# Run it on a login node if uv cannot reach PyPI from a compute node.
#   bash envs/scgpt/setup.sh

set -euo pipefail

if ! command -v uv >/dev/null 2>&1; then
    echo "error: 'uv' not found on PATH — install it first (Gadi: curl -LsSf" >&2
    echo "       https://astral.sh/uv/install.sh | sh, then re-open your shell)." >&2
    exit 1
fi

SELF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SELF_DIR}/../.." && pwd)"

# UV_PROJECT_ENVIRONMENT must be absolute to land outside the envs/ project folder.
export UV_PROJECT_ENVIRONMENT="${REPO_ROOT}/.venv-scgpt"

echo "Building ${UV_PROJECT_ENVIRONMENT} from ${SELF_DIR}/pyproject.toml ..."
uv sync --project "${SELF_DIR}"

# --- Optional: fast-transformer path -----------------------------------------
# token_embedding/scgpt/get_token_embds.py requests flash attention on CUDA. flash-attn
# must compile against the torch uv just installed, hence --no-build-isolation
# (which also needs ninja + packaging present). Uncomment to enable it; otherwise
# set use_fast_transformer=False in that script.
#
# uv pip install --python "${UV_PROJECT_ENVIRONMENT}/bin/python" ninja packaging
# uv pip install --python "${UV_PROJECT_ENVIRONMENT}/bin/python" flash-attn --no-build-isolation

echo ""
echo "Done. Activate with:"
echo "  source ${UV_PROJECT_ENVIRONMENT}/bin/activate"
