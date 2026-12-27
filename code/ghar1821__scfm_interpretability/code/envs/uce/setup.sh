#!/bin/bash
# Build the UCE environment (.venv-uce) at the repo root.
# Works on Gadi (CUDA torch) and on a Mac (CPU torch). pyproject.toml picks the torch build by platform.
# UCE's own code and model files come from envs/uce/fetch_uce.sh, run separately.
#   bash envs/uce/setup.sh

set -euo pipefail

if ! command -v uv >/dev/null 2>&1; then
    echo "error: 'uv' not found on PATH." >&2
    exit 1
fi

SELF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SELF_DIR}/../.." && pwd)"

# UV_PROJECT_ENVIRONMENT must be absolute to land outside envs/uce.
export UV_PROJECT_ENVIRONMENT="${REPO_ROOT}/.venv-uce"

echo "Building ${UV_PROJECT_ENVIRONMENT} from ${SELF_DIR}/pyproject.toml ..."
uv sync --project "${SELF_DIR}"

echo ""
echo "Done. Next, fetch UCE's code and model files:"
echo "  bash envs/uce/fetch_uce.sh <dest_dir>"
