#!/bin/bash
# Build the scGPT environment (.venv-scgpt) on a Mac, CPU only, for preprocessing and the unit tests.
#
# It installs the exact versions in envs/scgpt/uv.lock, the lockfile of the cluster env, with three differences:
#   1. torch is the Mac build of the same version. The lockfile pins the CUDA build, which has no Mac wheels.
#   2. The CUDA-only packages (nvidia-*, triton) are skipped. The lockfile marks them as Linux-only.
#   3. ipykernel is added, so notebooks can use this env as a kernel.
# Nothing that needs CUDA, such as flash-attn, can be checked here.
# It uses Python 3.11, because zarr 3 needs at least 3.11.
#
#   bash envs/scgpt/setup_mac.sh

set -uo pipefail

# This script deletes and rebuilds .venv-scgpt, which is also where setup.sh puts the
# cluster env. Running it on the cluster would replace that env with a Mac-style one.
if [[ "$(uname -s)" != "Darwin" ]]; then
    echo "error: setup_mac.sh is for macOS only, but this machine runs $(uname -s)." >&2
    echo "       It would delete and replace .venv-scgpt. On the cluster, run envs/scgpt/setup.sh instead." >&2
    exit 1
fi

if ! command -v uv >/dev/null 2>&1; then
    echo "error: 'uv' not found on PATH." >&2
    exit 1
fi

SELF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SELF_DIR}/../.." && pwd)"
VENV="${REPO_ROOT}/.venv-scgpt"
PY="${VENV}/bin/python"

echo "=== Creating ${VENV} (Python 3.11, fresh) ==="
rm -rf "${VENV}"
uv venv "${VENV}" --python 3.11 || { echo "FAILED: could not create the venv (is Python 3.11 available to uv?)"; exit 1; }

# Write the lockfile's versions to a requirements file, and swap the CUDA torch
# (torch==2.3.1+cu121) for the plain version, which has Mac wheels on PyPI.
REQUIREMENTS="$(mktemp)"
trap 'rm -f "${REQUIREMENTS}"' EXIT
if ! uv export --project "${SELF_DIR}" --frozen --no-hashes --format requirements-txt \
        | sed -E 's/^torch==([^+ ]+)\+cu[0-9]+/torch==\1/' > "${REQUIREMENTS}"; then
    echo "FAILED: could not read the package versions from ${SELF_DIR}/uv.lock."
    exit 1
fi

echo ""
echo "=== Installing the locked versions from ${SELF_DIR}/uv.lock, plus ipykernel ==="
if ! uv pip install --python "${PY}" -r "${REQUIREMENTS}" ipykernel; then
    echo ""
    echo "FAILED: the locked scGPT packages did not install on this Mac."
    echo "See the error above. The usual cause is a locked version with no macOS arm64 wheel."
    exit 1
fi

# Import check: every package below is a locked dependency, so any failure means the
# install is broken. The script exits with an error if one fails.
echo ""
echo "=== Import check ==="
"${PY}" - <<'PY' || exit 1
import importlib
import sys

def check(label, fn):
    try:
        detail = fn()
        print(f"  PASS  {label}" + (f" — {detail}" if detail else ""))
        return True
    except Exception as exc:
        print(f"  FAIL  {label} — {type(exc).__name__}: {exc}")
        return False

def torch_info():
    import torch
    return f"torch {torch.__version__} (mps={torch.backends.mps.is_available()})"

def scgpt_bits():
    from scgpt.preprocess import Preprocessor      # noqa: F401
    from scgpt.tokenizer.gene_tokenizer import GeneVocab  # noqa: F401
    import scgpt
    return f"scgpt {getattr(scgpt, '__version__', '?')}"

def zarr_v3():
    import zarr
    major = int(zarr.__version__.split(".")[0])
    if major < 3:
        raise RuntimeError(f"zarr {zarr.__version__} < 3")
    return zarr.__version__

# Run every check, even after one fails, so all the failures are printed together.
results = [
    check("import torch", torch_info),
    check("import scanpy", lambda: __import__("scanpy").__version__),
    check("scgpt Preprocessor + GeneVocab", scgpt_bits),
    check("datasets", lambda: importlib.import_module("datasets").__version__),
    check("zarr>=3", zarr_v3),
]

print()
if all(results):
    print("READY: every scGPT package imports on this Mac.")
else:
    print("NOT READY: see the FAIL lines above.")
    sys.exit(1)
PY

echo ""
echo "Done. To use it in the notebook, select the interpreter:"
echo "  ${PY}"
echo "(ipykernel is installed, so VS Code / Jupyter can use this venv directly.)"
