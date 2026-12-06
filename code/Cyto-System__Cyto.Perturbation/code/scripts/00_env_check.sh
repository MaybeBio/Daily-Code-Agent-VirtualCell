#!/usr/bin/env bash
set -euo pipefail

# 00_env_check.sh — Verify Python runtime, core dependencies, and CPU thread config for RELAY.
# Reference verified runtime:
#   Python 3.10–3.12 | numpy==2.2.6 | scipy==1.15.3 | scikit-learn==1.7.2 | torch==2.10.0 (+cpu)

PYTHON_BIN="${PYTHON_BIN:-python3}"
export RELAY_THREADS="${RELAY_THREADS:-8}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-$RELAY_THREADS}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-$RELAY_THREADS}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-$RELAY_THREADS}"

echo "[00_env_check] Python: $("${PYTHON_BIN}" --version)"
"${PYTHON_BIN}" - <<'PY'
import importlib.metadata
import platform
import sys

required = [
    ("numpy", "2.2.6"),
    ("scipy", "1.15.3"),
    ("scikit-learn", "1.7.2"),
    ("torch", "2.10.0"),
]
optional = [
    ("huggingface-hub", ">=0.24"),
    ("pytest", ">=8.0"),
    ("fastapi", ">=0.115"),
]

print(f"Platform   : {platform.platform()}")
print(f"Executable : {sys.executable}")
missing = []
for pkg, ref in required:
    try:
        ver = importlib.metadata.version(pkg)
        mark = "OK" if ver.startswith(ref) else f"INSTALLED (ref={ref})"
        print(f"  [REQ] {pkg:16s} == {ver:16s} [{mark}]")
    except importlib.metadata.PackageNotFoundError:
        print(f"  [REQ] {pkg:16s} == MISSING (ref={ref})")
        missing.append(pkg)

for pkg, ref in optional:
    try:
        ver = importlib.metadata.version(pkg)
        print(f"  [OPT] {pkg:16s} == {ver:16s} [ref={ref}]")
    except importlib.metadata.PackageNotFoundError:
        print(f"  [OPT] {pkg:16s} == not installed")

if missing:
    raise SystemExit(f"Missing required packages: {', '.join(missing)}")

import relay
print(f"[00_env_check] relay package version: {relay.__version__} ({relay.__file__})")
print("[00_env_check] Environment check PASSED.")
PY
