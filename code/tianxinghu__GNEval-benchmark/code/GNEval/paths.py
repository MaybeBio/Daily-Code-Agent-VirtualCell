"""Project path constants, resolved relative to the repo root."""
import os
import sys

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

DATA_DIR    = os.path.join(PROJECT_ROOT, "data")
SCEPTRE_DIR = os.path.join(PROJECT_ROOT, "sceptre_de")
RESULTS_DIR = os.path.join(PROJECT_ROOT, "results")
FIGURES_DIR = os.path.join(PROJECT_ROOT, "paper", "figures")


def ensure_sceptre_on_path():
    """Make `import adapters` (sceptre_de/adapters.py) resolve from anywhere."""
    if SCEPTRE_DIR not in sys.path:
        sys.path.insert(0, SCEPTRE_DIR)
