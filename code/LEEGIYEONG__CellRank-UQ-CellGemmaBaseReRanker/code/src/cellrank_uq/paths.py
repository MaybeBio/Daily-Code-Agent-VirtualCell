"""Centralized repository path resolution for CellRank-UQ."""

from __future__ import annotations

import os
from pathlib import Path


def resolve_repo_root() -> Path:
    """Resolve the repository root via ``CELLRANK_UQ_ROOT`` or module location."""
    env_root = os.environ.get("CELLRANK_UQ_ROOT")
    if env_root:
        return Path(env_root).expanduser().resolve()
    return Path(__file__).resolve().parents[2]


REPO_ROOT: Path = resolve_repo_root()
CONFIGS_DIR: Path = REPO_ROOT / "configs"
DATA_DIR: Path = REPO_ROOT / "data" / "cached_predictions"
ASSETS_DIR: Path = REPO_ROOT / "docs" / "assets"
SCRIPTS_DIR: Path = REPO_ROOT / "scripts"
DEFAULT_CONFIG_PATH: Path = CONFIGS_DIR / "experiment_a549.yaml"
