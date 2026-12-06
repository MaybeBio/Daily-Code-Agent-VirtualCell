"""Configuration loading and path resolution for CisProtect."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = PROJECT_ROOT / "configs" / "study_config.yaml"


def load_config(config_path: str | Path | None = None) -> dict[str, Any]:
    """Load the YAML study configuration file."""
    path = Path(config_path) if config_path else DEFAULT_CONFIG_PATH
    with path.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    cfg["_project_root"] = str(PROJECT_ROOT)
    return cfg


def resolve_path(cfg: dict[str, Any], key: str, ensure_dir: bool = True) -> Path:
    """Resolve a configured relative path against the project root."""
    root = Path(cfg.get("_project_root", PROJECT_ROOT))
    target = root / cfg["paths"][key]
    if ensure_dir:
        target.mkdir(parents=True, exist_ok=True)
    return target
