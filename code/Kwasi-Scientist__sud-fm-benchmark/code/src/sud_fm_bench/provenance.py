"""FAIR4RS provenance hashing and run manifest writer (implemented in T3)."""

from __future__ import annotations

from pathlib import Path
from typing import Any


def compute_sha256(path: str | Path) -> str:
    """Compute SHA256 hex digest of a file."""
    raise NotImplementedError("Implemented in Ticket T3 (provenance).")


def write_provenance_manifest(
    output_path: str | Path,
    *,
    study_config_path: str | Path,
    input_manifest_path: str | Path,
    outputs: dict[str, Path],
    extra: dict[str, Any] | None = None,
) -> Path:
    """Write a FAIR4RS run provenance JSON manifest."""
    raise NotImplementedError("Implemented in Ticket T3 (provenance).")
