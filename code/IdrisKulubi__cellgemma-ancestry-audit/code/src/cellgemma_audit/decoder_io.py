"""Revision-pinned Hub access. Torch-free, so the prompt and prior-only steps run without it."""

from __future__ import annotations

import json

from . import config

__all__ = ["require_pinned_revision", "load_hf_json", "hf_file"]


def require_pinned_revision() -> str:
    rev = config.MODEL_REVISION
    if not rev or "TODO" in rev or rev == "main":
        raise RuntimeError("config.MODEL_REVISION must be a commit SHA before downloading anything.")
    return rev


def hf_file(filename: str) -> str:
    """Local path to a file from the CellGemma repo at the pinned revision (downloads once, then cached)."""
    from huggingface_hub import hf_hub_download

    return hf_hub_download(config.MODEL_ID, filename, revision=require_pinned_revision())


def load_hf_json(filename: str):
    """Load a JSON file from the CellGemma repo at the pinned revision."""
    with open(hf_file(filename), encoding="utf-8") as f:
        return json.load(f)
