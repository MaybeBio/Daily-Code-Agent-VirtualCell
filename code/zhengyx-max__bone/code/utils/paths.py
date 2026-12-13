"""Centralized environment-driven path resolution.

All dataset, checkpoint, and output paths resolve dynamically through environment variables:
  - BONE_DATA_ROOT: Root directory holding public raw/processed single-cell, spatial, and clinical datasets.
  - BONE_OUTPUT_ROOT: Root directory where analysis tables, embeddings, and vector figures are written.
  - SCFOUNDATION_SOURCE_DIR: Directory containing the official scFoundation model loader package.
  - SCFOUNDATION_CKPT: Path to the official pre-trained scFoundation checkpoint (`models.ckpt`).
  - BONE_FONT_DIR: Optional directory containing Arial TrueType font files for vector PDF rendering.
"""
from __future__ import annotations

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
CONFIG_DIR = REPO_ROOT / "configs"

DATA_ROOT = Path(os.environ.get("BONE_DATA_ROOT", str(REPO_ROOT / "data"))).expanduser().resolve()
OUTPUT_ROOT = Path(os.environ.get("BONE_OUTPUT_ROOT", str(REPO_ROOT / "outputs"))).expanduser().resolve()

SCFOUNDATION_SOURCE_DIR = Path(
    os.environ.get("SCFOUNDATION_SOURCE_DIR", str(DATA_ROOT / "external/scFoundation"))
).expanduser()
SCFOUNDATION_CKPT = Path(
    os.environ.get("SCFOUNDATION_CKPT", str(SCFOUNDATION_SOURCE_DIR / "model/models/models.ckpt"))
).expanduser()
FONT_DIR = Path(
    os.environ.get("BONE_FONT_DIR", str(DATA_ROOT / "assets/fonts"))
).expanduser()


def resolve_data_path(rel_or_abs: str | Path) -> Path:
    """Resolve a relative dataset path against DATA_ROOT."""
    p = Path(rel_or_abs)
    return p if p.is_absolute() else (DATA_ROOT / p)


def resolve_scfoundation_gene_index() -> Path:
    """Locate the official 19,264-gene scFoundation vocabulary index (`OS_scRNA_gene_index.19264.tsv`)."""
    candidates = [
        SCFOUNDATION_SOURCE_DIR / "model/OS_scRNA_gene_index.19264.tsv",
        SCFOUNDATION_SOURCE_DIR / "OS_scRNA_gene_index.19264.tsv",
        DATA_ROOT / "scfoundation_inputs/OS_scRNA_gene_index.19264.tsv",
        CONFIG_DIR / "OS_scRNA_gene_index.19264.tsv",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        "Could not locate scFoundation `OS_scRNA_gene_index.19264.tsv`. "
        "Set SCFOUNDATION_SOURCE_DIR to your cloned scFoundation repository."
    )
