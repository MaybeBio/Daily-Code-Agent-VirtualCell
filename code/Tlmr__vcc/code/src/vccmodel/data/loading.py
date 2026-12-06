"""Load the VCC 2026 validation controls bundle (context_{A,B,C}.h5ad, gene_names.csv,
pert_counts.csv) into a small typed interface the model tiers can build on.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import pandas as pd

DEFAULT_DATA_DIR = Path(__file__).resolve().parents[3] / "data" / "raw"
CONTEXTS = ("A", "B", "C")
CONTROL_LABEL = "non-targeting"
CELLS_PER_PERT = 400


@dataclass
class ContextData:
    """Control-cell data and target gene list for one cell context."""

    context: str
    controls: ad.AnnData  # cells x genes, raw integer counts, all non-targeting
    target_genes: list[str]  # genes to predict a knockdown response for
    gene_names: list[str]  # full gene panel, in the order every AnnData uses


def load_gene_names(data_dir: Path = DEFAULT_DATA_DIR) -> list[str]:
    return pd.read_csv(data_dir / "gene_names.csv")["gene_name"].tolist()


def load_pert_counts(data_dir: Path = DEFAULT_DATA_DIR) -> list[str]:
    """The official target-gene list (same 300 genes for every context)."""
    return pd.read_csv(data_dir / "pert_counts.csv")["target_gene"].tolist()


def load_context(context: str, data_dir: Path = DEFAULT_DATA_DIR) -> ContextData:
    if context not in CONTEXTS:
        raise ValueError(f"unknown context {context!r}, expected one of {CONTEXTS}")
    controls = ad.read_h5ad(data_dir / f"context_{context}.h5ad")
    assert (controls.obs["target_gene"] == CONTROL_LABEL).all(), (
        f"context_{context}.h5ad contains non-control cells"
    )
    return ContextData(
        context=context,
        controls=controls,
        target_genes=load_pert_counts(data_dir),
        gene_names=load_gene_names(data_dir),
    )


def load_all_contexts(data_dir: Path = DEFAULT_DATA_DIR) -> dict[str, ContextData]:
    return {ctx: load_context(ctx, data_dir) for ctx in CONTEXTS}
