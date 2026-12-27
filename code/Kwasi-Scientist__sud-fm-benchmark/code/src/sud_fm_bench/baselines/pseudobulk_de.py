"""Donor-level raw-count-sum pseudobulk PyDESeq2 + decoupler CollecTRI TFs (implemented in T5)."""

from __future__ import annotations

import anndata as ad
import pandas as pd


def aggregate_pseudobulk_counts(
    adata: ad.AnnData,
    *,
    donor_col: str = "donor_id",
    cell_class_col: str = "cell_class",
    min_nuclei: int = 10,
    layer: str = "counts",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum sparse CSR raw integer counts per (donor_id, cell_class) with >= min_nuclei."""
    raise NotImplementedError("Implemented in Ticket T5 (baselines.pseudobulk_de).")


def run_pseudobulk_deseq2_and_tfs(
    counts_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    *,
    design_factors: list[str],
    cell_class: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fit PyDESeq2 NB GLM and decoupler CollecTRI ulm TF activities for one cell_class."""
    raise NotImplementedError("Implemented in Ticket T5 (baselines.pseudobulk_de).")
