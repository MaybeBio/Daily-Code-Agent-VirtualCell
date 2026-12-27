"""Pinned GENCODE v47 Ensembl<->HGNC mapping and dual-FM vocabulary audit (implemented in T3)."""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import pandas as pd


@dataclass(frozen=True)
class GeneMappingAudit:
    n_input_genes: int
    n_mapped_ensembl: int
    n_unmapped_genes: int
    n_duplicate_hgnc_groups: int
    vocab_overlap: dict[str, int]


def strip_ensembl_version(ensembl_id: str) -> str:
    """Strip GENCODE version suffix (e.g., ENSG00000104884.15 -> ENSG00000104884)."""
    raise NotImplementedError("Implemented in Ticket T3 (gene_mapping).")


def map_ensembl_to_hgnc(
    adata: ad.AnnData,
    gencode_table: pd.DataFrame,
    fm_vocabs: dict[str, set[str]] | None = None,
) -> tuple[ad.AnnData, GeneMappingAudit]:
    """Attach pinned HGNC symbols and FM vocabulary flags while keeping unique Ensembl var_names."""
    raise NotImplementedError("Implemented in Ticket T3 (gene_mapping).")


def collapse_duplicate_hgnc_counts(adata: ad.AnnData) -> ad.AnnData:
    """Sum raw CSR integer counts across Ensembl IDs sharing the same HGNC symbol for scGPT."""
    raise NotImplementedError("Implemented in Ticket T3 (gene_mapping).")
