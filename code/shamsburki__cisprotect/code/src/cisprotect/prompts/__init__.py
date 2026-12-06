"""Prompt construction utilities for CellGemma."""

from .cellgemma_prompt import (
    PREAMBLE,
    DrugSpec,
    build_cellgemma_prompt,
    compute_mean_shift_baseline,
    format_combinatorial_drugs,
    normalize_pseudobulk,
    parse_residual_genes,
    top_genes_sentence,
    wrap_gemma4_turn,
)

__all__ = [
    "PREAMBLE",
    "DrugSpec",
    "build_cellgemma_prompt",
    "compute_mean_shift_baseline",
    "format_combinatorial_drugs",
    "normalize_pseudobulk",
    "parse_residual_genes",
    "top_genes_sentence",
    "wrap_gemma4_turn",
]
