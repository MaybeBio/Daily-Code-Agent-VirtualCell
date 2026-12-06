"""Human kidney genetic resilience overlap (CKDGen GWAS & Susztak kidney tubule eQTLs)."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import pandas as pd
from scipy import stats


def hypergeometric_gene_overlap(
    predicted_genes: Iterable[str],
    reference_genes: Iterable[str],
    background_size: int = 19881,
) -> dict[str, float | list[str]]:
    """Test enrichment of CellGemma-modulated kidney genes against human GWAS/eQTL genes."""
    pred = {g.strip().upper() for g in predicted_genes if g}
    ref = {g.strip().upper() for g in reference_genes if g}
    overlap = sorted(pred & ref)
    k = len(overlap)
    M = max(background_size, len(pred | ref))
    n = len(ref)
    N = len(pred)
    pval = float(stats.hypergeom.sf(k - 1, M, n, N)) if k > 0 else 1.0
    expected = (N * n) / max(M, 1)
    fold_enrichment = k / max(expected, 1e-12)
    return {
        "n_predicted": float(N),
        "n_reference": float(n),
        "n_overlap": float(k),
        "expected_overlap": float(expected),
        "fold_enrichment": float(fold_enrichment),
        "hypergeom_p": pval,
        "overlapping_genes": overlap,
    }


def load_gene_list_from_table(
    table_path: Path,
    gene_col: str = "gene",
    pval_col: str | None = None,
    pval_threshold: float = 5e-8,
) -> set[str]:
    """Load significant gene symbols from a downloaded CKDGen or Susztak eQTL table."""
    path = Path(table_path)
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    df = pd.read_csv(path, sep=sep)
    if pval_col and pval_col in df.columns:
        df = df.loc[pd.to_numeric(df[pval_col], errors="coerce") <= pval_threshold]
    if gene_col not in df.columns:
        raise ValueError(f"Column '{gene_col}' not found in {path}. Available: {list(df.columns)}")
    return set(df[gene_col].dropna().astype(str).str.strip().str.upper())
