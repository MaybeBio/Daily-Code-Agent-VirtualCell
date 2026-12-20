"""Pure-Python / Table M.4 count-depth normalization, log1p, and top-1000 cell sentences."""
from __future__ import annotations

import math
from typing import Mapping, Sequence

from cork.contracts import CellSentence

# Technical Report Table M.4 dataset-specific median library-size targets (S) and micro-pseudobulk k
DATASET_PREPROCESSING_SPECS: dict[str, dict[str, float | int]] = {
    "tahoe": {"k_neighbors": 20, "target_library_depth": 1543.0, "wilcoxon_threshold": 4.2},
    "emeraldbay": {"k_neighbors": 20, "target_library_depth": 1988.0, "wilcoxon_threshold": 3.0},
    "sciplex": {"k_neighbors": 10, "target_library_depth": 1063.0, "wilcoxon_threshold": 3.7},
    "norman": {"k_neighbors": 3, "target_library_depth": 12441.0, "wilcoxon_threshold": 4.2},
    "k562": {"k_neighbors": 3, "target_library_depth": 12142.0, "wilcoxon_threshold": 3.7},
    "hepg2": {"k_neighbors": 3, "target_library_depth": 12142.0, "wilcoxon_threshold": 3.7},
    "jurkat": {"k_neighbors": 3, "target_library_depth": 12142.0, "wilcoxon_threshold": 3.7},
    "rpe1": {"k_neighbors": 3, "target_library_depth": 12142.0, "wilcoxon_threshold": 3.7},
    "virtualcell": {"k_neighbors": 3, "target_library_depth": 52343.0, "wilcoxon_threshold": 3.7},
    "parse": {"k_neighbors": 3, "target_library_depth": 52998.0, "wilcoxon_threshold": 3.7},
    "dong": {"k_neighbors": 3, "target_library_depth": 2856.0, "wilcoxon_threshold": 3.0},
}


def sum_normalize_log1p(
    cell_raw_counts: Sequence[Sequence[float]],
    target_library_depth: float,
) -> tuple[float, ...]:
    """Sum micro-pseudobulk counts, scale total depth to target_library_depth, and apply ln(1 + x)."""
    if not cell_raw_counts:
        raise ValueError("cell_raw_counts must contain at least one cell vector")
    n_genes = len(cell_raw_counts[0])
    summed = [0.0] * n_genes
    for row in cell_raw_counts:
        if len(row) != n_genes:
            raise ValueError("Inconsistent gene count across cells")
        for idx, val in enumerate(row):
            if val < 0:
                raise ValueError("Raw counts cannot be negative")
            summed[idx] += float(val)
    total_counts = sum(summed)
    if total_counts <= 0.0:
        return tuple(0.0 for _ in range(n_genes))
    scale = target_library_depth / total_counts
    return tuple(math.log1p(c * scale) for c in summed)


def compute_mean_shift_baseline(
    genes: Sequence[str],
    control_expr: Sequence[float],
    mean_deltas_upper: Mapping[str, float],
) -> tuple[float, ...]:
    """Compute max(0.0, ctrl_expr + mean_delta_global) matching README load_control_cell."""
    if len(genes) != len(control_expr):
        raise ValueError("genes and control_expr must have equal length")
    out: list[float] = []
    for g, cval in zip(genes, control_expr):
        delta = float(mean_deltas_upper[g.upper()])
        val = float(cval) + delta
        out.append(val if val > 0.0 else 0.0)
    return tuple(out)


def build_top_k_sentence(
    genes: Sequence[str],
    expr_values: Sequence[float],
    *,
    dataset_key: str,
    cell_identifier: str,
    k: int = 1000,
    known_vocab: set[str] | None = None,
) -> CellSentence:
    """Rank strictly positive genes descending, matching np.argsort(v)[::-1] tie behavior."""
    if len(genes) != len(expr_values):
        raise ValueError("genes and expr_values length mismatch")
    # Match numpy quicksort/argsort(v)[::-1] descending order deterministically:
    # primary key = value descending, secondary key = reverse original index for exact ties
    positive_pairs = [
        (float(val), idx, genes[idx].upper())
        for idx, val in enumerate(expr_values)
        if float(val) > 0.0
    ]
    positive_pairs.sort(key=lambda item: (item[0], item[1]), reverse=True)
    top_genes = tuple(sym for _, _, sym in positive_pairs[:k])
    oov = 0
    if known_vocab is not None:
        oov = sum(1 for sym in top_genes if sym not in known_vocab)
    return CellSentence(
        dataset_key=dataset_key,
        cell_identifier=cell_identifier,
        ranked_genes=top_genes,
        total_positive_genes=len(positive_pairs),
        oov_count=oov,
    )
