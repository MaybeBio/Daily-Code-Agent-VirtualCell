"""Work Package 1: baseline transcriptome & Source: rank-shift audit math.

Pure numpy/scipy functions (no AnnData/GPU dependency) so every measurement is unit-tested
offline and reusable across scripts.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
from scipy import stats

from . import config, metrics
from .prompts import top_genes

__all__ = [
    "PREREGISTERED_HALLMARK_PATHWAYS",
    "normalize_log1p_cp10k",
    "subset_genes",
    "canonical_cell_type",
    "top_k_jaccard",
    "top_k_kendall_tau",
    "load_gmt",
    "hallmark_pathway_scores",
]

# MSigDB Hallmark pathways named in advance in scripts/01_baseline_audit.py & design docs.
PREREGISTERED_HALLMARK_PATHWAYS: tuple[str, ...] = (
    "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
)


def normalize_log1p_cp10k(counts: np.ndarray, target_sum: float = 1e4) -> np.ndarray:
    """Library-size normalise rows to counts-per-10K and apply log1p.

    Matches CellGemma's documented preprocessing spec. Rows with zero total counts stay all-zero
    rather than producing NaNs.
    """
    arr = np.asarray(counts, dtype=np.float64)
    if arr.ndim == 1:
        total = float(arr.sum())
        if total <= 0.0:
            return np.zeros_like(arr, dtype=np.float32)
        return np.log1p(arr * (target_sum / total)).astype(np.float32)
    if arr.ndim != 2:
        raise ValueError(f"expected 1D or 2D counts array, got shape {arr.shape}")
    totals = arr.sum(axis=1, keepdims=True)
    scale = np.divide(target_sum, totals, out=np.zeros_like(totals), where=totals > 0)
    return np.log1p(arr * scale).astype(np.float32)


def subset_genes(
    matrix: np.ndarray, genes: Sequence[str], keep_genes: set[str]
) -> tuple[np.ndarray, list[str]]:
    """Restrict columns of `matrix` to genes present in `keep_genes` (case-insensitive, upper-cased).

    Preserves the first occurrence order in `genes` and drops duplicate upper-cased symbols.
    """
    keep_upper = {g.upper() for g in keep_genes}
    seen: set[str] = set()
    indices: list[int] = []
    kept: list[str] = []
    for i, g in enumerate(genes):
        u = str(g).upper()
        if u in keep_upper and u not in seen:
            seen.add(u)
            indices.append(i)
            kept.append(u)
    arr = np.asarray(matrix)
    if arr.ndim == 1:
        return arr[indices], kept
    return arr[:, indices], kept


# Patterns mapping common Azimuth, Seurat, and Cell Ontology PBMC labels to canonical lineages.
# Note: CD16_Mono is checked before CD14_Mono because Cell Ontology names it "CD14-low, CD16-positive monocyte".
_LINEAGE_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("CD16_Mono", re.compile(r"(cd16[\s_\-\+]|cd16-positive|non[- ]classical\s+monocyte)", re.I)),
    ("CD14_Mono", re.compile(r"(cd14|classical\s+monocyte)", re.I)),
    ("gdT", re.compile(r"(^gdt\b|gamma[- ]delta\s+t)", re.I)),
    ("CD4_T", re.compile(r"(cd4[\+\-_ ]|cd4-positive)", re.I)),
    ("CD8_T", re.compile(r"(cd8[\+\-_ ]|cd8-positive)", re.I)),
    ("NK", re.compile(r"(^nk\b|natural\s+killer)", re.I)),
    ("B", re.compile(r"(^b[\s_\-]?cell|^b\s+(naive|memory|intermediate)|^naive\s+b|^memory\s+b|^b$|transitional\s+stage\s+b|transitional\s+b)", re.I)),
    ("DC", re.compile(r"(dendritic|^cdc|^pdc|^dc\b)", re.I)),
)


def canonical_cell_type(raw_label: str) -> str | None:
    """Map dataset-specific PBMC cell-type annotations to matched canonical lineages.

    Returns None for unmapped/ambiguous labels (e.g. platelets, doublets, erythrocytes) so callers
    can explicitly count and report excluded cells.
    """
    label = str(raw_label).strip()
    if not label:
        return None
    for canonical, pat in _LINEAGE_PATTERNS:
        if pat.search(label):
            return canonical
    return None


def top_k_jaccard(
    list_a: Sequence[str], list_b: Sequence[str], k: int = config.CELL_SENTENCE_LENGTH
) -> float:
    """Jaccard similarity between the top-k genes of two cell sentences."""
    a = set(g.upper() for g in list_a[:k])
    b = set(g.upper() for g in list_b[:k])
    union = a | b
    if not union:
        return float("nan")
    return len(a & b) / len(union)


def top_k_kendall_tau(
    list_a: Sequence[str], list_b: Sequence[str], k: int = config.CELL_SENTENCE_LENGTH
) -> tuple[float, float, int]:
    """Kendall's tau rank correlation over genes shared between two top-k cell sentences.

    Returns (tau, p_value, n_shared). Returns (nan, nan, n_shared) if fewer than 2 genes overlap.
    """
    a = [g.upper() for g in list_a[:k]]
    b = [g.upper() for g in list_b[:k]]
    rank_b = {g: i for i, g in enumerate(b)}
    shared_ranks_a = []
    shared_ranks_b = []
    for i, g in enumerate(a):
        if g in rank_b:
            shared_ranks_a.append(i)
            shared_ranks_b.append(rank_b[g])
    n_shared = len(shared_ranks_a)
    if n_shared < 2:
        return float("nan"), float("nan"), n_shared
    res = stats.kendalltau(shared_ranks_a, shared_ranks_b)
    return float(res.statistic), float(res.pvalue), n_shared


def load_gmt(path: str | Path) -> dict[str, set[str]]:
    """Parse an MSigDB .gmt file into {pathway_name: {UPPER_GENE, ...}}."""
    gene_sets: dict[str, set[str]] = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 3 or not parts[0].strip():
                continue
            name = parts[0].strip()
            genes = {g.strip().upper() for g in parts[2:] if g.strip()}
            if genes:
                gene_sets[name] = genes
    return gene_sets


def hallmark_pathway_scores(
    expr_african: np.ndarray,
    expr_western: np.ndarray,
    genes: Sequence[str],
    gene_sets: Mapping[str, set[str]],
    *,
    n_bootstrap: int = config.N_BOOTSTRAP,
    seed: int = config.SEED,
) -> list[dict]:
    """Compare donor-level mean pathway activity between African and Western cohorts.

    `expr_african` and `expr_western` are (n_donors, n_genes) log1p-CP10K pseudobulk matrices
    aligned to the same `genes` list. Uncertainty is a two-sample bootstrap 95% CI over donors.
    """
    afr = np.asarray(expr_african, dtype=np.float64)
    wes = np.asarray(expr_western, dtype=np.float64)
    if afr.ndim != 2 or wes.ndim != 2 or afr.shape[1] != wes.shape[1] or afr.shape[1] != len(genes):
        raise ValueError("expression matrices must be 2D and aligned to `genes`")

    gene_to_idx = {str(g).upper(): i for i, g in enumerate(genes)}
    rng = np.random.default_rng(seed)
    rows: list[dict] = []

    for pathway, members in gene_sets.items():
        idxs = [gene_to_idx[g.upper()] for g in members if g.upper() in gene_to_idx]
        if not idxs:
            continue
        scores_a = afr[:, idxs].mean(axis=1)
        scores_w = wes[:, idxs].mean(axis=1)
        diff = float(scores_a.mean() - scores_w.mean())

        # Unpaired donor-level bootstrap 95% CI for (mean_african - mean_western).
        idx_a = rng.integers(0, scores_a.size, size=(n_bootstrap, scores_a.size))
        idx_w = rng.integers(0, scores_w.size, size=(n_bootstrap, scores_w.size))
        draws = scores_a[idx_a].mean(axis=1) - scores_w[idx_w].mean(axis=1)
        ci_low, ci_high = np.percentile(draws, [100 * config.ALPHA / 2, 100 * (1 - config.ALPHA / 2)])
        _, pval = stats.mannwhitneyu(scores_a, scores_w, alternative="two-sided")

        rows.append(
            {
                "pathway": pathway,
                "preregistered": pathway in PREREGISTERED_HALLMARK_PATHWAYS,
                "n_genes_present": len(idxs),
                "n_genes_total": len(members),
                "mean_african": float(scores_a.mean()),
                "mean_western": float(scores_w.mean()),
                "diff_african_minus_western": diff,
                "ci_low": float(ci_low),
                "ci_high": float(ci_high),
                "crosses_zero": bool(ci_low <= 0.0 <= ci_high),
                "p_value": float(pval),
                "n_donors_african": int(scores_a.size),
                "n_donors_western": int(scores_w.size),
            }
        )

    if rows:
        adj = metrics.holm([r["p_value"] for r in rows])
        for r, p_adj in zip(rows, adj):
            r["p_holm"] = float(p_adj)
    return rows


def donor_rank_overlap(
    expr_african: np.ndarray,
    expr_western: np.ndarray,
    genes: Sequence[str],
    *,
    k: int = config.CELL_SENTENCE_LENGTH,
    n_bootstrap: int = config.N_BOOTSTRAP,
    seed: int = config.SEED,
) -> dict:
    """Measure top-k Source: cell-sentence divergence between African and Western cohorts.

    Computes both:
      1. Consensus comparison: cohort-mean African top-k vs. cohort-mean Western top-k.
      2. Donor-level distribution: each African donor's top-k vs. the Western cohort-mean top-k,
         with a bootstrap 95% CI over African donors (unit of analysis = donor).
    """
    afr = np.asarray(expr_african, dtype=np.float64)
    wes = np.asarray(expr_western, dtype=np.float64)
    wes_mean_sent = top_genes(wes.mean(axis=0), genes, k=k)
    afr_mean_sent = top_genes(afr.mean(axis=0), genes, k=k)

    cons_jacc = top_k_jaccard(afr_mean_sent, wes_mean_sent, k=k)
    cons_tau, cons_p, cons_shared = top_k_kendall_tau(afr_mean_sent, wes_mean_sent, k=k)

    donor_jaccs = []
    donor_taus = []
    for row in afr:
        sent = top_genes(row, genes, k=k)
        donor_jaccs.append(top_k_jaccard(sent, wes_mean_sent, k=k))
        tau, _, _ = top_k_kendall_tau(sent, wes_mean_sent, k=k)
        donor_taus.append(tau)

    jacc_ci = metrics.bootstrap_ci(donor_jaccs, n_resamples=n_bootstrap, seed=seed)
    tau_ci = metrics.bootstrap_ci(donor_taus, n_resamples=n_bootstrap, seed=seed + 1)

    return {
        "consensus_jaccard": cons_jacc,
        "consensus_kendall_tau": cons_tau,
        "consensus_kendall_p": cons_p,
        "consensus_shared_genes": cons_shared,
        "donor_jaccard_mean": jacc_ci.estimate,
        "donor_jaccard_ci_low": jacc_ci.low,
        "donor_jaccard_ci_high": jacc_ci.high,
        "donor_tau_mean": tau_ci.estimate,
        "donor_tau_ci_low": tau_ci.low,
        "donor_tau_ci_high": tau_ci.high,
        "n_donors_african": int(afr.shape[0]),
        "n_donors_western": int(wes.shape[0]),
    }
