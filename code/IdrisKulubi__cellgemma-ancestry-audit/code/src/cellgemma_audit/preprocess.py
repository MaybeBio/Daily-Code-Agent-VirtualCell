"""Turning an AnnData object into something CellGemma will accept.

This is the step that will take most of the project's time, and the step where a silent
mistake is most likely. CellGemma represents a cell as a ranked list of its top-1,000
expressed genes after: pseudobulking, restriction to protein-coding genes, library-size
normalisation, and log1p.

If your normalisation differs from the decoder's, the decoder is wrong for your data —
that is the documented failure mode this project is about, so be precise here and record
exactly what you did in LOG.md.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

# The Mean Global line is NOT a ranking of the prior by |shift|. Per the card it is
# top_genes(max(0, control + mean_delta)) — see prompts.mean_shift_baseline.
__all__ = ["cell_sentence", "pseudobulk", "donor_counts"]


def cell_sentence(
    expression: np.ndarray, gene_names: Sequence[str], n_top: int = 1000
) -> list[str]:
    """Rank a single normalised expression vector into a cell sentence, highest first.

    Only genes with expression > 0 are listed, as the card specifies. This delegates to
    `prompts.top_genes` so there is exactly one ranking implementation in the project.

    `expression` must already be pseudobulked, protein-coding-subset, library-size normalised
    and log1p transformed. This function does not do any of that — it only ranks, so that the
    normalisation decisions stay visible in your pipeline rather than hidden in here.
    """
    from .prompts import top_genes

    return top_genes(expression, gene_names, k=n_top)


def pseudobulk(counts: np.ndarray, groups: Sequence) -> tuple[np.ndarray, list]:
    """Sum counts within each group, returning (n_groups, n_genes) and the group labels.

    Group by donor and cell type together — pseudobulking across cell types averages away
    the thing you are trying to measure.

    Normalisation is deliberately NOT applied here. Do it explicitly afterwards so the choice
    appears in your script and in your log.
    """
    counts = np.asarray(counts, dtype=float)
    groups = np.asarray(groups)
    if counts.shape[0] != groups.shape[0]:
        raise ValueError(f"{counts.shape[0]} rows vs {groups.shape[0]} group labels")
    labels = list(dict.fromkeys(groups.tolist()))  # preserve first-seen order
    out = np.zeros((len(labels), counts.shape[1]), dtype=float)
    for i, lab in enumerate(labels):
        out[i] = counts[groups == lab].sum(axis=0)
    return out, labels


def donor_counts(donors: Sequence, conditions: Sequence) -> dict[tuple, int]:
    """Unique donors per condition. Use this to apply the preregistered inclusion threshold.

    Returns {(condition,): n_unique_donors}. Compare against
    `config.MIN_DONORS_PER_CONDITION` and drop cell types that fall short — then report
    which ones you dropped.
    """
    donors = np.asarray(donors)
    conditions = np.asarray(conditions)
    return {
        (c,): int(np.unique(donors[conditions == c]).size)
        for c in np.unique(conditions)
    }
