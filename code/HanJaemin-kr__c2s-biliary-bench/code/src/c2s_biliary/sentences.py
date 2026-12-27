"""Turn expression matrices into "cell sentences".

A cell sentence is the list of genes expressed in one cell, ordered from the
highest expression to the lowest. Genes with zero expression are left out.

Ranking inside a cell does not change under per-cell scaling or log1p, so raw
counts and normalised values give the same sentence.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
from scipy import sparse


def cell_sentences(X, gene_names: Sequence[str], n_genes: int = 200) -> list[list[str]]:
    """Return the top ``n_genes`` gene names of every cell, highest first.

    X is a cells x genes matrix (dense array or scipy sparse). Ties keep the
    column order of X, so the result is deterministic. A cell with fewer than
    ``n_genes`` expressed genes gets a shorter sentence.
    """
    if n_genes < 1:
        raise ValueError("n_genes must be at least 1")
    names = np.asarray(gene_names, dtype=object)
    if X.shape[1] != len(names):
        raise ValueError(
            f"matrix has {X.shape[1]} genes but {len(names)} gene names were given"
        )

    X = sparse.csr_matrix(X)
    X.sort_indices()
    out: list[list[str]] = []
    for i in range(X.shape[0]):
        start, end = X.indptr[i], X.indptr[i + 1]
        values = X.data[start:end]
        columns = X.indices[start:end]
        keep = values > 0
        values, columns = values[keep], columns[keep]
        order = np.argsort(-values, kind="stable")[:n_genes]
        out.append(names[columns[order]].tolist())
    return out
