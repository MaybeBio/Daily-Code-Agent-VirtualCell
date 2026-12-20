"""Global (corpus-level) value bins, as a registered tokenizer.

Intervention for RQ3c.  The repo's ``binned`` tokenizer uses per-cell
equal-frequency bins.  That makes each cell's bin histogram almost fixed by
construction, so the bins of the visible tokens tell a model which bins the
masked tokens must fill.  The target becomes partly a counting puzzle about
the cell's own histogram, not a statement about biology.

Here the bin edges are quantiles of ALL non-zero log1p(CP10K) values in the
training split (fitted once, on train only).  A cell's histogram is then
free: a cell with many high values has many high bins.  CP10K still removes
the global scale of depth; sampling noise and ties at low depth remain.
"""
from __future__ import annotations

from typing import Any, Dict, Optional

import numpy as np
import scipy.sparse as sp

from src.core.base import BaseTokenizer
from src.core.registry import TOKENIZERS, register_tokenizer

if "global_binned" not in TOKENIZERS:
    @register_tokenizer("global_binned")
    class GlobalBinnedTokenizer(BaseTokenizer):
        produces_bins = True

        def __init__(self, n_bins: int = 21, max_genes: int = 1024, seed: int = 0):
            self.n_bins = int(n_bins)
            self.max_genes = int(max_genes)
            self.edges: Optional[np.ndarray] = None

        @property
        def n_value_bins(self) -> int:
            return self.n_bins + 1

        def fit(self, X_train) -> "GlobalBinnedTokenizer":
            if self.edges is not None:
                raise RuntimeError("GlobalBinnedTokenizer.fit called twice (fit on train only)")
            v = X_train.data if sp.issparse(X_train) else np.asarray(X_train).ravel()
            v = v[v > 0]
            # unique edges: the many tied low values (count 1) collapse into
            # fewer bins, which is the honest resolution of the data
            self.edges = np.unique(np.quantile(v, np.linspace(0, 1, self.n_bins + 1)[1:-1]))
            return self

        def __call__(self, values: np.ndarray, gene_ids: np.ndarray) -> Dict[str, Any]:
            if self.edges is None:
                raise RuntimeError("fit the global tokenizer on the training split first")
            values = np.asarray(values, dtype=np.float32).ravel()
            gene_ids = np.asarray(gene_ids, dtype=np.int64).ravel()
            keep = np.flatnonzero(values > 0)
            if keep.size > self.max_genes:
                order = np.argsort(-values[keep])[: self.max_genes]
                keep = keep[np.sort(order)]
            bins = (np.searchsorted(self.edges, values[keep], side="right") + 1).astype(np.int64)
            bins = np.clip(bins, 1, self.n_bins)
            return {"gene_ids": gene_ids[keep], "values": bins.astype(np.float32),
                    "value_bins": bins}
