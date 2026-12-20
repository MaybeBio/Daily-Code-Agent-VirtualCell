"""Gene-module ("metagene") tokenization, as a registered tokenizer.

Intervention for RQ3.  The hypothesis is that a per-gene target is mostly
count-sampling noise, so the cell-dependent part of the masked-value loss is
small.  Summing the counts of co-expressed genes before tokenizing lowers the
relative sampling noise of each token (a Poisson sum of N genes has a
coefficient of variation ~1/sqrt(total count)).  The pretext target then
carries more information about the cell.

Fit (training split only; the data module calls ``fit`` once on train):
    genes are z-scored across training cells and grouped with k-means into
    ``n_modules`` modules.  No labels are used.

Call (one cell):
    module value = sum over the module's genes of expm1(log1p CP10K)
    (i.e. CP10K), then the scGPT-style per-cell equal-frequency bins over
    the non-zero modules.  Token ids are ``first_gene_id + module_index``,
    so they stay inside the vocabulary the stem already allocates.

Trade-off, stated: genes inside one module become indistinguishable to the
model.  A subtype marked by a single gene can be lost.  The probe on cell
type measures whether that cost is paid here.
"""
from __future__ import annotations

from typing import Any, Dict, Optional

import numpy as np
import scipy.sparse as sp
from scipy.stats import rankdata

from src.core.base import BaseTokenizer
from src.core.registry import TOKENIZERS, register_tokenizer

if "module_binned" not in TOKENIZERS:
    @register_tokenizer("module_binned")
    class ModuleBinnedTokenizer(BaseTokenizer):
        produces_bins = True

        def __init__(self, n_modules: int = 32, n_bins: int = 21, max_genes: int = 1024,
                     seed: int = 0):
            self.n_modules = int(n_modules)
            self.n_bins = int(n_bins)
            self.max_genes = int(max_genes)   # unused; kept for config symmetry
            self.seed = int(seed)
            self.assign: Optional[np.ndarray] = None
            self._fitted = False

        @property
        def n_value_bins(self) -> int:
            return self.n_bins + 1

        def fit(self, X_train) -> "ModuleBinnedTokenizer":
            if self._fitted:
                raise RuntimeError("ModuleBinnedTokenizer.fit called twice (fit on train only)")
            from sklearn.cluster import KMeans
            X = X_train.toarray() if sp.issparse(X_train) else np.asarray(X_train)
            Z = (X - X.mean(0)) / (X.std(0) + 1e-6)          # cells x genes
            k = min(self.n_modules, Z.shape[1])
            km = KMeans(n_clusters=k, n_init=4, random_state=self.seed).fit(Z.T)
            self.assign = km.labels_.astype(np.int64)
            self.module_sizes = np.bincount(self.assign, minlength=k)
            self._fitted = True
            return self

        def __call__(self, values: np.ndarray, gene_ids: np.ndarray) -> Dict[str, Any]:
            if self.assign is None:
                raise RuntimeError("fit the module tokenizer on the training split first")
            v = np.expm1(np.asarray(values, dtype=np.float64).ravel())
            k = int(self.assign.max()) + 1
            m = np.bincount(self.assign, weights=v, minlength=k)
            keep = np.flatnonzero(m > 0)
            base = int(np.asarray(gene_ids).min())
            if keep.size == 0:
                return {"gene_ids": np.zeros(0, np.int64), "values": np.zeros(0, np.float32),
                        "value_bins": np.zeros(0, np.int64)}
            q = rankdata(m[keep], method="average") / keep.size
            bins = np.clip(np.ceil(q * self.n_bins).astype(np.int64), 1, self.n_bins)
            return {"gene_ids": (base + keep).astype(np.int64),
                    "values": bins.astype(np.float32), "value_bins": bins}
