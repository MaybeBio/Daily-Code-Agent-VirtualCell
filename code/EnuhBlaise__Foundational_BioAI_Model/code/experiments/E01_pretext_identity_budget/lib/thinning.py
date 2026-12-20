"""Depth equalization by binomial thinning, as a registered data source.

Intervention for RQ3.  Every cell is down-sampled to the same number of UMIs
before anything else happens.  Thinning a count ``c`` with probability ``p``
gives ``Binomial(c, p)``, which is exactly the count the cell would have
shown at a lower capture rate, so the noise model of the data is preserved
(this is the reason to thin instead of rescale).

Cells below the target depth cannot be thinned up.  They are dropped, and
the number dropped is recorded in ``uns`` so it is visible in every run.

Used through the registry, so no repo code changes:

    source:
      name: thinned
      inner: {name: synthetic, n_cells: 3000, ...}
      target_quantile: 0.1      # or target_depth: 2000
"""
from __future__ import annotations

import logging
from typing import Any, Dict, Optional

import numpy as np
import scipy.sparse as sp

from src.core.base import BaseSource
from src.core.registry import SOURCES, register_source

log = logging.getLogger(__name__)


def thin_counts(X, target: float, seed: int = 0):
    """Binomially thin each row of ``X`` to ``target`` total counts in
    expectation.  Rows with depth < target are returned with a mask."""
    X = sp.csr_matrix(X).astype(np.float64)
    lib = np.asarray(X.sum(1)).ravel()
    keep = lib >= target
    p = np.divide(target, lib, out=np.zeros_like(lib), where=lib > 0)
    rng = np.random.default_rng(seed)
    rows = np.repeat(np.arange(X.shape[0]), np.diff(X.indptr))
    data = rng.binomial(X.data.astype(np.int64), np.clip(p[rows], 0, 1)).astype(np.float32)
    Y = sp.csr_matrix((data, X.indices, X.indptr), shape=X.shape)
    Y.eliminate_zeros()
    return Y, keep


if "thinned" not in SOURCES:
    @register_source("thinned")
    class ThinnedSource(BaseSource):
        def __init__(self, inner: Dict[str, Any], target_depth: Optional[float] = None,
                     target_quantile: Optional[float] = 0.1, seed: int = 0):
            if target_depth is None and target_quantile is None:
                raise ValueError("give target_depth or target_quantile")
            self.inner_cfg = dict(inner)
            self.target_depth = target_depth
            self.target_quantile = target_quantile
            self.seed = int(seed)
            self._prov = "thinned(?)"

        def load(self):
            inner = SOURCES.build(dict(self.inner_cfg))
            adata = inner.load()
            X = sp.csr_matrix(adata.X)
            lib = np.asarray(X.sum(1)).ravel()
            target = (float(self.target_depth) if self.target_depth is not None
                      else float(np.quantile(lib, self.target_quantile)))
            Y, keep = thin_counts(X, target, seed=self.seed)
            adata.X = Y
            adata = adata[keep].copy()
            if "observed_library_size" in adata.obs:
                adata.obs["observed_library_size"] = np.asarray(adata.X.sum(1)).ravel()
            adata.uns["thinning"] = {"target_depth": target,
                                     "dropped_cells": int((~keep).sum()),
                                     "kept_cells": int(keep.sum())}
            self._prov = (f"thinned(target={target:.0f}, dropped={int((~keep).sum())}) "
                          f"<- {inner.provenance}")
            log.info("thinning: target %.0f UMIs, dropped %d of %d cells",
                     target, int((~keep).sum()), keep.size)
            return adata

        @property
        def provenance(self) -> str:
            return self._prov
