"""Shared preprocessing for the HVG-based baselines (HVG+PCA and HVG+PCA+Harmony use the
exact same function, so the only difference between them is the Harmony step)."""
from __future__ import annotations

import anndata as ad
import numpy as np


def select_hvgs(a: ad.AnnData, n_top: int, flavor: str = "seurat_v3",
                batch_key: str | None = None) -> np.ndarray:
    """Boolean mask of HVGs. ``a.X`` must hold raw counts."""
    import scanpy as sc

    if a.n_vars <= n_top:
        return np.ones(a.n_vars, dtype=bool)
    tmp = ad.AnnData(X=a.X, obs=a.obs[[batch_key]] if batch_key else None, var=a.var[[]])
    if flavor == "seurat_v3":
        sc.pp.highly_variable_genes(tmp, flavor="seurat_v3", n_top_genes=n_top, batch_key=batch_key)
    else:  # seurat / cell_ranger work on log-normalised data
        sc.pp.normalize_total(tmp, target_sum=1e4)
        sc.pp.log1p(tmp)
        sc.pp.highly_variable_genes(tmp, flavor=flavor, n_top_genes=n_top, batch_key=batch_key)
    return tmp.var["highly_variable"].values.astype(bool)


def hvg_pca(a: ad.AnnData, n_hvg: int = 2000, n_pcs: int = 50, flavor: str = "seurat_v3",
            batch_key: str | None = None, scale: bool = True, seed: int = 0):
    """Counts -> HVG selection -> normalize_total(1e4) -> log1p -> (scale, clip 10) -> PCA.

    Returns (pcs [n_cells, n_pcs] float32, info dict).
    """
    import scanpy as sc

    hvg = select_hvgs(a, n_hvg, flavor, batch_key)
    b = ad.AnnData(X=a.X.copy(), obs=a.obs[[]], var=a.var[[]])
    sc.pp.normalize_total(b, target_sum=1e4)  # library size over all genes (standard scanpy order)
    sc.pp.log1p(b)
    b = b[:, hvg].copy()
    if scale:
        sc.pp.scale(b, max_value=10)
    n_pcs = min(n_pcs, b.n_vars - 1, b.n_obs - 1)
    sc.pp.pca(b, n_comps=n_pcs, random_state=seed, svd_solver="arpack" if scale else "covariance_eigh")
    info = {"n_hvg": int(hvg.sum()), "hvg_flavor": flavor, "hvg_batch_key": batch_key,
            "n_pcs": int(n_pcs), "scale": scale,
            "variance_ratio": b.uns["pca"]["variance_ratio"].round(5).tolist(),
            "hvg_genes": list(map(str, a.var_names[hvg]))}
    return b.obsm["X_pca"].astype(np.float32), info
