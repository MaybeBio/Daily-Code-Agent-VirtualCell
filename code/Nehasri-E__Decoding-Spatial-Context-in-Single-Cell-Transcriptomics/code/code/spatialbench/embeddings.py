"""Baseline representations (PCA-HVG, scVI, label oracle, random) + identity-clustering check.

Foundation-model embeddings (Nicheformer, scGPT, UCE, ...) are produced by
each member's own scripts and saved as ``.npy`` + obs-name list; they enter
the framework through :func:`spatialbench.data.align_embedding`.
"""
from __future__ import annotations

import numpy as np


def pca_hvg(adata_counts, n_hvg: int = 2000, n_pcs: int = 50, seed: int = 0) -> np.ndarray:
    """normalize_total(1e4) -> log1p -> top-n HVG (Seurat flavour) -> scale -> PCA."""
    import scanpy as sc
    a = adata_counts.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    if n_hvg < a.n_vars:  # targeted panels (MERFISH, Xenium) are already gene-selected
        sc.pp.highly_variable_genes(a, n_top_genes=n_hvg, flavor="seurat")
        a = a[:, a.var.highly_variable].copy()
    sc.pp.scale(a, max_value=10)
    sc.pp.pca(a, n_comps=n_pcs, random_state=seed)
    return a.obsm["X_pca"]


def scvi_latent(adata_counts, n_hvg: int = 2000, n_latent: int = 30,
                max_epochs: int = 400, seed: int = 0) -> np.ndarray:
    """scVI latent mean on raw counts, HVGs chosen with seurat_v3 on counts."""
    import scanpy as sc
    import scvi
    scvi.settings.seed = seed
    a = adata_counts.copy()
    if n_hvg < a.n_vars:
        sc.pp.highly_variable_genes(a, n_top_genes=n_hvg, flavor="seurat_v3")
        a = a[:, a.var.highly_variable].copy()
    scvi.model.SCVI.setup_anndata(a)
    m = scvi.model.SCVI(a, n_latent=n_latent)
    m.train(max_epochs=max_epochs, early_stopping=True, enable_progress_bar=False)
    return m.get_latent_representation()


def label_oracle(labels, noise: float = 1e-3, seed: int = 0) -> np.ndarray:
    """Embedding that knows each cell's type perfectly and nothing else.

    One-hot of the label plus tiny noise. The noise breaks the massive ties
    between same-type cells at random; without it ties would be broken by row
    order, and row order in imaging data often follows the scan path, which
    would leak position into the "neighbours".
    """
    cats, codes = np.unique(np.asarray(labels).astype(str), return_inverse=True)
    Z = np.zeros((len(codes), len(cats)))
    Z[np.arange(len(codes)), codes] = 1.0
    return Z + noise * np.random.default_rng(seed).standard_normal(Z.shape)


def random_embedding(n: int, dim: int = 50, seed: int = 0) -> np.ndarray:
    """Lower bound: neighbours carry no information."""
    return np.random.default_rng(seed).standard_normal((n, dim))


def identity_scores(Z, labels, n_seeds: int = 5) -> dict:
    """Does the embedding capture cell identity? KMeans(C) vs labels -> NMI, ARI.

    Reported alongside spatial recovery (NMI/ARI identity check):
    it separates "embedding knows cell type" from "embedding knows niche".
    """
    from sklearn.cluster import KMeans
    from sklearn.metrics import normalized_mutual_info_score as nmi, adjusted_rand_score as ari
    C = len(np.unique(labels))
    r = [KMeans(C, n_init=10, random_state=s).fit_predict(Z) for s in range(n_seeds)]
    return {"nmi": float(np.mean([nmi(labels, p) for p in r])),
            "ari": float(np.mean([ari(labels, p) for p in r]))}
