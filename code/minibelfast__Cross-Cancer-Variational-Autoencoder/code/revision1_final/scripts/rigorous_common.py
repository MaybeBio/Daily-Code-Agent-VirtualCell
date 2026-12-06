"""Shared, seeded model runners and evaluation utilities for the GPB revision."""
import os
import random
import time
import resource
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

SEED = 0


def set_seed(seed=SEED):
    random.seed(seed)
    np.random.seed(seed)
    try:
        import torch
        torch.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)
    except Exception:
        pass
    try:
        import scvi
        scvi.settings.seed = seed
    except Exception:
        pass


def run_ccvae(adata, batch_key, epochs=50, n_latent=20, n_layers=2,
              gene_likelihood="zinb", encode_covariates=False,
              early_stopping=True, seed=SEED):
    """The manuscript configuration: scVI with sample-level decoder conditioning."""
    import scvi
    set_seed(seed)
    scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key=batch_key)
    model = scvi.model.SCVI(
        adata, n_latent=n_latent, n_layers=n_layers, n_hidden=128,
        dropout_rate=0.1, dispersion="gene", gene_likelihood=gene_likelihood,
        encode_covariates=encode_covariates,
    )
    model.train(max_epochs=epochs, batch_size=128, early_stopping=early_stopping,
                early_stopping_patience=20, train_size=0.9,
                plan_kwargs={"lr": 1e-3, "weight_decay": 1e-5})
    emb = model.get_latent_representation()
    return np.asarray(emb), model


def run_scvi_default(adata, batch_key, epochs=50, early_stopping=True, seed=SEED):
    import scvi
    set_seed(seed)
    scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key=batch_key)
    model = scvi.model.SCVI(adata)
    model.train(max_epochs=epochs, early_stopping=early_stopping,
                early_stopping_patience=20, train_size=0.9)
    return np.asarray(model.get_latent_representation()), model


def run_scanvi(adata, batch_key, labels_key, epochs=50, seed=SEED):
    import scvi
    set_seed(seed)
    scvi.model.SCANVI.setup_anndata(
        adata, layer="counts", batch_key=batch_key, labels_key=labels_key,
        unlabeled_category="Unknown",
    )
    model = scvi.model.SCANVI(adata)
    model.train(max_epochs=epochs, early_stopping=True,
                early_stopping_patience=20, train_size=0.9)
    return np.asarray(model.get_latent_representation()), model


def run_scpoli(adata, batch_key, epochs=50, seed=SEED):
    from scarches.models.scpoli import scPoli
    import torch
    from scipy import sparse
    set_seed(seed)
    model = scPoli(adata.copy(), condition_keys=[batch_key])
    model.train(n_epochs=epochs)

    def latent_fixed(data):
        device = next(model.model.parameters()).device
        x = data.X
        labels = np.zeros(data.n_obs)
        values = data.obs[batch_key].astype(str).values
        for condition, label in model.model.condition_encoders[batch_key].items():
            labels[values == condition] = label
        c = torch.tensor(labels, device=device).unsqueeze(1).float()
        latents = []
        for start in range(0, x.shape[0], 512):
            sl = slice(start, min(start + 512, x.shape[0]))
            xb = x[sl]
            if sparse.issparse(xb):
                xb = xb.toarray()
            xb = torch.tensor(xb, device=device).float()
            latents.append(model.model.get_latent(xb, c[sl], True).cpu().detach())
        return np.asarray(torch.cat(latents))
    return latent_fixed(adata), model


def pca_embedding(adata, n_comps=50, seed=SEED):
    if "X_pca" not in adata.obsm:
        sc.pp.pca(adata, n_comps=n_comps, random_state=seed)
    return np.asarray(adata.obsm["X_pca"])


def run_harmony(adata, batch_key, seed=SEED):
    import harmonypy as hm
    X = pca_embedding(adata, 50, seed)
    ho = hm.run_harmony(X, adata.obs, batch_key, max_iter_harmony=20,
                        random_state=seed, verbose=False)
    Z = np.asarray(ho.Z_corr)
    if Z.shape[0] != adata.n_obs:
        Z = Z.T
    return Z


def run_bbknn(adata, batch_key, seed=SEED, n_components=50):
    """Return a 50-D UMAP representation and the original BBKNN graph."""
    import bbknn
    work = adata.copy()
    pca_embedding(work, 50, seed)
    bbknn.bbknn(work, batch_key=batch_key, neighbors_within_batch=15)
    sc.tl.umap(work, n_components=n_components, random_state=seed)
    graph = {
        "connectivities": work.obsp["connectivities"].tocsr(),
        "distances_matrix": work.obsp["distances"].tocsr(),
    }
    return np.asarray(work.obsm["X_umap"]), graph


def run_scanorama(adata, batch_key):
    import scanorama
    batches = adata.obs[batch_key].astype(str).unique().tolist()
    matrices, genes = [], []
    for batch in batches:
        mask = (adata.obs[batch_key].astype(str) == batch).values
        matrices.append(adata.X[mask])
        genes.append(list(adata.var_names))
    integrated, _ = scanorama.integrate(matrices, genes, dimred=50, seed=SEED)
    out = np.zeros((adata.n_obs, integrated[0].shape[1]), dtype=np.float32)
    for batch, emb in zip(batches, integrated):
        mask = (adata.obs[batch_key].astype(str) == batch).values
        out[mask] = emb
    return out


def knn_graph(X, k=25, n_jobs=4):
    import pynndescent
    X = np.asarray(X, dtype=np.float32)
    k = min(k, X.shape[0] - 1)
    index = pynndescent.NNDescent(X, n_neighbors=k, n_jobs=n_jobs,
                                  random_state=SEED)
    return index.query(X, k)


def leiden_labels(X, resolution=1.0, k=25, seed=SEED):
    mini = ad.AnnData(X=np.asarray(X, dtype=np.float32))
    sc.pp.neighbors(mini, n_neighbors=k, use_rep="X", random_state=seed)
    sc.tl.leiden(mini, resolution=resolution, key_added="cluster",
                 random_state=seed, flavor="igraph", n_iterations=2,
                 directed=False)
    return mini.obs["cluster"].astype(str).values


def evaluate_embedding(X, meta, cohort, method, k=25):
    """scIB-inspired evaluation with sample mixing measured within cancer×cell type."""
    from scib_metrics.metrics import (ilisi_knn, clisi_knn, kbet,
                                      graph_connectivity, silhouette_label,
                                      silhouette_batch)
    from scib_metrics.nearest_neighbors import NeighborsResults
    from sklearn.metrics import normalized_mutual_info_score, adjusted_rand_score

    X = np.asarray(X, dtype=np.float32)
    batch = meta["Batch"].astype(str).values
    label = meta["Reference_CellType"].astype(str).values
    cancer = meta["Cancer_Type"].astype(str).values
    strata = pd.Series(cancer).str.cat(pd.Series(label), sep="|").values

    idx, dist = knn_graph(X, k=k)
    nn = NeighborsResults(indices=idx, distances=dist)
    pred = leiden_labels(X, resolution=1.0, k=k)
    out = {
        "cohort": cohort,
        "method": method,
        "n_cells": len(X),
        "dim": X.shape[1],
        "ARI": adjusted_rand_score(label, pred),
        "NMI": normalized_mutual_info_score(label, pred),
        "ASW_label": float(silhouette_label(X, label)),
        # scib-metrics scale=True gives fixed [0, 1] directions: cLISI is
        # (n_labels - LISI)/(n_labels - 1), so higher means label preservation.
        "cLISI": float(clisi_knn(nn, label, scale=True)),
        "GraphConn": float(graph_connectivity(nn, label)),
        "ASW_batch": float(silhouette_batch(X, strata, batch)),
        "ASW_cancer_type": float(silhouette_label(X, cancer)),
        "iLISI_cancer_type": float(ilisi_knn(nn, cancer, scale=True)),
    }

    # Sample mixing is meaningful only within the same cancer and biological lineage.
    per_stratum = []
    for stratum in np.unique(strata):
        mask = strata == stratum
        n = int(mask.sum())
        batches = batch[mask]
        if n < 30 or len(np.unique(batches)) < 2:
            continue
        idx_s, dist_s = knn_graph(X[mask], k=min(k, n - 1))
        nn_s = NeighborsResults(indices=idx_s, distances=dist_s)
        # Scale iLISI separately within each stratum using its own number of batches.
        ilisi = float(ilisi_knn(nn_s, batches, scale=True))
        kb = kbet(nn_s, batches)
        acceptance = float(kb[0] if isinstance(kb, tuple) else kb)
        per_stratum.append({
            "cohort": cohort, "method": method, "stratum": stratum,
            "n_cells": n, "n_batches": len(np.unique(batches)),
            "iLISI": ilisi, "kBET": acceptance,
        })
    per = pd.DataFrame(per_stratum)
    if len(per):
        out["iLISI"] = float(np.average(per["iLISI"], weights=per["n_cells"]))
        out["kBET"] = float(np.average(per["kBET"], weights=per["n_cells"]))
    else:
        out["iLISI"] = np.nan
        out["kBET"] = np.nan
    out["Overall_bio"] = float(np.mean([out[x] for x in
        ["NMI", "ARI", "ASW_label", "cLISI", "GraphConn"]]))
    out["Overall_batch"] = float(np.nanmean([out[x] for x in
        ["iLISI", "kBET", "ASW_batch"]]))
    out["Overall_score"] = 0.6 * out["Overall_bio"] + 0.4 * out["Overall_batch"]
    return out, per


def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024


def save_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(pd.io.json.dumps(obj, indent=2) if False else __import__("json").dumps(obj, indent=2))
