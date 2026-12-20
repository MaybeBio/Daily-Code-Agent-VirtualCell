#!/usr/bin/env python3
"""Score UCE against the paper's own PCA/random pipeline, on the same cells.

`uce_eval.py` scores everything on the gene matrix UCE can see, which is fair
internally but not comparable with Table 1: the rest of the paper builds PCA and
the random floor on 2,000 HVGs of the full matrix. This script therefore scores
the UCE embedding twice - once against representations built from UCE's gene
subset, once against representations built exactly like the rest of the paper -
so the UCE row can sit in the same table as Geneformer without a footnote.

Cells are matched by name, so the three representations always see identical cells.

Usage: python uce_eval2.py <uce_adata.h5ad> <raw.h5ad> <out.json>
"""
import json
import sys

import numpy as np
import scanpy as sc
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score, silhouette_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.neighbors import KNeighborsClassifier
from sklearn.random_projection import GaussianRandomProjection


def knn_acc(emb, labels, keep=False):
    knn = KNeighborsClassifier(n_neighbors=15, metric="euclidean", n_jobs=-1)
    pred = cross_val_predict(knn, emb, labels, cv=StratifiedKFold(n_splits=3), n_jobs=1)
    acc = float((pred == labels).mean())
    return (acc, pred) if keep else acc


def leiden_labels(pca, seed=0):
    t = sc.AnnData(np.zeros((pca.shape[0], 2), dtype=np.float32))
    t.obsm["X_pca"] = pca
    sc.pp.neighbors(t, n_neighbors=15, use_rep="X_pca", random_state=seed)
    sc.tl.leiden(t, resolution=0.8, flavor="igraph", n_iterations=2, directed=False,
                 random_state=seed)
    return np.asarray(t.obs["leiden"].astype(str), dtype=str)


def score(emb, lab, name, out, preds=None):
    sil = float(silhouette_score(emb, lab, sample_size=min(5000, len(lab)), random_state=0))
    ari = float(adjusted_rand_score(lab, leiden_labels(emb if emb.shape[1] < 2000 else
                                                       PCA(n_components=50, random_state=0)
                                                       .fit_transform(emb))))
    acc, pred = knn_acc(emb, lab, keep=True)
    if preds is not None:
        preds[name] = pred
    out.append({"method": name, "dim": int(emb.shape[1]), "silhouette": sil,
                "knn": acc, "ari": ari})
    print("    %-14s sil=%+.3f knn=%.3f ari=%.3f" % (name, sil, out[-1]["knn"], ari), flush=True)


def main(uce_path, raw_path, out_path):
    u = sc.read_h5ad(uce_path)
    r = sc.read_h5ad(raw_path)
    r = r[u.obs_names].copy()                     # identical cells, same order
    uce = np.asarray(u.obsm["X_uce"], dtype=np.float32)
    res = {"cells": int(u.n_obs), "blocks": {}}
    PRED = {}

    # --- block A: everything built on the gene subset UCE can see -------------
    a = u.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    Xa = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X, dtype=np.float32)
    sa = a.copy()
    sc.pp.scale(sa, max_value=10)
    sc.tl.pca(sa, n_comps=50, svd_solver="arpack", random_state=0)
    pca_a = np.asarray(sa.obsm["X_pca"], dtype=np.float32)
    lab_a = leiden_labels(pca_a)
    out = []
    print("  [labels from PCA on UCE's %d genes]" % a.n_vars, flush=True)
    PRED["labels_subset"] = {}
    score(pca_a, lab_a, "pca50_subset", out, PRED["labels_subset"])
    score(GaussianRandomProjection(50, random_state=0).fit_transform(Xa), lab_a, "random50_subset", out, PRED["labels_subset"])
    score(uce, lab_a, "uce", out, PRED["labels_subset"])
    ari_uce = out[-1]["ari"]
    res["blocks"]["labels_subset"] = out

    # --- block B: the paper's pipeline on the full matrix --------------------
    b = r
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    sc.pp.highly_variable_genes(b, n_top_genes=2000)
    b = b[:, b.var.highly_variable].copy()
    Xb = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X, dtype=np.float32)
    sb = b.copy()
    sc.pp.scale(sb, max_value=10)
    sc.tl.pca(sb, n_comps=50, svd_solver="arpack", random_state=0)
    pca_b = np.asarray(sb.obsm["X_pca"], dtype=np.float32)
    lab_b = leiden_labels(pca_b)
    out = []
    print("  [labels from PCA on 2,000 HVGs, the paper's pipeline]", flush=True)
    PRED["labels_hvg"] = {}
    score(pca_b, lab_b, "pca50_hvg", out, PRED["labels_hvg"])
    score(GaussianRandomProjection(50, random_state=0).fit_transform(Xb), lab_b, "random50_hvg", out, PRED["labels_hvg"])
    score(uce, lab_b, "uce", out, PRED["labels_hvg"])
    res["blocks"]["labels_hvg"] = out

    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)

    # per-cell predictions for paired bootstrap CIs (same cells for every method)
    npz_path = out_path[:-5] + "_pred.npz"
    save = {"cells": np.asarray(u.obs_names.astype(str))}
    for blk, d in PRED.items():
        save[blk + "__labels"] = np.asarray(lab_a if blk == "labels_subset" else lab_b).astype(str)
        for m, pr in d.items():
            save[f"{blk}__{m}"] = np.asarray(pr).astype(str)
    np.savez_compressed(npz_path, **save)
    print("wrote", npz_path, flush=True)
    print("wrote", out_path, "| UCE ari vs subset-PCA %.3f, same embedding under HVG labels %.3f"
          % (ari_uce, out[-1]["ari"]), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
