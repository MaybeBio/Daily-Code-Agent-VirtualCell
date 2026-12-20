#!/usr/bin/env python3
"""Score the same three representations against CURATED cell-type labels (obs['cell_type']).

This removes the labelling circularity of grading against Leiden clusters derived from PCA.

usage: gb_eval_ext.py <uce_adata.h5ad> <prep.h5ad> <out.json> [label_col]
writes <out.json> and <out>_pred.npz (per-cell predictions for paired bootstrap).
"""
import json
import sys

import numpy as np
import scanpy as sc
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score, silhouette_score
from sklearn.model_selection import StratifiedKFold, GroupKFold, cross_val_predict
from sklearn.neighbors import KNeighborsClassifier
from sklearn.random_projection import GaussianRandomProjection

uce_path, prep_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
LABEL = sys.argv[4] if len(sys.argv) > 4 else "cell_type"


def knn(emb, y, groups=None, seed=0):
    clf = KNeighborsClassifier(n_neighbors=15, metric="euclidean", n_jobs=-1)
    if groups is not None and len(np.unique(groups)) >= 2:
        cv = GroupKFold(n_splits=min(5, len(np.unique(groups))))
        pred = cross_val_predict(clf, emb, y, cv=cv, groups=groups, n_jobs=1)
    else:
        pred = cross_val_predict(clf, emb, y, cv=StratifiedKFold(n_splits=3, shuffle=True, random_state=seed), n_jobs=1)
    return float((pred == y).mean()), pred


def balanced_acc(y, pred):
    cls = np.unique(y)
    return float(np.mean([(pred[y == c] == c).mean() for c in cls]))


def leiden(pca, seed=0):
    t = sc.AnnData(np.zeros((pca.shape[0], 2), dtype=np.float32))
    t.obsm["X_pca"] = pca
    sc.pp.neighbors(t, n_neighbors=15, use_rep="X_pca", random_state=seed)
    sc.tl.leiden(t, resolution=0.8, flavor="igraph", n_iterations=2, directed=False, random_state=seed)
    return np.asarray(t.obs["leiden"].astype(str), dtype=str)


def main():
    u = sc.read_h5ad(uce_path)
    p = sc.read_h5ad(prep_path)
    p = p[u.obs_names].copy()
    if LABEL not in p.obs.columns:
        print(f"!! no {LABEL} column; columns: {list(p.obs.columns)[:12]}")
        sys.exit(2)
    y = np.asarray(p.obs[LABEL].astype(str))
    vals, counts = np.unique(y, return_counts=True)
    rare = {v for v, c in zip(vals, counts) if c < 3}
    if rare:
        print(f"  dropping {len(rare)} label(s) with <3 cells: {sorted(rare)[:5]}", flush=True)
    keep = (y != "nan") & np.array([v not in rare for v in y])
    if (~keep).any():                            # drop unannotated cells
        u, p, y = u[keep].copy(), p[keep].copy(), y[keep]
    uce = np.asarray(u.obsm["X_uce"], dtype=np.float32)

    # PCA / random projection on 2,000 HVGs of the full matrix (the paper's pipeline)
    b = p
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    sc.pp.highly_variable_genes(b, n_top_genes=2000)
    b = b[:, b.var.highly_variable].copy()
    Xb = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X, dtype=np.float32)
    sb = b.copy()
    sc.pp.scale(sb, max_value=10)
    sc.tl.pca(sb, n_comps=50, svd_solver="arpack", random_state=0)
    pca = np.asarray(sb.obsm["X_pca"], dtype=np.float32)
    rp = GaussianRandomProjection(50, random_state=0).fit_transform(Xb)

    groups = None
    for col in ("donor_id", "donor", "batch", "sample_id"):
        if col in p.obs.columns and p.obs[col].astype(str).nunique() >= 2:
            groups = np.asarray(p.obs[col].astype(str))
            break
    res = {"cells": int(u.n_obs), "label": LABEL, "n_classes": int(len(np.unique(y))),
           "donor_col": None if groups is None else col, "n_donors": None if groups is None else int(len(np.unique(groups))),
           "label_counts_top": {str(k): int(v) for k, v in
                                zip(*np.unique(y, return_counts=True))}, "blocks": {}}
    preds = {}
    for name, emb in (("pca50_hvg", pca), ("random50_hvg", rp), ("uce", uce)):
        acc, pr = knn(emb, y, groups=groups)
        sil = float(silhouette_score(emb, y, sample_size=min(5000, len(y)), random_state=0))
        ari = float(adjusted_rand_score(y, leiden(emb if emb.shape[1] < 2000 else
                                                  PCA(n_components=50, random_state=0).fit_transform(emb))))
        res["blocks"][name] = {"knn": acc, "balanced_acc": balanced_acc(y, pr),
                               "silhouette": sil, "ari_vs_curated": ari, "dim": int(emb.shape[1])}
        preds[name] = pr
        print(f"  {name:14s} knn={acc:.4f} bal={balanced_acc(y, pr):.4f} sil={sil:+.3f} ari={ari:.3f}", flush=True)

    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    np.savez_compressed(out_path[:-5] + "_pred.npz",
                        cells=np.asarray(u.obs_names.astype(str)), labels=y.astype(str),
                        **{k: v.astype(str) for k, v in preds.items()})
    print("wrote", out_path, flush=True)


if __name__ == "__main__":
    main()
