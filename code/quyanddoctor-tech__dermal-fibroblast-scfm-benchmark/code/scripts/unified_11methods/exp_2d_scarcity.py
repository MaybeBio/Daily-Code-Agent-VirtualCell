#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
2D data-scarcity grid for GSE195452 (cell-type classification track only).

Design (see new_plan/PHASE2_MINIMAL_PROTOCOL.md):
  N_donor in {6,15,40,100} x N_cells/class in {8,32,128,all} x seeds x 5 folds
  Methods: classical (PCA50+LR) and frozen FM probe (precomputed embeddings + LR).

Hard rules implemented here
---------------------------
1. Only TRAINING cells are subsampled. Test folds are always used in full and never touched.
2. HVG selection, normalization, scaling, PCA and LR are all fitted inside each
   downsampled training set (no global preprocessing before splitting).
3. Works with any fold subset and condition subset, so it can be smoke-tested fast.

Usage examples
--------------
# smoke test: 1 fold, 1 condition, classical
python exp_2d_scarcity.py --methods classical --n-list 6 --cells-list 8 --seeds 42 --folds 0 --out new_plan/out_smoke

# full classical + frozen grid
python exp_2d_scarcity.py --methods classical,frozen --embedding-npy PATH/gf_embeddings.npy --out new_plan/out

# full classical only (fast)
python exp_2d_scarcity.py --methods classical --out new_plan/out_classical
"""

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix, f1_score
from sklearn.preprocessing import StandardScaler


def parse_int_list(s):
    return [int(x) for x in str(s).split(",") if x.strip() != ""]


def parse_cells_list(s):
    out = []
    for x in str(s).split(","):
        x = x.strip().lower()
        if x == "":
            continue
        out.append("all" if x == "all" else int(x))
    return out


def parse_folds(s):
    s = str(s).strip().lower()
    if s in ("all", "*"):
        return None
    return [int(x) for x in s.split(",") if x.strip() != ""]


def stratified_donor_sample(pool_donors, disease_map, n_target, rng):
    """Sample n_target donors stratified by disease (proportional allocation)."""
    pool_donors = sorted(pool_donors)
    diseases = sorted(set(disease_map[d] for d in pool_donors))
    groups = {k: sorted([d for d in pool_donors if disease_map[d] == k]) for k in diseases}
    total = len(pool_donors)
    n_target = min(n_target, total)
    if n_target < len(diseases):
        return sorted(rng.choice(pool_donors, size=n_target, replace=False).tolist())
    raw = {k: len(groups[k]) * n_target / total for k in diseases}
    alloc = {k: min(len(groups[k]), max(1, int(np.floor(raw[k])))) for k in diseases}
    while sum(alloc.values()) < n_target:
        cand = [(raw[k] - alloc[k], k) for k in diseases if alloc[k] < len(groups[k])]
        if not cand:
            break
        cand.sort(reverse=True)
        alloc[cand[0][1]] += 1
    while sum(alloc.values()) > n_target:
        cand = [(alloc[k] - raw[k], k) for k in diseases if alloc[k] > 1]
        if not cand:
            break
        cand.sort(reverse=True)
        alloc[cand[0][1]] -= 1
    chosen = []
    for k in diseases:
        chosen.extend(rng.choice(groups[k], size=alloc[k], replace=False).tolist())
    return sorted(chosen)


def sample_cells(train_obs, k, rng):
    """Sample up to k cells per (donor, label) from the training pool."""
    if k == "all":
        return train_obs.index.to_numpy()
    idxs = []
    for (donor, label), sub in train_obs.groupby(["__donor", "__label"], sort=False):
        arr = sub.index.to_numpy()
        m = min(int(k), len(arr))
        if m > 0:
            idxs.append(rng.choice(arr, size=m, replace=False))
    if not idxs:
        return np.array([], dtype=train_obs.index.dtype)
    return np.sort(np.concatenate(idxs))


def hvg_by_variance(X, n_hvg):
    X = X.tocsr()
    mean = np.asarray(X.mean(axis=0)).ravel()
    sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
    var = sq - mean * mean
    order = np.argsort(var)[::-1][: min(n_hvg, X.shape[1])]
    return np.sort(order)


def align_proba_and_predict(clf, X_eval, n_classes):
    """Return (pred, proba_full) aligned to global class indices 0..n_classes-1."""
    n_samples = X_eval.shape[0]
    proba_full = np.zeros((n_samples, n_classes), dtype=np.float32)
    raw_proba = clf.predict_proba(X_eval)
    classes_present = np.asarray(clf.classes_, dtype=np.int64)
    proba_full[:, classes_present] = raw_proba.astype(np.float32)
    pred = clf.predict(X_eval).astype(np.int64)
    return pred, proba_full


def fit_lr_aligned(Ztr, ytr, Zte, n_classes, C=1.0):
    """Fit balanced L2 LogisticRegression with global n_classes alignment and single-class guard."""
    present = np.unique(ytr)
    if len(present) < 2:
        only_cls = int(present[0])
        pred = np.full(Zte.shape[0], only_cls, dtype=np.int64)
        proba_full = np.zeros((Zte.shape[0], n_classes), dtype=np.float32)
        proba_full[:, only_cls] = 1.0
        return pred, proba_full, present
    clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=C)
    clf.fit(Ztr, ytr)
    pred, proba_full = align_proba_and_predict(clf, Zte, n_classes)
    return pred, proba_full, present


def classical_fit_predict(Xtr, ytr, Xte, n_classes, n_hvg=2000, n_pca=50, C=1.0, seed=0):
    Xtr = sp.csr_matrix(Xtr)
    idx = hvg_by_variance(Xtr, n_hvg)
    Dtr = Xtr[:, idx].toarray().astype(np.float32)
    Dte = sp.csr_matrix(Xte)[:, idx].toarray().astype(np.float32)

    def norm_log(D):
        s = D.sum(axis=1, keepdims=True)
        s[s == 0] = 1.0
        return np.log1p(D / s * 1e4)

    Dtr = norm_log(Dtr)
    Dte = norm_log(Dte)
    scaler = StandardScaler().fit(Dtr)
    Dtr = scaler.transform(Dtr)
    Dte = scaler.transform(Dte)
    n_comp = max(1, min(n_pca, Dtr.shape[0] - 1, Dtr.shape[1]))
    pca = PCA(n_components=n_comp, random_state=seed)
    Ztr = pca.fit_transform(Dtr)
    Zte = pca.transform(Dte)
    return fit_lr_aligned(Ztr, ytr, Zte, n_classes=n_classes, C=C)


def frozen_fit_predict(Etr, ytr, Ete, n_classes, C=1.0):
    scaler = StandardScaler().fit(Etr)
    Ztr = scaler.transform(Etr)
    Zte = scaler.transform(Ete)
    return fit_lr_aligned(Ztr, ytr, Zte, n_classes=n_classes, C=C)


def aligned_balanced_accuracy(y_true, y_pred, n_classes):
    """Balanced accuracy computed strictly on global labels 0..n_classes-1 (mean recall over present test classes)."""
    cm = confusion_matrix(y_true, y_pred, labels=np.arange(n_classes))
    support = cm.sum(axis=1)
    valid = support > 0
    if not np.any(valid):
        return float("nan")
    recalls = np.zeros(n_classes, dtype=np.float64)
    recalls[valid] = np.diag(cm)[valid] / support[valid]
    return float(recalls[valid].mean())


def donor_median_f1(y, pred, donors):
    vals = []
    for d in pd.unique(donors):
        m = donors == d
        labels_present = sorted(set(y[m].tolist()))
        if len(labels_present) < 2:
            continue
        vals.append(f1_score(y[m], pred[m], average="macro", labels=labels_present, zero_division=0))
    return float(np.median(vals)) if vals else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", default="bioinfo/geo/gse195452/gse195452_fib_raw.h5ad")
    ap.add_argument("--splits", default="bioinfo/geo/gse195452/splits_gse195452_5fold.json")
    ap.add_argument("--out", default="new_plan/out")
    ap.add_argument("--label-col", default="cell_type")
    ap.add_argument("--donor-col", default="donor_id")
    ap.add_argument("--disease-col", default="disease")
    ap.add_argument("--fold-col", default="fold_5_name")
    ap.add_argument("--n-list", default="6,15,40,100")
    ap.add_argument("--cells-list", default="8,32,128,all")
    ap.add_argument("--seeds", default="42,2026,2027")
    ap.add_argument("--folds", default="all")
    ap.add_argument("--methods", default="classical")
    ap.add_argument("--embedding-npy", default="")
    ap.add_argument("--embedding-meta", default="",
                    help="optional meta_*.csv to verify row-by-row alignment with h5ad (auto-detected if omitted)")
    ap.add_argument("--hvg", type=int, default=2000)
    ap.add_argument("--pca", type=int, default=50)
    ap.add_argument("--lr-c", type=float, default=1.0)
    ap.add_argument("--max-cells-per-donor", type=int, default=0,
                    help="optional cap applied only when cells=all (0 = no cap)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--save-oof", action="store_true")
    args = ap.parse_args()

    import anndata as ad
    t0 = time.time()
    h = ad.read_h5ad(args.h5ad)
    obs = h.obs.copy()
    obs_names = h.obs_names.astype(str).to_numpy()
    print("[load] {} cells x {} genes; donors={}; labels={}".format(
        h.shape[0], h.shape[1], obs[args.donor_col].nunique(), obs[args.label_col].nunique()), flush=True)

    classes = sorted(obs[args.label_col].astype(str).unique())
    c2i = {c: i for i, c in enumerate(classes)}
    K = len(classes)
    y_all = np.array([c2i[str(v)] for v in obs[args.label_col].values], dtype=np.int64)
    donors_all = obs[args.donor_col].astype(str).to_numpy()
    folds_all = obs[args.fold_col].astype(str).to_numpy()
    disease_map = {d: str(obs.loc[donors_all == d, args.disease_col].iloc[0]) for d in np.unique(donors_all)}

    with open(args.splits, "r") as f:
        splits = json.load(f)
    fold_keys = sorted(splits["folds"].keys())
    folds_filter = parse_folds(args.folds)
    if folds_filter is not None:
        fold_keys = [k for k in fold_keys if int(k.split("_")[-1]) in folds_filter]

    methods = [m.strip() for m in args.methods.split(",") if m.strip()]
    for m in methods:
        if m not in ("classical", "frozen"):
            raise SystemExit("Unknown method: {} (use classical/frozen)".format(m))
    if "frozen" in methods:
        if not args.embedding_npy or not os.path.exists(args.embedding_npy):
            raise SystemExit("--embedding-npy is required for method frozen")
        emb = np.load(args.embedding_npy, mmap_mode="r")
        if emb.shape[0] != h.shape[0]:
            raise SystemExit("embedding rows {} != cells {}".format(emb.shape[0], h.shape[0]))
        if not np.isfinite(emb).all():
            raise SystemExit("embedding contains NaN or Inf: {}".format(args.embedding_npy))
        # Auto-detect companion meta_*.csv (e.g. emb_geneformer.npy -> meta_geneformer.csv) for row alignment verification
        meta_path = args.embedding_meta
        if not meta_path:
            emb_p = Path(args.embedding_npy)
            if emb_p.stem.startswith("emb_"):
                cand_meta = emb_p.with_name("meta_" + emb_p.stem[4:] + ".csv")
                if cand_meta.exists():
                    meta_path = str(cand_meta)
        if meta_path:
            if not os.path.exists(meta_path):
                raise SystemExit("--embedding-meta not found: {}".format(meta_path))
            emeta = pd.read_csv(meta_path)
            if len(emeta) != h.shape[0]:
                raise SystemExit("embedding meta rows {} != cells {}".format(len(emeta), h.shape[0]))
            if args.donor_col in emeta.columns:
                assert (emeta[args.donor_col].astype(str).to_numpy() == donors_all).all(), \
                    "embedding meta donor_id row-order mismatch with h5ad"
            if args.label_col in emeta.columns:
                assert (emeta[args.label_col].astype(str).to_numpy() == obs[args.label_col].astype(str).to_numpy()).all(), \
                    "embedding meta label row-order mismatch with h5ad"
            if "fold" in emeta.columns:
                assert (emeta["fold"].astype(str).to_numpy() == folds_all).all(), \
                    "embedding meta fold row-order mismatch with h5ad"
            print("[emb-meta] verified 100% row-by-row alignment: {}".format(meta_path), flush=True)
        print("[emb] {} shape {}".format(args.embedding_npy, emb.shape), flush=True)
    else:
        emb = None

    n_list = parse_int_list(args.n_list)
    cells_list = parse_cells_list(args.cells_list)
    seeds = parse_int_list(args.seeds)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    folds_csv = out_dir / "metrics_folds.csv"
    pooled_csv = out_dir / "metrics_pooled.csv"
    meta = {
        "h5ad": args.h5ad, "splits": args.splits, "label_col": args.label_col,
        "classes": classes, "n_list": n_list, "cells_list": [str(x) for x in cells_list],
        "seeds": seeds, "folds": fold_keys, "methods": methods,
        "hvg": args.hvg, "pca": args.pca, "lr_c": args.lr_c,
        "max_cells_per_donor": args.max_cells_per_donor,
    }
    (out_dir / "run_meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")

    X = h.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    else:
        X = X.tocsr()

    dons_col = obs[args.donor_col].astype(str).to_numpy()
    lab_col = obs[args.label_col].astype(str).to_numpy()
    fold_col = obs[args.fold_col].astype(str).to_numpy()
    frame = pd.DataFrame({"__donor": dons_col, "__label": lab_col, "__fold": fold_col}, index=np.arange(len(obs)))

    # Pre-verify fixed test splits against splits JSON (donors, cell counts, and exact test_barcodes)
    for fk in fold_keys:
        f = splits["folds"][fk]
        test_donors = set(f["test_donors"])
        test_mask = fold_col == fk
        te_idx = np.where(test_mask)[0]
        assert set(np.unique(dons_col[te_idx])) == test_donors, "fold/test donor exact mismatch for " + fk
        if "test_cells" in f:
            assert len(te_idx) == int(f["test_cells"]), "fold/test_cells count mismatch for " + fk
        if "test_barcodes" in f:
            assert set(obs_names[te_idx]) == set(f["test_barcodes"]), "fold/test_barcodes exact mismatch for " + fk
    print("[splits] verified exact donor/cell/barcode alignment for folds: {}".format(fold_keys), flush=True)

    if args.dry_run:
        print("[dry-run] grid: methods={} n_list={} cells_list={} seeds={} folds={}".format(
            methods, n_list, cells_list, seeds, fold_keys), flush=True)
        return

    oof_dir = out_dir / "oof"
    if args.save_oof:
        oof_dir.mkdir(parents=True, exist_ok=True)

    folds_rows = []
    pooled_rows = []
    for seed in seeds:
        for n in n_list:
            # donor sample depends only on (seed, n, fold), shared across all cells-per-class levels
            donors_by_fold = {}
            for fi, fk in enumerate(fold_keys):
                train_donors_pool = sorted(set(splits["folds"][fk]["train_donors"]))
                rng_d = np.random.default_rng([int(seed), int(n), fi, 11])
                donors_by_fold[fk] = stratified_donor_sample(train_donors_pool, disease_map, n, rng_d)
            for ci, k in enumerate(cells_list):
                # per-fold data; accumulate predictions per method for pooled metrics
                pred_store = {m: {"idx": [], "y": [], "p": [], "proba": [], "d": []} for m in methods}
                n_train_cells_list = []
                for fi, fk in enumerate(fold_keys):
                    rng = np.random.default_rng([int(seed), int(n), ci, fi, 7])
                    f = splits["folds"][fk]
                    test_donors = set(f["test_donors"])
                    test_mask = fold_col == fk
                    # sanity: all test cells match fixed test donors exactly
                    assert set(np.unique(dons_col[test_mask])) == test_donors, "fold/test donor mismatch for " + fk

                    chosen = donors_by_fold[fk]
                    train_obs = frame[frame["__fold"] != fk]
                    train_obs = train_obs[train_obs["__donor"].isin(chosen)]
                    tr_idx = sample_cells(train_obs, k, rng)
                    if len(tr_idx) == 0:
                        raise SystemExit("empty training set for n={} k={} fold={}".format(n, k, fk))
                    if k == "all" and args.max_cells_per_donor and args.max_cells_per_donor > 0:
                        keep = []
                        for (d, lab), sub in train_obs.loc[tr_idx].groupby(["__donor", "__label"], sort=False):
                            arr = sub.index.to_numpy()
                            m = min(int(args.max_cells_per_donor), len(arr))
                            keep.append(rng.choice(arr, size=m, replace=False))
                        tr_idx = np.sort(np.concatenate(keep))
                    te_idx = np.where(test_mask)[0]
                    assert len(set(tr_idx) & set(te_idx)) == 0, "leakage: train/test overlap"

                    ytr = y_all[tr_idx]
                    yte = y_all[te_idx]
                    dte = dons_col[te_idx]
                    n_train_cells_list.append(len(tr_idx))
                    present_set = set(np.unique(ytr).tolist())
                    missing_names = [classes[i] for i in range(K) if i not in present_set]

                    for m in methods:
                        t1 = time.time()
                        if m == "classical":
                            pred, proba, _ = classical_fit_predict(
                                X[tr_idx], ytr, X[te_idx], n_classes=K,
                                n_hvg=args.hvg, n_pca=args.pca, C=args.lr_c, seed=seed)
                        else:
                            Etr = np.asarray(emb[tr_idx], dtype=np.float32)
                            Ete = np.asarray(emb[te_idx], dtype=np.float32)
                            pred, proba, _ = frozen_fit_predict(Etr, ytr, Ete, n_classes=K, C=args.lr_c)
                        assert proba.shape == (len(te_idx), K), "proba shape mismatch"
                        f1 = f1_score(yte, pred, average="macro", labels=np.arange(K), zero_division=0)
                        ba = aligned_balanced_accuracy(yte, pred, n_classes=K)
                        dmed = donor_median_f1(yte, pred, dte)
                        folds_rows.append({
                            "method": m, "n_donor": n, "cells_per_class": str(k), "seed": seed,
                            "fold": fk, "f1_macro": round(float(f1), 5), "ba": round(float(ba), 5),
                            "donor_median_f1": round(float(dmed), 5),
                            "n_train_cells": int(len(tr_idx)), "n_train_donors": int(len(chosen)),
                            "n_train_classes": int(len(present_set)),
                            "missing_train_classes": ";".join(missing_names),
                            "seconds": round(time.time() - t1, 1),
                        })
                        pred_store[m]["idx"].append(te_idx)
                        pred_store[m]["y"].append(yte)
                        pred_store[m]["p"].append(pred)
                        pred_store[m]["proba"].append(proba)
                        pred_store[m]["d"].append(dte)
                        pd.DataFrame(folds_rows).to_csv(folds_csv, index=False)

                for m in methods:
                    idx_all_p = np.concatenate(pred_store[m]["idx"])
                    y_all_p = np.concatenate(pred_store[m]["y"])
                    p_all = np.concatenate(pred_store[m]["p"])
                    proba_all = np.concatenate(pred_store[m]["proba"], axis=0)
                    d_all = np.concatenate(pred_store[m]["d"])
                    f1 = f1_score(y_all_p, p_all, average="macro", labels=np.arange(K), zero_division=0)
                    ba = aligned_balanced_accuracy(y_all_p, p_all, n_classes=K)
                    dmed = donor_median_f1(y_all_p, p_all, d_all)
                    pooled_rows.append({
                        "method": m, "n_donor": n, "cells_per_class": str(k), "seed": seed,
                        "f1_macro": round(float(f1), 5), "ba": round(float(ba), 5),
                        "donor_median_f1": round(float(dmed), 5),
                        "n_train_cells_mean": round(float(np.mean(n_train_cells_list)), 1),
                    })
                    pd.DataFrame(pooled_rows).to_csv(pooled_csv, index=False)
                    if args.save_oof:
                        oof_path = oof_dir / "oof_{}_n{}_k{}_s{}.npz".format(m, n, k, seed)
                        np.savez_compressed(
                            oof_path,
                            cell_indices=idx_all_p.astype(np.int32),
                            y_true=y_all_p.astype(np.int16),
                            y_pred=p_all.astype(np.int16),
                            y_proba=proba_all.astype(np.float32),
                            donors=d_all,
                            classes=np.array(classes, dtype=object),
                        )
                    print("[{}] n={} k={} seed={} | pooled F1={:.4f} BA={:.4f} donor-med={:.4f}".format(
                        m, n, k, seed, f1, ba, dmed), flush=True)
    print("[done] total {:.1f}s -> {}".format(time.time() - t0, out_dir), flush=True)


if __name__ == "__main__":
    main()
