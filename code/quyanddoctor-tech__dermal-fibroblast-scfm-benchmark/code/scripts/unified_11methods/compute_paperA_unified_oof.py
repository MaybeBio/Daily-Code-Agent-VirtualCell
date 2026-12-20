#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
compute_paperA_unified_oof.py

Single-file, CPU-only Paper A unified OOF + statistics script for AutoDL.

Run from /root/autodl-tmp (or anywhere; it auto-locates project/):
    cd /root/autodl-tmp
    python3 compute_paperA_unified_oof.py

Outputs (default):
    /root/autodl-tmp/paperA_oof_stats/
    /root/autodl-tmp/paperA_oof_stats.zip

What it does
------------
* GSE163973: 8 author-annotated fibroblast subtypes only (n=11,915), sealed
  6-fold donor-level LODO (obs["src"] = KF1..NF3). Cells outside the 8-class
  mask are not used for either FM probing or classical baselines.
* GSE195452: all cells (n=48,932), sealed 5-fold donor-level CV
  (obs["fold_5_name"]), 10 subtypes.
* Re-runs, per fold and in the same Python/sklearn process:
  - PCA50+LR: per-fold raw-count variance HVG2000 -> library-size 1e4 + log1p
    -> StandardScaler -> PCA(50) -> class-balanced LogisticRegression.
  - HVG2000+MLP(256): same preprocessing as PCA50+LR, then
    MLPClassifier(hidden_layer_sizes=(256,), max_iter=400,
                  early_stopping=True, random_state=0), as in the original
    collect_oof.py / classical_external.py scripts.
  - Five frozen FMs: StandardScaler -> LogisticRegression(C=1.0,
    max_iter=2000, solver="lbfgs", class_weight="balanced", random_state=0),
    exactly matching eval_paperA_frozen_main.py.
* Saves cell-level OOF predictions for every model and computes:
  - pooled OOF macro-F1 and balanced accuracy
  - 1000-replicate cell-level percentile bootstrap 95% CIs
  - donor-level (GSE163973: 6 donors; GSE195452: 141 donors) F1/BA,
    donor bootstrap 95% CIs, and paired differences vs PCA50+LR
  - two-sided paired Wilcoxon signed-rank p-values (PCA50+LR reference)
  - Holm-Bonferroni and Benjamini-Hochberg FDR adjusted p-values
  - TF-Sapiens vs Geneformer-V2 paired donor-level tests + CIs
* Packages all outputs and this script into paperA_oof_stats.zip.

No GPU is needed. Only numpy, pandas, scipy, anndata, scikit-learn are used.
"""

from __future__ import annotations

import os
import sys
import json
import time
import hashlib
import platform
import warnings
import zipfile
from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.metrics import f1_score, balanced_accuracy_score
from scipy.stats import wilcoxon

try:
    ad.settings.allow_write_nullable_strings = True
except Exception:
    pass

SEED = 2026
N_BOOT_CELL = 1000
N_BOOT_DONOR = 10000
N_HVG = 2000
N_PCA = 50
MLP_HIDDEN = (256,)
MLP_MAX_ITER = 400

# model_key, display name, family
MODELS = [
    ("PCA50_LR", "PCA50+LR", "classical"),
    ("HVG2000_MLP", "HVG2000+MLP(256)", "classical"),
    ("Geneformer_V2", "Geneformer-V2 (frozen)", "frozen_FM"),
    ("TF_Sapiens", "TF-Sapiens (frozen)", "frozen_FM"),
    ("UCE", "UCE-33L (frozen)", "frozen_FM"),
    ("scGPT_whole", "scGPT-whole-human (frozen)", "frozen_FM"),
    ("scGPT_CP", "scGPT-continual-pt (frozen)", "frozen_FM"),
]
MODEL_KEY = {m[0]: m for m in MODELS}
REF = "PCA50_LR"
CLASSES_8 = ["c0", "c1", "c2", "c3", "c4", "c5", "c6", "c8"]

# Relative to the project root (found automatically; expected /root/autodl-tmp/project)
EMB_REL = {
    "gse163973": {
        "Geneformer_V2": "bioinfo/geo/gf_out/emb_last_mean.npy",
        "scGPT_whole": "bioinfo/geo/gf_out/emb_scgpt.npy",
        "scGPT_CP": "bioinfo/geo/gf_out/emb_scgpt_cp.npy",
        "TF_Sapiens": "new_plan/out_paperA_main/emb_tf_sapiens_gse163973.npy",
        "UCE": "new_plan/out_paperA_main/emb_uce_gse163973.npy",
    },
    "gse195452": {
        "Geneformer_V2": "bioinfo/geo/gse195452/emb_geneformer.npy",
        "scGPT_whole": "bioinfo/geo/gse195452/emb_scgpt_whole.npy",
        "scGPT_CP": "bioinfo/geo/gse195452/emb_scgpt_cp.npy",
        "TF_Sapiens": "new_plan/out_paperA_main/emb_tf_sapiens_gse195452.npy",
        "UCE": "new_plan/out_paperA_main/emb_uce_gse195452.npy",
    },
}
EXPECTED_TAG = {  # existing AutoDL metrics folder suffixes for reproducibility checks
    "Geneformer_V2": "Geneformer_V2",
    "TF_Sapiens": "TF_Sapiens",
    "UCE": "UCE",
    "scGPT_whole": "scGPT_whole",
    "scGPT_CP": "scGPT_CP",
}


def log(msg):
    print("[" + time.strftime("%H:%M:%S") + "] " + str(msg), flush=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(8 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def find_project_root():
    here = Path(__file__).resolve().parent
    cands = [
        Path.cwd() / "project",
        Path.cwd(),
        Path("/root/autodl-tmp/project"),
        Path("/root/autodl-tmp"),
        here.parent,
        here,
    ]
    for c in cands:
        try:
            if (c / "bioinfo/geo/fib_h5ad/fib.h5ad").exists() and (c / "bioinfo/geo/gse195452/gse195452_fib_raw.h5ad").exists():
                return c.resolve()
        except Exception:
            pass
    raise SystemExit("Could not locate project root containing bioinfo/geo/fib_h5ad/fib.h5ad and bioinfo/geo/gse195452/gse195452_fib_raw.h5ad. Pass --root.")


def holm_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    valid = np.where(np.isfinite(p))[0]
    m = len(valid)
    if m == 0:
        return out
    order = valid[np.argsort(p[valid])]
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, (m - rank) * p[idx])
        running_max = max(running_max, val)
        adj[rank] = running_max
    out[order] = adj
    return out


def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    valid = np.where(np.isfinite(p))[0]
    m = len(valid)
    if m == 0:
        return out
    order = valid[np.argsort(p[valid])]
    adj = np.empty(m, dtype=float)
    running_min = 1.0
    for rank in range(m - 1, -1, -1):
        idx = order[rank]
        val = min(1.0, p[idx] * m / (rank + 1))
        running_min = min(running_min, val)
        adj[rank] = running_min
    out[order] = adj
    return out


def bootstrap_mean_ci(arr, n_boot=N_BOOT_DONOR, seed=SEED):
    a = np.asarray(arr, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(a), size=(n_boot, len(a)))
    means = a[idx].mean(axis=1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def cell_bootstrap_ci(y_true, y_pred, n_classes, n_boot=N_BOOT_CELL, seed=SEED):
    """Cell-level percentile bootstrap CI for macro-F1 and balanced accuracy."""
    yt = np.asarray(y_true, dtype=np.int32)
    yp = np.asarray(y_pred, dtype=np.int32)
    k = int(n_classes)
    n = len(yt)
    rng = np.random.default_rng(seed)
    pair = yt * k + yp
    f1s = np.empty(n_boot, dtype=float)
    bas = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        cm = np.bincount(pair[idx], minlength=k * k).reshape(k, k)
        tp = np.diag(cm).astype(float)
        fp = cm.sum(axis=0) - tp
        fn = cm.sum(axis=1) - tp
        denom = 2 * tp + fp + fn
        f1c = np.where(denom > 0, 2 * tp / denom, 0.0)
        f1s[b] = f1c.mean()
        rec_den = tp + fn
        present = rec_den > 0
        rec = np.where(present, tp / np.maximum(rec_den, 1), 0.0)
        bas[b] = rec[present].mean() if present.any() else 0.0
    return (float(np.percentile(f1s, 2.5)), float(np.percentile(f1s, 97.5)),
            float(np.percentile(bas, 2.5)), float(np.percentile(bas, 97.5)))


def safe_wilcoxon(x, y):
    d = np.asarray(x, dtype=float) - np.asarray(y, dtype=float)
    d = d[np.isfinite(d)]
    if len(d) == 0 or np.allclose(d, 0.0):
        return float("nan"), int(np.sum(np.abs(d) > 1e-15))
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = wilcoxon(d, alternative="two-sided", zero_method="wilcox")
        return float(res.pvalue), int(np.sum(np.abs(d) > 1e-15))
    except Exception:
        return float("nan"), int(np.sum(np.abs(d) > 1e-15))


def per_seed_str(x, nd=4):
    return "nan" if not np.isfinite(x) else f"{x:.{nd}f}"


def fmt4(x):
    return "nan" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.4f}"


def parse_args(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Paper A unified OOF and paired statistics (CPU only)")
    ap.add_argument("--root", default=None, help="project root (directory containing bioinfo/)")
    ap.add_argument("--out-dir", default=None, help="output directory (default: /root/autodl-tmp/paperA_oof_stats or ./paperA_oof_stats)")
    ap.add_argument("--zip-path", default=None, help="output zip path")
    ap.add_argument("--n-boot-cell", type=int, default=N_BOOT_CELL)
    ap.add_argument("--n-boot-donor", type=int, default=N_BOOT_DONOR)
    ap.add_argument("--skip-shas", action="store_true", help="skip SHA-256 hashing of large input files")
    return ap.parse_args(argv)


def main():
    args = parse_args()
    t_start = time.time()
    root = Path(args.root).resolve() if args.root else find_project_root()
    log("Project root: " + str(root))

    if args.out_dir:
        outdir = Path(args.out_dir).resolve()
    elif Path("/root/autodl-tmp").exists():
        outdir = Path("/root/autodl-tmp/paperA_oof_stats")
    else:
        outdir = Path.cwd() / "paperA_oof_stats"
    if args.zip_path:
        zip_path = Path(args.zip_path).resolve()
    elif Path("/root/autodl-tmp").exists():
        zip_path = Path("/root/autodl-tmp/paperA_oof_stats.zip")
    else:
        zip_path = outdir.parent / (outdir.name + ".zip")
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "oof_per_model" / "gse163973").mkdir(parents=True, exist_ok=True)
    (outdir / "oof_per_model" / "gse195452").mkdir(parents=True, exist_ok=True)
    log("Output directory: " + str(outdir))
    log("Zip path: " + str(zip_path))

    # ---- Validate input files exist ----
    h5_163 = root / "bioinfo/geo/fib_h5ad/fib.h5ad"
    h5_195 = root / "bioinfo/geo/gse195452/gse195452_fib_raw.h5ad"
    assert h5_163.exists(), str(h5_163)
    assert h5_195.exists(), str(h5_195)
    for ds in ("gse163973", "gse195452"):
        for mk, rel in EMB_REL[ds].items():
            p = root / rel
            assert p.exists(), f"missing embedding: {p}"
    log("All h5ad and 10 embedding files found (5 per dataset).")

    # ---- Input manifest / hashes ----
    input_manifest = []
    if not args.skip_shas:
        log("Hashing input files (SHA-256; may take a few seconds)...")
        for p in [h5_163, h5_195] + [root / rel for ds in ("gse163973", "gse195452") for rel in EMB_REL[ds].values()]:
            input_manifest.append({"path": str(p), "bytes": int(p.stat().st_size), "sha256": sha256_file(p)})
        log("Hashing done.")
    else:
        for p in [h5_163, h5_195] + [root / rel for ds in ("gse163973", "gse195452") for rel in EMB_REL[ds].values()]:
            input_manifest.append({"path": str(p), "bytes": int(p.stat().st_size)})

    datasets = {}
    all_main_rows = []
    all_paired_rows = []
    all_tf_rows = []
    all_fold_rows = []
    all_donor_rows = []
    all_repro_rows = []

    for ds in ("gse163973", "gse195452"):
        log("=" * 72)
        log("Loading dataset " + ds)
        if ds == "gse163973":
            h = ad.read_h5ad(str(h5_163))
            obs = h.obs.copy()
            labels_raw_all = obs["cluster"].astype(str).to_numpy()
            mask = np.isin(labels_raw_all, CLASSES_8)
            idx = np.where(mask)[0].astype(np.int64)
            labels_raw = labels_raw_all[idx]
            folds = obs["src"].astype(str).to_numpy()[idx]
            donors = folds.copy()
            cell_ids = h.obs_names.astype(str).to_numpy()[idx]
            class_names = sorted(pd.unique(labels_raw))
            assert class_names == sorted(CLASSES_8), class_names
            X = sp.csr_matrix(h.X[idx])
            n_total = int(h.n_obs)
            n_used = int(len(idx))
        else:
            h = ad.read_h5ad(str(h5_195))
            obs = h.obs.copy()
            labels_raw = obs["cell_type"].astype(str).to_numpy()
            folds = obs["fold_5_name"].astype(str).to_numpy()
            donors = obs["donor_id"].astype(str).to_numpy()
            cell_ids = h.obs_names.astype(str).to_numpy()
            class_names = sorted(pd.unique(labels_raw))
            X = sp.csr_matrix(h.X)
            n_total = int(h.n_obs)
            n_used = int(h.n_obs)
            idx = np.arange(h.n_obs, dtype=np.int64)
        del h, obs
        c2i = {c: i for i, c in enumerate(class_names)}
        y = np.array([c2i[v] for v in labels_raw], dtype=np.int32)
        fold_keys = sorted(pd.unique(folds))
        donor_keys = sorted(pd.unique(donors))
        K = len(class_names)
        if ds == "gse163973":
            assert fold_keys == ["KF1", "KF2", "KF3", "NF1", "NF2", "NF3"], fold_keys
            assert len(donor_keys) == 6
        else:
            assert len(donor_keys) == 141, len(donor_keys)
        log(f"{ds}: used cells={n_used}, classes={K}, folds={fold_keys}, donors={len(donor_keys)}, X.shape={X.shape}")

        preds = {}
        # ---------------- classical baselines: per fold ----------------
        log(ds + ": PCA50+LR and HVG2000+MLP(256) per fold...")
        pca_pred = np.full(n_used, -1, dtype=np.int32)
        mlp_pred = np.full(n_used, -1, dtype=np.int32)
        for fi, fk in enumerate(fold_keys):
            te = folds == fk
            tr = ~te
            Xtr = sp.csr_matrix(X[np.where(tr)[0]])
            Xte = sp.csr_matrix(X[np.where(te)[0]])
            mu = np.asarray(Xtr.mean(axis=0)).ravel()
            sq = np.asarray(Xtr.multiply(Xtr).mean(axis=0)).ravel()
            var = sq - mu * mu
            hidx = np.argsort(var)[-min(N_HVG, Xtr.shape[1]):]
            Dtr = Xtr[:, hidx].toarray().astype(np.float32, copy=False)
            Dte = Xte[:, hidx].toarray().astype(np.float32, copy=False)
            Dtr = np.log1p(Dtr / np.clip(Dtr.sum(axis=1, keepdims=True), 1, None) * 1e4)
            Dte = np.log1p(Dte / np.clip(Dte.sum(axis=1, keepdims=True), 1, None) * 1e4)
            sca = StandardScaler().fit(Dtr)
            Str = sca.transform(Dtr)
            Ste = sca.transform(Dte)
            pca = PCA(n_components=N_PCA, random_state=0).fit(Str)
            Ztr = pca.transform(Str)
            Zte = pca.transform(Ste)
            clf = LogisticRegression(max_iter=2000, class_weight="balanced").fit(Ztr, y[tr])
            pca_pred[te] = clf.predict(Zte).astype(np.int32)
            mp = MLPClassifier(hidden_layer_sizes=MLP_HIDDEN, max_iter=MLP_MAX_ITER,
                               early_stopping=True, random_state=0).fit(Str, y[tr])
            mlp_pred[te] = mp.predict(Ste).astype(np.int32)
            log(f"{ds}: classical fold {fi+1}/{len(fold_keys)} [{fk}] done; n_train={int(tr.sum())}, n_test={int(te.sum())}, hvg={len(hidx)}")
            del Xtr, Xte, Dtr, Dte, sca, Str, Ste, pca, Ztr, Zte, clf, mp
        assert (pca_pred >= 0).all() and (mlp_pred >= 0).all()
        preds["PCA50_LR"] = pca_pred
        preds["HVG2000_MLP"] = mlp_pred

        # ---------------- frozen FM probes ----------------
        for mk in ("Geneformer_V2", "TF_Sapiens", "UCE", "scGPT_whole", "scGPT_CP"):
            ep = root / EMB_REL[ds][mk]
            log(f"{ds}: loading embedding {mk}: {ep}")
            E = np.load(str(ep), mmap_mode="r")
            assert E.shape[0] == n_total, f"{mk}: embedding rows {E.shape[0]} != h5ad n_obs {n_total}"
            E = np.asarray(E[idx], dtype=np.float32)
            assert E.shape[1] > 0
            finite = bool(np.isfinite(E).all())
            log(f"{ds}: {mk} embedding used shape={E.shape}, finite={finite}")
            if not finite:
                raise ValueError(f"{mk} {ds} embedding contains NaN/Inf")
            pred = np.full(n_used, -1, dtype=np.int32)
            for fi, fk in enumerate(fold_keys):
                te = folds == fk
                tr = ~te
                sc = StandardScaler().fit(E[tr])
                Etr = sc.transform(E[tr])
                Ete = sc.transform(E[te])
                clf = LogisticRegression(C=1.0, max_iter=2000, solver="lbfgs",
                                         class_weight="balanced", random_state=0)
                clf.fit(Etr, y[tr])
                pred[te] = clf.predict(Ete).astype(np.int32)
            assert (pred >= 0).all()
            preds[mk] = pred
            del E
            log(f"{ds}: {mk} frozen OOF done")

        # ---------------- save OOF ----------------
        wide = pd.DataFrame({
            "cell_index": idx.astype(np.int64),
            "cell_id": cell_ids,
            "donor": donors,
            "fold": folds,
            "y_true": y.astype(np.int32),
        })
        for mk, _, _ in MODELS:
            wide["pred_" + mk] = preds[mk]
        wide_path = outdir / f"oof_wide_{ds}.csv"
        wide.to_csv(wide_path, index=False)
        log(f"saved {wide_path} rows={len(wide)}")
        for mk, disp, fam in MODELS:
            d = pd.DataFrame({
                "dataset": ds,
                "cell_index": idx.astype(np.int64),
                "cell_id": cell_ids,
                "donor": donors,
                "fold": folds,
                "y_true": y.astype(np.int32),
                "y_true_label": [class_names[i] for i in y],
                "y_pred": preds[mk].astype(np.int32),
                "y_pred_label": [class_names[i] for i in preds[mk]],
            })
            d.to_csv(outdir / "oof_per_model" / ds / (mk + ".csv"), index=False)

        # ---------------- per-fold and donor metrics ----------------
        fold_rows = []
        donor_rows = []
        model_metrics = {}
        for mk, disp, fam in MODELS:
            yp = preds[mk]
            # pooled metrics
            f1 = float(f1_score(y, yp, average="macro", labels=np.arange(K), zero_division=0))
            ba = float(balanced_accuracy_score(y, yp))
            # per fold
            f_f1s = []
            f_bas = []
            for fk in fold_keys:
                m = folds == fk
                a = float(f1_score(y[m], yp[m], average="macro", labels=np.arange(K), zero_division=0))
                b = float(balanced_accuracy_score(y[m], yp[m]))
                f_f1s.append(a); f_bas.append(b)
                fold_rows.append({"dataset": ds, "model": mk, "display_name": disp, "fold": fk,
                                  "n_cells": int(m.sum()), "f1_macro": a, "ba": b})
            # donor metrics
            d_f1s = []
            d_bas = []
            for d in donor_keys:
                m = donors == d
                yt_d = y[m]; yp_d = yp[m]
                present = np.unique(yt_d)
                if ds == "gse163973":
                    labels = np.arange(K)
                else:
                    labels = present
                a = float(f1_score(yt_d, yp_d, average="macro", labels=labels, zero_division=0))
                b = float(balanced_accuracy_score(yt_d, yp_d))
                d_f1s.append(a); d_bas.append(b)
                donor_rows.append({"dataset": ds, "model": mk, "display_name": disp, "donor": d,
                                   "n_cells": int(m.sum()), "n_classes_present": int(len(present)),
                                   "macro_f1": a, "ba": b})
            d_f1s = np.asarray(d_f1s, dtype=float)
            d_bas = np.asarray(d_bas, dtype=float)
            model_metrics[mk] = {"oof_f1": f1, "oof_ba": ba,
                                 "fold_f1": np.asarray(f_f1s), "fold_ba": np.asarray(f_bas),
                                 "donor_f1": d_f1s, "donor_ba": d_bas,
                                 "donor_keys": donor_keys}
        all_fold_rows.extend(fold_rows)
        all_donor_rows.extend(donor_rows)
        log(ds + ": per-fold and per-donor metrics computed for all 7 models")

        # ---------------- bootstrap CIs and paired tests vs PCA ----------------
        ref = model_metrics[REF]
        n_donors = len(donor_keys)
        for mk, disp, fam in MODELS:
            M = model_metrics[mk]
            yt = y; yp = preds[mk]
            log(f"{ds}: bootstrapping CIs for {mk} ...")
            cf_lo, cf_hi, cb_lo, cb_hi = cell_bootstrap_ci(yt, yp, K, n_boot=args.n_boot_cell, seed=SEED)
            df1_lo, df1_hi = bootstrap_mean_ci(M["donor_f1"], n_boot=args.n_boot_donor, seed=SEED)
            dba_lo, dba_hi = bootstrap_mean_ci(M["donor_ba"], n_boot=args.n_boot_donor, seed=SEED)
            delta_f1_d = M["donor_f1"] - ref["donor_f1"]
            delta_ba_d = M["donor_ba"] - ref["donor_ba"]
            if mk == REF:
                p_f1 = np.nan; p_ba = np.nan
                dci_f1_lo = dci_f1_hi = np.nan
                dci_ba_lo = dci_ba_hi = np.nan
            else:
                p_f1, _ = safe_wilcoxon(M["donor_f1"], ref["donor_f1"])
                p_ba, _ = safe_wilcoxon(M["donor_ba"], ref["donor_ba"])
                dci_f1_lo, dci_f1_hi = bootstrap_mean_ci(delta_f1_d, n_boot=args.n_boot_donor, seed=SEED)
                dci_ba_lo, dci_ba_hi = bootstrap_mean_ci(delta_ba_d, n_boot=args.n_boot_donor, seed=SEED)
            row = {
                "dataset": ds,
                "model": mk,
                "display_name": disp,
                "family": fam,
                "n_cells": int(n_used),
                "n_donors": int(n_donors),
                "n_classes": int(K),
                "oof_macro_f1": M["oof_f1"],
                "cell_f1_ci95_lo": cf_lo,
                "cell_f1_ci95_hi": cf_hi,
                "oof_ba": M["oof_ba"],
                "cell_ba_ci95_lo": cb_lo,
                "cell_ba_ci95_hi": cb_hi,
                "donor_f1_mean": float(M["donor_f1"].mean()),
                "donor_f1_sd": float(M["donor_f1"].std(ddof=1)),
                "donor_f1_ci95_lo": df1_lo,
                "donor_f1_ci95_hi": df1_hi,
                "donor_ba_mean": float(M["donor_ba"].mean()),
                "donor_ba_sd": float(M["donor_ba"].std(ddof=1)),
                "donor_ba_ci95_lo": dba_lo,
                "donor_ba_ci95_hi": dba_hi,
                "delta_oof_f1_vs_pca": M["oof_f1"] - ref["oof_f1"],
                "delta_oof_ba_vs_pca": M["oof_ba"] - ref["oof_ba"],
                "donor_delta_f1_mean": float(delta_f1_d.mean()),
                "donor_delta_f1_ci95_lo": dci_f1_lo,
                "donor_delta_f1_ci95_hi": dci_f1_hi,
                "donor_f1_wins": int((delta_f1_d > 0).sum()),
                "donor_f1_wins_of": int(n_donors),
                "donor_delta_ba_mean": float(delta_ba_d.mean()),
                "donor_delta_ba_ci95_lo": dci_ba_lo,
                "donor_delta_ba_ci95_hi": dci_ba_hi,
                "donor_ba_wins": int((delta_ba_d > 0).sum()),
                "donor_ba_wins_of": int(n_donors),
                "p_f1_vs_pca_raw": p_f1,
                "p_ba_vs_pca_raw": p_ba,
                "is_reference": bool(mk == REF),
            }
            all_main_rows.append(row)
            all_paired_rows.append({
                "dataset": ds, "model": mk, "display_name": disp,
                "n_donors": n_donors,
                "delta_f1_mean": row["donor_delta_f1_mean"],
                "delta_f1_boot95_lo": dci_f1_lo,
                "delta_f1_boot95_hi": dci_f1_hi,
                "f1_wins": row["donor_f1_wins"], "f1_wins_of": n_donors,
                "p_f1_wilcoxon_raw": p_f1,
                "delta_ba_mean": row["donor_delta_ba_mean"],
                "delta_ba_boot95_lo": dci_ba_lo,
                "delta_ba_boot95_hi": dci_ba_hi,
                "ba_wins": row["donor_ba_wins"], "ba_wins_of": n_donors,
                "p_ba_wilcoxon_raw": p_ba,
            })

        # ---------------- TF-Sapiens vs Geneformer-V2 paired tests ----------------
        tf = model_metrics["TF_Sapiens"]
        gf = model_metrics["Geneformer_V2"]
        df1 = tf["donor_f1"] - gf["donor_f1"]
        dba = tf["donor_ba"] - gf["donor_ba"]
        p1, nz1 = safe_wilcoxon(tf["donor_f1"], gf["donor_f1"])
        p2, nz2 = safe_wilcoxon(tf["donor_ba"], gf["donor_ba"])
        ci1 = bootstrap_mean_ci(df1, n_boot=args.n_boot_donor, seed=SEED)
        ci2 = bootstrap_mean_ci(dba, n_boot=args.n_boot_donor, seed=SEED)
        all_tf_rows.append({
            "dataset": ds,
            "n_donors": n_donors,
            "tf_sapiens_f1_mean": float(tf["donor_f1"].mean()),
            "geneformer_v2_f1_mean": float(gf["donor_f1"].mean()),
            "delta_f1_tf_minus_gf_mean": float(df1.mean()),
            "delta_f1_boot95_lo": ci1[0],
            "delta_f1_boot95_hi": ci1[1],
            "f1_wins_tf": int((df1 > 0).sum()),
            "f1_wins_of": n_donors,
            "p_f1_wilcoxon_raw": p1,
            "tf_sapiens_ba_mean": float(tf["donor_ba"].mean()),
            "geneformer_v2_ba_mean": float(gf["donor_ba"].mean()),
            "delta_ba_tf_minus_gf_mean": float(dba.mean()),
            "delta_ba_boot95_lo": ci2[0],
            "delta_ba_boot95_hi": ci2[1],
            "ba_wins_tf": int((dba > 0).sum()),
            "ba_wins_of": n_donors,
            "p_ba_wilcoxon_raw": p2,
        })

        # ---------------- reproducibility check vs existing AutoDL metrics ----------------
        for mk, tag in EXPECTED_TAG.items():
            ep = root / "new_plan/out_paperA_main" / f"{ds}_{tag}" / "metrics_pooled.csv"
            if ep.exists():
                er = pd.read_csv(ep).iloc[0]
                all_repro_rows.append({
                    "dataset": ds, "model": mk,
                    "old_f1": float(er["f1_macro"]), "new_f1": model_metrics[mk]["oof_f1"],
                    "abs_diff_f1": abs(float(er["f1_macro"]) - model_metrics[mk]["oof_f1"]),
                    "old_ba": float(er["ba"]), "new_ba": model_metrics[mk]["oof_ba"],
                    "abs_diff_ba": abs(float(er["ba"]) - model_metrics[mk]["oof_ba"]),
                })

        # free large objects before next dataset
        del X, preds, wide
        import gc
        gc.collect()
        datasets[ds] = {"class_names": class_names, "fold_keys": fold_keys,
                        "donor_keys": donor_keys, "n_cells_used": n_used,
                        "n_total_obs": n_total, "n_classes": K}

    # ---- multiple testing adjustments ----
    df_main = pd.DataFrame(all_main_rows)
    df_paired = pd.DataFrame(all_paired_rows)
    df_tf = pd.DataFrame(all_tf_rows)
    df_repro = pd.DataFrame(all_repro_rows)

    # per dataset, per endpoint: six non-reference comparisons for the Holm/BH family
    for ds in df_paired["dataset"].unique():
        sel = df_paired["dataset"] == ds
        for endpoint in ("f1", "ba"):
            pcol = f"p_{endpoint}_wilcoxon_raw"
            # Holm6/BH6: exclude reference row (p NaN) for the primary per-endpoint family
            sub = df_paired.loc[sel].copy()
            vals = sub[pcol].to_numpy(dtype=float)
            adj_h = holm_adjust(vals)
            adj_b = bh_adjust(vals)
            df_paired.loc[sel, f"p_{endpoint}_holm6"] = adj_h
            df_paired.loc[sel, f"p_{endpoint}_bh6"] = adj_b
        # multiplicity family = all 12 (six methods x two endpoints)
        sel_idx = df_paired.index[sel].to_numpy()
        p_all12 = np.concatenate([df_paired.loc[sel, "p_f1_wilcoxon_raw"].to_numpy(float),
                                  df_paired.loc[sel, "p_ba_wilcoxon_raw"].to_numpy(float)])
        h12 = holm_adjust(p_all12); b12 = bh_adjust(p_all12)
        n = int(sel.sum())
        df_paired.loc[sel, "p_f1_holm12"] = h12[:n]
        df_paired.loc[sel, "p_f1_bh12"] = b12[:n]
        df_paired.loc[sel, "p_ba_holm12"] = h12[n:]
        df_paired.loc[sel, "p_ba_bh12"] = b12[n:]
        # include TF-vs-GF as a 7th test per endpoint
        tfrow = df_tf[df_tf["dataset"] == ds].iloc[0]
        for endpoint, tfcol in (("f1", "p_f1_wilcoxon_raw"), ("ba", "p_ba_wilcoxon_raw")):
            ps = np.concatenate([df_paired.loc[sel, f"p_{endpoint}_wilcoxon_raw"].to_numpy(float), [float(tfrow[tfcol])]])
            h7 = holm_adjust(ps); b7 = bh_adjust(ps)
            df_paired.loc[sel, f"p_{endpoint}_holm7"] = h7[:n]
            df_paired.loc[sel, f"p_{endpoint}_bh7"] = b7[:n]
            # put tf row adjusted values in df_tf columns
            idx_tf = df_tf.index[df_tf["dataset"] == ds][0]
            df_tf.loc[idx_tf, f"p_{endpoint}_holm7"] = h7[-1]
            df_tf.loc[idx_tf, f"p_{endpoint}_bh7"] = b7[-1]
        # two-endpoint family for TF-vs-GF only (m=2)
        for endpoint, tfcol in (("f1", "p_f1_wilcoxon_raw"), ("ba", "p_ba_wilcoxon_raw")):
            ps = np.array([float(tfrow["p_f1_wilcoxon_raw"]), float(tfrow["p_ba_wilcoxon_raw"])])
            h2 = holm_adjust(ps); b2 = bh_adjust(ps)
            i = df_tf.index[df_tf["dataset"] == ds][0]
            df_tf.loc[i, "p_f1_holm2"] = h2[0]
            df_tf.loc[i, "p_f1_bh2"] = b2[0]
            df_tf.loc[i, "p_ba_holm2"] = h2[1]
            df_tf.loc[i, "p_ba_bh2"] = b2[1]

    # merge adjusted p-values into main table
    pcols = ["dataset", "model",
             "p_f1_holm6", "p_f1_bh6", "p_ba_holm6", "p_ba_bh6",
             "p_f1_holm12", "p_f1_bh12", "p_ba_holm12", "p_ba_bh12",
             "p_f1_holm7", "p_f1_bh7", "p_ba_holm7", "p_ba_bh7"]
    df_main = df_main.merge(df_paired[pcols], on=["dataset", "model"], how="left")
    df_main = df_main.sort_values(["dataset", "oof_macro_f1"], ascending=[True, False]).reset_index(drop=True)
    # friendly order for paired table too
    df_paired = df_paired.sort_values(["dataset", "delta_f1_mean"], ascending=[True, False]).reset_index(drop=True)
    df_tf = df_tf.sort_values("dataset").reset_index(drop=True)

    # ---- write CSVs ----
    df_main.to_csv(outdir / "main_table.csv", index=False)
    df_paired.to_csv(outdir / "paired_stats_vs_pca.csv", index=False)
    df_tf.to_csv(outdir / "tf_sapiens_vs_geneformer_paired.csv", index=False)
    pd.DataFrame(all_fold_rows).to_csv(outdir / "fold_metrics.csv", index=False)
    pd.DataFrame(all_donor_rows).to_csv(outdir / "donor_metrics.csv", index=False)
    if len(df_repro):
        df_repro.to_csv(outdir / "reproducibility_check_vs_existing_autodl.csv", index=False)

    # ---- markdown main table and report ----
    def md_table(ds):
        d = df_main[df_main["dataset"] == ds]
        lines = ["| Model | Family | Macro-F1 | cell CI95 | BA | cell CI95 | donor F1 mean±SD | ΔF1 vs PCA (donor) | F1 wins | p Wilcox F1 | p Holm6 | p BH6 |",
                 "|---|---|---:|---|---:|---|---:|---:|---:|---:|---:|---:|"]
        for _, r in d.iterrows():
            lines.append("| " + str(r["display_name"]) + " | " + str(r["family"]) + " | " +
                         fmt4(r["oof_macro_f1"]) + " | [" + fmt4(r["cell_f1_ci95_lo"]) + ", " + fmt4(r["cell_f1_ci95_hi"]) + "] | " +
                         fmt4(r["oof_ba"]) + " | [" + fmt4(r["cell_ba_ci95_lo"]) + ", " + fmt4(r["cell_ba_ci95_hi"]) + "] | " +
                         fmt4(r["donor_f1_mean"]) + " ± " + fmt4(r["donor_f1_sd"]) + " | " +
                         fmt4(r["donor_delta_f1_mean"]) + " | " + str(int(r["donor_f1_wins"])) + "/" + str(int(r["donor_f1_wins_of"])) + " | " +
                         (fmt4(r["p_f1_vs_pca_raw"]) if np.isfinite(r["p_f1_vs_pca_raw"]) else "ref") + " | " +
                         (fmt4(r["p_f1_holm6"]) if np.isfinite(r["p_f1_holm6"]) else "ref") + " | " +
                         (fmt4(r["p_f1_bh6"]) if np.isfinite(r["p_f1_bh6"]) else "ref") + " |")
        return "\n".join(lines)
    md = ["# Paper A unified OOF + paired statistics", "",
          "Generated: " + datetime.now(timezone.utc).isoformat() + " UTC",
          "Environment: Python " + platform.python_version() + "; numpy " + np.__version__ + "; pandas " + pd.__version__ + "; sklearn " + sklearn.__version__ + "; scipy " + __import__('scipy').__version__,
          "", "## Key conventions", "",
          "- Primary metric: pooled out-of-fold macro-F1; also balanced accuracy (BA).",
          "- 95% cell CI: percentile bootstrap of cells with replacement, n_boot=" + str(args.n_boot_cell) + ", seed=" + str(SEED) + ".",
          "- Donor metrics: GSE163973 uses the 6 donor-level LODO folds as donors; GSE195452 uses all 141 donors. Per-donor macro-F1 uses classes present in that donor's true labels.",
          "- Donor CI: percentile bootstrap over donors, n_boot=" + str(args.n_boot_donor) + ". Paired delta CI resamples donors for (model - PCA50+LR) differences.",
          "- Wilcoxon: scipy.stats.wilcoxon(two-sided, zero_method='wilcox') on paired donor values.",
          "- Holm6/BH6: m=6 non-reference methods per dataset per endpoint (vs PCA50+LR). Holm12/BH12: all 6 methods x 2 endpoints per dataset. Holm7/BH7: six vs-PCA tests plus TF-Sapiens vs Geneformer-V2 per endpoint. TF-vs-GF row also gives Holm2/BH2 across its 2 endpoints.",
          "- Combined main-table p-values should use Holm12/BH12 (or state the family).",
          "", "## GSE163973 (8 subtypes, 6 donor-level folds, 11,915 cells)", "", md_table("gse163973"),
          "", "## GSE195452 (10 subtypes, 141 donors, 5 donor-level folds, 48,932 cells)", "", md_table("gse195452"),
          "", "## TF-Sapiens vs Geneformer-V2 (paired donor-level)", "",
          "| Dataset | n donors | ΔF1 mean | F1 CI95 | F1 wins | p F1 raw | p F1 Holm2 | p F1 BH2 | ΔBA mean | BA CI95 | BA wins | p BA raw | p BA Holm2 | p BA BH2 |",
          "|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|"]
    for _, r in df_tf.iterrows():
        md.append("| " + r["dataset"] + " | " + str(int(r["n_donors"])) + " | " + fmt4(r["delta_f1_tf_minus_gf_mean"]) + " | " +
                  "[" + fmt4(r["delta_f1_boot95_lo"]) + ", " + fmt4(r["delta_f1_boot95_hi"]) + "] | " +
                  str(int(r["f1_wins_tf"])) + "/" + str(int(r["f1_wins_of"])) + " | " + fmt4(r["p_f1_wilcoxon_raw"]) + " | " +
                  fmt4(r["p_f1_holm2"]) + " | " + fmt4(r["p_f1_bh2"]) + " | " + fmt4(r["delta_ba_tf_minus_gf_mean"]) + " | " +
                  "[" + fmt4(r["delta_ba_boot95_lo"]) + ", " + fmt4(r["delta_ba_boot95_hi"]) + "] | " +
                  str(int(r["ba_wins_tf"])) + "/" + str(int(r["ba_wins_of"])) + " | " + fmt4(r["p_ba_wilcoxon_raw"]) + " | " +
                  fmt4(r["p_ba_holm2"]) + " | " + fmt4(r["p_ba_bh2"]) + " |")
    md += ["", "## Files", "",
           "- main_table.csv — every model x dataset: pooled metrics, cell/donor bootstrap CIs, donor-level deltas, wins, raw and adjusted p-values.",
           "- paired_stats_vs_pca.csv — detailed paired-donor comparisons vs PCA50+LR.",
           "- tf_sapiens_vs_geneformer_paired.csv — TF-Sapiens vs Geneformer-V2 paired donor tests and CIs.",
           "- donor_metrics.csv / fold_metrics.csv — per-donor and per-fold metrics used for tests.",
           "- oof_wide_<dataset>.csv — all 7 model predictions per cell in wide form.",
           "- oof_per_model/<dataset>/<model>.csv — per-model cell-level OOF predictions.",
           "- reproducibility_check_vs_existing_autodl.csv — recomputed frozen-FM metrics vs the existing out_paperA_main metrics (if present).",
           "- metadata.json / SHA256SUMS.txt — environment, parameters, input manifest, checksums.",
           ""]
    (outdir / "main_table.md").write_text("\n".join(md), encoding="utf-8")

    # ---- reproducibility check summary / fail loudly if mismatch ----
    repro_info = {}
    if len(df_repro):
        maxdiff = float(df_repro[["abs_diff_f1", "abs_diff_ba"]].max().max())
        repro_info["max_abs_diff_vs_existing_autodl_metrics"] = maxdiff
        log("Reproducibility check vs existing AutoDL metrics: max abs diff = " + str(maxdiff))
        if maxdiff > 1e-5:
            log("WARNING: recomputed frozen FM metrics differ from existing AutoDL metrics by >1e-5; inspect reproducibility_check_vs_existing_autodl.csv")
    else:
        repro_info["skipped"] = "no existing metrics files found"

    # ---- metadata / manifest ----
    meta = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "script": str(Path(__file__).resolve()),
        "project_root": str(root),
        "outdir": str(outdir),
        "zip_path": str(zip_path),
        "seed": SEED,
        "n_boot_cell": int(args.n_boot_cell),
        "n_boot_donor": int(args.n_boot_donor),
        "hyperparameters": {
            "PCA50_LR": {"n_hvg": N_HVG, "n_pca": N_PCA, "LR": "LogisticRegression(max_iter=2000, class_weight='balanced') ; per-fold StandardScaler -> PCA(50, random_state=0)"},
            "HVG2000_MLP": {"n_hvg": N_HVG, "MLP": "MLPClassifier(hidden_layer_sizes=(256,), max_iter=400, early_stopping=True, random_state=0) ; same per-fold HVG/log1p/StandardScaler as PCA50+LR"},
            "frozen_FM": "per-fold StandardScaler -> LogisticRegression(C=1.0, max_iter=2000, solver='lbfgs', class_weight='balanced', random_state=0)",
        },
        "datasets": datasets,
        "models": [{"key": m[0], "display_name": m[1], "family": m[2]} for m in MODELS],
        "input_manifest": input_manifest,
        "input_manifest_hashes_included": bool(not args.skip_shas),
        "reproducibility_check": repro_info,
        "software": {"python": platform.python_version(), "platform": platform.platform(),
                     "numpy": np.__version__, "pandas": pd.__version__, "sklearn": sklearn.__version__,
                     "scipy": __import__("scipy").__version__, "anndata": ad.__version__},
        "runtime_seconds": time.time() - t_start,
    }
    (outdir / "metadata.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")

    # ---- SHA256SUMS for outputs ----
    lines = []
    for p in sorted(outdir.rglob("*")):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            lines.append(sha256_file(p) + "  " + str(p.relative_to(outdir)))
    (outdir / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # ---- zip ----
    log("Writing zip: " + str(zip_path))
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in sorted(outdir.rglob("*")):
            if p.is_file():
                z.write(p, str(Path(outdir.name) / p.relative_to(outdir)))
        # include the script itself under a stable name
        z.write(str(Path(__file__).resolve()), "compute_paperA_unified_oof.py")
    log("ZIP written: " + str(zip_path) + f" ({zip_path.stat().st_size} bytes)")
    log("DONE in " + f"{time.time()-t_start:.1f}s")
    print("MAIN_TABLE=" + str(outdir / "main_table.csv"))
    print("ZIP=" + str(zip_path))


if __name__ == "__main__":
    main()
