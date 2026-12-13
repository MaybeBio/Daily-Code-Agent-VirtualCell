#!/usr/bin/env python3
"""
scVI + Logistic Regression 6-Fold Strict Zero-Leakage LODO Benchmark on GSE163973 (8 classes).

Zero-leakage scArches protocol (per fold):
  1. Subset raw integer counts to training donors ONLY (5 donors, n_train).
  2. Fit top-2000 highly variable genes (HVGs) on TRAINING donors ONLY
     (seurat_v3 on raw counts, batch_key="src"; fallback to train-only variance if
     scikit-misc is unavailable).
  3. Train scvi.model.SCVI on TRAINING donors ONLY with scArches-compatible
     architecture (`use_layer_norm="both"`, `use_batch_norm="none"`,
     `encode_covariates=True`, `deeply_inject_covariates=False`, `n_latent=30`).
  4. Project the held-out TEST donor using `scvi.model.SCVI.load_query_data(adata_te, vae_train)`
     and unsupervised query adaptation (`weight_decay=0.0`, NO test labels ever used).
  5. Fit StandardScaler + LogisticRegression(max_iter=2000, class_weight="balanced")
     on Z_train -> predict Z_test (exact same classifier head as PCA+LR / Geneformer+LR).
"""

from __future__ import annotations

import argparse
import os
import time
from typing import List, Tuple

import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

from common_gse163973 import (
    CLASS_TO_IDX,
    CLASSES_8,
    FOLDS_6,
    IDX_TO_CLASS,
    compute_metrics,
    get_cuda_peak_mem_gb,
    load_gse163973_8class,
    reset_cuda_peak_mem,
    save_method_outputs,
    set_seed,
)


def select_train_only_hvgs(
    adata_tr: ad.AnnData,
    n_top_genes: int = 2000,
    batch_key: str = "src",
) -> Tuple[List[str], str]:
    """
    Fit HVG selection strictly on training donors' raw integer counts.
    Prefers scanpy `flavor='seurat_v3'` (requires scikit-misc); gracefully falls back
    to log1p train-only variance if scikit-misc is missing.
    """
    try:
        import scanpy as sc

        tmp = adata_tr.copy()
        sc.pp.highly_variable_genes(
            tmp,
            n_top_genes=n_top_genes,
            flavor="seurat_v3",
            batch_key=batch_key,
            subset=False,
        )
        hvgs = tmp.var_names[tmp.var["highly_variable"].to_numpy()].tolist()
        if len(hvgs) == n_top_genes:
            return hvgs, "seurat_v3_train_only"
    except Exception as e:
        print(f"  [HVG Warning] seurat_v3 unavailable ({e}); falling back to train-only log1p variance.", flush=True)

    X = adata_tr.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    else:
        X = X.tocsr()
    # Normalize total to 1e4 + log1p on training cells only
    row_sums = np.maximum(np.asarray(X.sum(axis=1)).ravel(), 1.0)
    X_norm = sp.diags(1e4 / row_sums) @ X
    X_norm = X_norm.tocsr()
    X_norm.data = np.log1p(X_norm.data)
    mu = np.asarray(X_norm.mean(axis=0)).ravel()
    sq = np.asarray(X_norm.multiply(X_norm).mean(axis=0)).ravel()
    var = sq - mu * mu
    top_idx = np.argsort(var)[-n_top_genes:]
    hvgs = adata_tr.var_names[np.sort(top_idx)].tolist()
    return hvgs, "log1p_variance_train_only"


def parse_args():
    p = argparse.ArgumentParser(description="scVI (train-only + load_query_data) + LR 6-fold LODO on GSE163973 (8 classes)")
    p.add_argument("--h5ad", required=True, help="Path to GSE163973 fib.h5ad (raw integer counts)")
    p.add_argument("--splits_json", default="splits_gse163973_8class_6fold.json", help="Frozen 8-class 6-fold splits JSON")
    p.add_argument("--out_dir", default="outputs/scvi_lr", help="Output directory")
    p.add_argument("--n_hvg", type=int, default=2000)
    p.add_argument("--n_latent", type=int, default=30)
    p.add_argument("--n_layers", type=int, default=2)
    p.add_argument("--n_hidden", type=int, default=128)
    p.add_argument("--gene_likelihood", choices=["nb", "zinb"], default="nb")
    p.add_argument("--max_epochs", type=int, default=200, help="Max epochs for training scVI on n_train")
    p.add_argument("--query_epochs", type=int, default=100, help="Max epochs for unsupervised load_query_data projection")
    p.add_argument("--batch_size", type=int, default=256)
    p.add_argument("--lr_C", type=float, default=1.0, help="Inverse L2 regularization for LogisticRegression")
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def main():
    args = parse_args()
    set_seed(args.seed)

    import scvi

    scvi.settings.seed = args.seed
    use_gpu = torch.cuda.is_available()
    accelerator = "gpu" if use_gpu else "cpu"
    print(
        f"[scVI+LR] scvi-tools={scvi.__version__} | accelerator={accelerator} | "
        f"n_hvg={args.n_hvg} | n_latent={args.n_latent} | max_epochs={args.max_epochs} | query_epochs={args.query_epochs}",
        flush=True,
    )

    adata, splits = load_gse163973_8class(args.h5ad, args.splits_json)
    # Ensure CSR float32 non-negative integer counts in adata.X
    if not sp.issparse(adata.X):
        adata.X = sp.csr_matrix(adata.X, dtype=np.float32)
    else:
        adata.X = adata.X.tocsr().astype(np.float32)

    y_all = np.array([CLASS_TO_IDX[c] for c in adata.obs["cluster"].astype(str)], dtype=np.int64)
    orig_cell_indices = adata.obs["orig_cell_idx"].to_numpy(dtype=np.int64)

    fold_rows = []
    oof_rows = []
    hvg_method_used = None

    for fold_idx, fold in enumerate(FOLDS_6):
        set_seed(args.seed + fold_idx)
        scvi.settings.seed = args.seed + fold_idx
        reset_cuda_peak_mem()
        t_fold = time.time()

        finfo = splits["folds"][fold]
        # scVI uses ALL 5 training donors (internal validation split inside scVI handles its own ELBO early stopping)
        tr_idx = np.array(finfo["train_all_subset_indices"], dtype=np.int64)
        te_idx = np.array(finfo["test_subset_indices"], dtype=np.int64)

        adata_tr_full = adata[tr_idx].copy()
        adata_te_full = adata[te_idx].copy()

        # 1. Fit HVGs strictly on training donors only
        hvgs, hvg_method_used = select_train_only_hvgs(adata_tr_full, n_top_genes=args.n_hvg, batch_key="src")
        adata_tr = adata_tr_full[:, hvgs].copy()
        adata_te = adata_te_full[:, hvgs].copy()
        # Keep only clean minimal obs columns for scVI (never expose labels to query model!)
        adata_tr.obs = adata_tr.obs[["src"]].copy()
        adata_te.obs = adata_te.obs[["src"]].copy()

        # 2. Train scVI strictly on training donors (scArches-compatible settings)
        t_tr = time.time()
        scvi.model.SCVI.setup_anndata(adata_tr, batch_key="src")
        vae_train = scvi.model.SCVI(
            adata_tr,
            n_hidden=args.n_hidden,
            n_latent=args.n_latent,
            n_layers=args.n_layers,
            gene_likelihood=args.gene_likelihood,
            use_layer_norm="both",
            use_batch_norm="none",
            encode_covariates=True,
            deeply_inject_covariates=False,
        )
        vae_train.train(
            max_epochs=args.max_epochs,
            batch_size=args.batch_size,
            early_stopping=True,
            early_stopping_patience=15,
            check_val_every_n_epoch=1,
            accelerator=accelerator,
            devices=1,
            enable_progress_bar=False,
        )
        train_epochs_ran = int(len(vae_train.history.get("train_loss_epoch", [])))
        train_sec = round(time.time() - t_tr, 1)

        # 3. Project held-out test donor via scArches load_query_data (unsupervised, zero label leakage)
        t_q = time.time()
        scvi.model.SCVI.prepare_query_anndata(adata_te, vae_train)
        vae_query = scvi.model.SCVI.load_query_data(adata_te, vae_train)
        vae_query.train(
            max_epochs=args.query_epochs,
            batch_size=args.batch_size,
            early_stopping=True,
            early_stopping_patience=10,
            plan_kwargs={"weight_decay": 0.0},
            accelerator=accelerator,
            devices=1,
            enable_progress_bar=False,
        )
        query_epochs_ran = int(len(vae_query.history.get("train_loss_epoch", [])))
        query_sec = round(time.time() - t_q, 1)

        # 4. Extract latent representations
        z_train = vae_train.get_latent_representation(adata_tr)
        z_test = vae_query.get_latent_representation(adata_te)

        # 5. Train L2 balanced LogisticRegression strictly on Z_train -> predict Z_test
        scaler = StandardScaler().fit(z_train)
        clf = LogisticRegression(
            C=args.lr_C,
            max_iter=2000,
            class_weight="balanced",
            random_state=args.seed,
        )
        clf.fit(scaler.transform(z_train), y_all[tr_idx])
        z_te_scaled = scaler.transform(z_test)
        tp = clf.predict(z_te_scaled)
        tprobs = clf.predict_proba(z_te_scaled)
        ty = y_all[te_idx]

        te_m = compute_metrics(ty, tp)
        fold_sec = round(time.time() - t_fold, 1)
        peak_gb = get_cuda_peak_mem_gb()

        row = {
            "fold": fold,
            "n_train": int(len(tr_idx)),
            "n_test": int(len(te_idx)),
            "hvg_method": hvg_method_used,
            "scvi_train_epochs": train_epochs_ran,
            "scvi_query_epochs": query_epochs_ran,
            "scvi_train_sec": train_sec,
            "scvi_query_sec": query_sec,
            "macro_f1": te_m["macro_f1"],
            "weighted_f1": te_m["weighted_f1"],
            "balanced_acc": te_m["balanced_acc"],
            "accuracy": te_m["accuracy"],
            "fold_seconds": fold_sec,
            "peak_vram_gb": peak_gb,
        }
        for c, v in te_m["per_class_f1"].items():
            row[f"f1_{c}"] = v
        fold_rows.append(row)

        for local_i, sub_idx in enumerate(te_idx):
            rec = {
                "cell": int(orig_cell_indices[sub_idx]),
                "fold": fold,
                "y_true": IDX_TO_CLASS[int(ty[local_i])],
                "y_pred": IDX_TO_CLASS[int(tp[local_i])],
            }
            for ci, cname in enumerate(CLASSES_8):
                rec[f"prob_{cname}"] = round(float(tprobs[local_i, ci]), 5)
            oof_rows.append(rec)

        print(
            f"[DONE {fold}] test_macro_f1={te_m['macro_f1']:.4f} | bal_acc={te_m['balanced_acc']:.4f} | "
            f"tr_ep={train_epochs_ran}({train_sec}s) | q_ep={query_epochs_ran}({query_sec}s) | "
            f"total={fold_sec}s | peak_vram={peak_gb:.2f}GB",
            flush=True,
        )

        del vae_train, vae_query, adata_tr, adata_te, adata_tr_full, adata_te_full
        if use_gpu:
            torch.cuda.empty_cache()

    res_csv, oof_csv, sum_json = save_method_outputs(
        out_dir=args.out_dir,
        method_tag="scvi_lr_6fold",
        fold_rows=fold_rows,
        oof_rows=oof_rows,
        extra_meta={
            "cli_args": vars(args),
            "scvi_version": scvi.__version__,
            "hvg_method": hvg_method_used,
            "scarches_projection": True,
        },
    )
    print(f"\n[SAVED] {res_csv}\n[SAVED] {oof_csv}\n[SAVED] {sum_json}", flush=True)


if __name__ == "__main__":
    main()
