"""Local scVI (variational autoencoder) representation extractor for scRNA-seq benchmarks.

Produces:
1. Full-dataset unsupervised scVI latent embeddings (with batch_key, zero cell-type labels)
   for scIB clustering, batch integration, and biological conservation evaluation.
2. Optional leak-free per-fold Leave-One-Group-Out (LOGO) inductive scVI embeddings
   (fitted with batch_key=None strictly on training donors, then encoding held-out donor)
   for fair supervised classification evaluation.
"""

import argparse
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
import scvi
import torch
from scipy import sparse
from sklearn.model_selection import LeaveOneGroupOut


def select_hvg_indices(adata_sub: ad.AnnData, n_hvgs: int) -> np.ndarray:
    """Select top variable gene indices strictly from raw counts of adata_sub."""
    k = min(n_hvgs, adata_sub.n_vars)
    if k == adata_sub.n_vars:
        return np.arange(adata_sub.n_vars)
    try:
        hvg_df = sc.pp.highly_variable_genes(
            adata_sub, n_top_genes=k, flavor="seurat_v3", inplace=False
        )
        return np.where(hvg_df["highly_variable"].to_numpy())[0]
    except Exception:
        counts = (
            adata_sub.X.tocsr().astype(np.float32)
            if sparse.issparse(adata_sub.X)
            else sparse.csr_matrix(adata_sub.X, dtype=np.float32)
        )
        totals = np.asarray(counts.sum(axis=1)).ravel()
        totals = np.where(totals > 0, totals, 1.0)
        norm = counts.multiply(10000.0 / totals[:, None]).tocsr()
        norm.data = np.log1p(norm.data)
        mean = np.asarray(norm.mean(axis=0)).ravel()
        sq_mean = np.asarray(norm.power(2).mean(axis=0)).ravel()
        var = np.maximum(sq_mean - mean**2, 0.0)
        top_idx = np.argpartition(var, -k)[-k:]
        return top_idx[np.argsort(-var[top_idx])]


def ensure_float32_counts(adata: ad.AnnData) -> ad.AnnData:
    """Copy AnnData with float32 count matrix suitable for scvi-tools."""
    out = ad.AnnData(X=adata.X.copy(), obs=adata.obs.copy(), var=adata.var.copy())
    if sparse.issparse(out.X):
        out.X = out.X.tocsr().astype(np.float32)
    else:
        out.X = np.asarray(out.X, dtype=np.float32)
    return out


def fit_scvi_model(
    adata_train: ad.AnnData,
    batch_key: str | None,
    n_latent: int,
    n_layers: int,
    n_hidden: int,
    max_epochs: int,
    batch_size: int,
    seed: int,
):
    """Configure and train scvi.model.SCVI on adata_train."""
    scvi.settings.seed = seed
    scvi.settings.dl_num_workers = 0
    if batch_key is not None and batch_key in adata_train.obs:
        scvi.model.SCVI.setup_anndata(adata_train, batch_key=batch_key)
    else:
        scvi.model.SCVI.setup_anndata(adata_train)

    model = scvi.model.SCVI(
        adata_train,
        n_latent=n_latent,
        n_layers=n_layers,
        n_hidden=n_hidden,
        gene_likelihood="nb",
    )
    accelerator = "gpu" if torch.cuda.is_available() else "cpu"
    model.train(
        max_epochs=max_epochs,
        batch_size=min(batch_size, adata_train.n_obs),
        early_stopping=True,
        early_stopping_patience=20,
        check_val_every_n_epoch=5,
        accelerator=accelerator,
        enable_progress_bar=False,
    )
    return model


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--oof-output", default="")
    parser.add_argument("--batch-key", required=True)
    parser.add_argument("--label-key", default="cell_type")
    parser.add_argument("--n-hvgs", type=int, default=2000)
    parser.add_argument("--n-latent", type=int, default=30)
    parser.add_argument("--n-layers", type=int, default=2)
    parser.add_argument("--n-hidden", type=int, default=128)
    parser.add_argument("--max-epochs", type=int, default=200)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    torch.set_float32_matmul_precision("high")
    t0 = time.perf_counter()
    print(
        f"Loading {args.input} | device={'CUDA (' + torch.cuda.get_device_name(0) + ')' if torch.cuda.is_available() else 'CPU'}",
        flush=True,
    )
    adata_raw = ensure_float32_counts(ad.read_h5ad(args.input))

    # 1. Full-dataset unsupervised batch-aware scVI (zero cell-type labels used)
    hvg_idx = select_hvg_indices(adata_raw, args.n_hvgs)
    adata_full = adata_raw[:, hvg_idx].copy()
    print(
        f"[Full unsupervised scVI] Training on {adata_full.n_obs} cells x {adata_full.n_vars} HVGs "
        f"(batch_key={args.batch_key}, n_latent={args.n_latent})...",
        flush=True,
    )
    t_full = time.perf_counter()
    full_model = fit_scvi_model(
        adata_full,
        batch_key=args.batch_key,
        n_latent=args.n_latent,
        n_layers=args.n_layers,
        n_hidden=args.n_hidden,
        max_epochs=args.max_epochs,
        batch_size=args.batch_size,
        seed=args.seed,
    )
    z_full = np.asarray(full_model.get_latent_representation(adata_full), dtype=np.float32)
    if not np.isfinite(z_full).all():
        raise ValueError("Non-finite values in full scVI latent representation.")
    full_elapsed = round(time.perf_counter() - t_full, 2)

    out_adata = ad.AnnData(X=z_full, obs=adata_raw.obs.copy())
    out_adata.uns["scvi_meta"] = json.dumps({
        "n_latent": args.n_latent,
        "n_layers": args.n_layers,
        "n_hidden": args.n_hidden,
        "n_hvgs": int(len(hvg_idx)),
        "max_epochs": args.max_epochs,
        "batch_key": args.batch_key,
        "gene_likelihood": "nb",
        "full_elapsed_seconds": full_elapsed,
    })
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_adata.write_h5ad(out_path)
    print(f"Saved {out_path}: shape={out_adata.shape}, elapsed={full_elapsed}s", flush=True)

    # 2. Leak-free per-fold inductive scVI for supervised LOGO classification
    if args.oof_output:
        labels = adata_raw.obs[args.label_key].astype(str).to_numpy()
        batches = adata_raw.obs[args.batch_key].astype(str).to_numpy()
        folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
        oof_payload = {"n_folds": np.array([len(folds)], dtype=np.int32)}
        t_oof = time.perf_counter()
        print(f"[OOF inductive scVI] Running {len(folds)} LOGO folds...", flush=True)
        for fold_idx, (train_idx, test_idx) in enumerate(folds):
            fold_hvg = select_hvg_indices(adata_raw[train_idx], args.n_hvgs)
            train_sub = adata_raw[train_idx, fold_hvg].copy()
            test_sub = adata_raw[test_idx, fold_hvg].copy()
            fold_model = fit_scvi_model(
                train_sub,
                batch_key=None,
                n_latent=args.n_latent,
                n_layers=args.n_layers,
                n_hidden=args.n_hidden,
                max_epochs=args.max_epochs,
                batch_size=args.batch_size,
                seed=args.seed + fold_idx,
            )
            z_train = np.asarray(fold_model.get_latent_representation(train_sub), dtype=np.float32)
            z_test = np.asarray(fold_model.get_latent_representation(test_sub), dtype=np.float32)
            oof_payload[f"fold_{fold_idx}_train_idx"] = np.asarray(train_idx, dtype=np.int32)
            oof_payload[f"fold_{fold_idx}_test_idx"] = np.asarray(test_idx, dtype=np.int32)
            oof_payload[f"fold_{fold_idx}_train"] = z_train
            oof_payload[f"fold_{fold_idx}_test"] = z_test
            print(f"  Fold {fold_idx + 1}/{len(folds)} done (train={len(train_idx)}, test={len(test_idx)}).", flush=True)

        oof_elapsed = round(time.perf_counter() - t_oof, 2)
        oof_path = Path(args.oof_output)
        oof_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(oof_path, **oof_payload)
        print(f"Saved OOF folds {oof_path} in {oof_elapsed}s (total={round(time.perf_counter()-t0, 2)}s)", flush=True)


if __name__ == "__main__":
    main()
