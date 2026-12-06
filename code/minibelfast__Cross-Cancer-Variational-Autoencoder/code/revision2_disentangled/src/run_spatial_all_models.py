"""Run all prespecified models on the unified transductive spatial benchmark."""
import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import torch

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
SRC = BASE / "revision2_disentangled" / "src"
OLD = BASE / "revision1_final" / "scripts"
INPUT = BASE / "revision1_final" / "spatial" / "spatial_adata.h5ad"
ROOT = BASE / "revision2_disentangled" / "spatial" / "all_models_transductive"
sys.path.insert(0, str(SRC)); sys.path.insert(0, str(OLD))
from rigorous_common import (set_seed, pca_embedding, run_harmony, run_bbknn,
                             run_scanorama, run_scpoli)
from real_common import run_scvi_external

METHODS = ["Uncorrected", "Harmony", "BBKNN", "Scanorama", "Seurat_v5",
           "original_ccvae", "scvi_default", "scvi_matched", "scvi_tuned",
           "full", "no_adv", "no_hierarchy", "no_residual", "no_struct",
           "scANVI", "scPoli", "scgpt", "geneformer"]
MORAN_APPLICABLE = {"original_ccvae", "scvi_default", "scvi_matched", "scvi_tuned", "scANVI",
              "full", "no_adv", "no_hierarchy", "no_residual", "no_struct"}


def output_dir(method, target):
    return ROOT / "embeddings" / method / target if method == "scANVI" else ROOT / "embeddings" / method


def split_indices(a):
    split = ROOT / "split"
    split.mkdir(parents=True, exist_ok=True)
    train_path, val_path = split / "train.npy", split / "val.npy"
    if not train_path.exists() or not val_path.exists():
        order = np.random.default_rng(0).permutation(a.n_obs)
        n_val = int(0.1 * a.n_obs)
        np.save(val_path, order[:n_val])
        np.save(train_path, order[n_val:])
    return {"train": np.load(train_path), "val": np.load(val_path),
            "test": np.asarray([], dtype=np.int64)}


def corrected_expression(model, work):
    return np.asarray(model.get_normalized_expression(work, library_size=1e4,
                                                      transform_batch="INT21"))


def run_scvi_family(a, method, indices):
    import scvi
    work = a.copy()
    scvi.model.SCVI.setup_anndata(work, layer="counts", batch_key="Batch")
    if method == "original_ccvae":
        model = scvi.model.SCVI(work, n_latent=20, n_layers=2, dropout_rate=0.1,
                                dispersion="gene", gene_likelihood="zinb")
        epochs, patience, lr = 150, 20, 1e-3
    elif method == "scvi_default":
        model = scvi.model.SCVI(work)
        epochs, patience, lr = 200, None, None
    else:
        lr = 1e-3 if method == "scvi_matched" else 2e-3
        model = scvi.model.SCVI(work, n_hidden=128, n_layers=2, n_latent=20,
                                dropout_rate=0.1, dispersion="gene", gene_likelihood="zinb")
        epochs, patience = 100, 20
    kwargs = {"max_epochs": epochs, "batch_size": 128, "early_stopping": True,
              "datasplitter_kwargs": {"external_indexing": [indices["train"], indices["val"],
                                                              indices["test"]]}}
    if patience is not None:
        kwargs["early_stopping_patience"] = patience
    if lr is not None:
        kwargs["plan_kwargs"] = {"lr": lr, "weight_decay": 1e-5}
    model.train(**kwargs)
    return np.asarray(model.get_latent_representation(work)), corrected_expression(model, work), {
        "epochs_max": epochs, "early_stopping_patience": patience, "lr": lr,
        "latent_dim": getattr(model.module, "n_latent", None), "n_layers": getattr(model.module, "n_layers", None)}


def run_scanvi_target(a, target, indices):
    import scvi
    work = a.copy()
    labels = work.obs["Marker_Compartment"].astype(str).copy()
    labels[work.obs["slide"].astype(str) == target] = "Unknown"
    work.obs["CellType_Broad"] = labels
    scvi.model.SCANVI.setup_anndata(work, layer="counts", batch_key="Batch",
                                    labels_key="CellType_Broad", unlabeled_category="Unknown")
    model = scvi.model.SCANVI(work)
    model.train(max_epochs=100, batch_size=128, early_stopping=True,
                early_stopping_patience=20,
                datasplitter_kwargs={"external_indexing": [indices["train"], indices["val"],
                                                            indices["test"]]})
    return np.asarray(model.get_latent_representation(work)), corrected_expression(model, work), {
        "epochs_max": 100, "target_labels": "Unknown", "labels": "Marker_Compartment from other slides only"}


def run_seurat(a, out):
    source = BASE / "revision1_final" / "spatial" / "seurat_input"
    indir = out / "seurat_input"
    indir.mkdir(parents=True, exist_ok=True)
    for name in ["matrix.mtx", "features.tsv", "barcodes.tsv", "meta.csv"]:
        dest = indir / name
        if not dest.exists():
            os.symlink(source / name, dest)
    subprocess.run(["Rscript", str(SRC / "seurat_grid.R"), str(indir)], check=True)
    z = pd.read_csv(indir / "seurat_rpca_embedding.csv", index_col=0).loc[a.obs_names].values
    return z, None, {"implementation": "Seurat v5 RPCA", "reference_script": "seurat_grid.R"}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("method", choices=METHODS)
    p.add_argument("--target", default="")
    p.add_argument("--seed", type=int, default=0)
    args = p.parse_args()
    if args.method == "scANVI" and not args.target:
        raise ValueError("scANVI requires --target so its labels can be hidden")
    if args.method != "scANVI" and args.target:
        raise ValueError("--target is only used for scANVI")
    a = ad.read_h5ad(INPUT)
    out = output_dir(args.method, args.target)
    out.mkdir(parents=True, exist_ok=True)
    embedding_path = out / "biological_embedding.npy"
    corrected_path = out / "corrected_expression.npy"
    complete = embedding_path.exists() and (out / "run_metadata.json").exists()
    if args.method in MORAN_APPLICABLE:
        complete = complete and corrected_path.exists()
    if complete:
        print(f"SKIP {args.method} {args.target}", flush=True)
        return
    set_seed(args.seed)
    indices = split_indices(a)
    start = time.time()
    corrected, config = None, {}
    if args.method == "Uncorrected":
        z = pca_embedding(a, n_comps=50, seed=args.seed)
    elif args.method == "Harmony":
        z = run_harmony(a, "Batch", seed=args.seed)
    elif args.method == "BBKNN":
        z, _ = run_bbknn(a, "Batch", seed=args.seed, n_components=50)
    elif args.method == "Scanorama":
        z = run_scanorama(a, "Batch")
    elif args.method == "Seurat_v5":
        z, corrected, config = run_seurat(a, out)
    elif args.method in {"original_ccvae", "scvi_default", "scvi_matched", "scvi_tuned"}:
        z, corrected, config = run_scvi_family(a, args.method, indices)
    elif args.method == "scANVI":
        z, corrected, config = run_scanvi_target(a, args.target, indices)
    elif args.method == "scPoli":
        z, _ = run_scpoli(a.copy(), "Batch", epochs=100, seed=args.seed)
        config = {"epochs_max": 100, "condition_key": "Batch"}
    elif args.method in {"full", "no_adv", "no_hierarchy", "no_residual", "no_struct"}:
        cmd = [sys.executable, str(SRC / "run_hd_model.py"), str(INPUT), "--variant", args.method,
               "--seed", str(args.seed), "--epochs", "100", "--patience", "20",
               "--adv-weight", "1", "--cross-adv-weight", "1", "--cancer-adv-weight", "1",
               "--retention-weight", "5", "--struct-weight", "0.1", "--orth-weight", "0.01",
               "--train-indices", str(ROOT / "split" / "train.npy"),
               "--val-indices", str(ROOT / "split" / "val.npy"), "--structure-train-only",
               "--output", str(out)]
        subprocess.run(cmd, check=True)
        z = np.load(out / "shared.npy")
        corrected = np.load(out / "corrected_expression.npy")
        config = {"epochs_max": 100, "weights": "1/1/1/5", "embedding": "shared"}
    elif args.method == "scgpt":
        from foundation_models import scgpt_embedding
        z = scgpt_embedding(a, batch_size=64)
        config = {"checkpoint": "continual-pretrained", "fine_tuning": False,
                  "gene_mapping": "exact real gene-symbol to shared Ensembl/token mapping",
                  "n_genes_used": json.loads((BASE / "revision2_disentangled" / "models" /
                                               "real_gene_mapping_summary.json").read_text())["n_matched_genes"]}
    elif args.method == "geneformer":
        from foundation_models import geneformer_embedding
        z = geneformer_embedding(a, out / "extraction", forward_batch_size=8)
        config = {"checkpoint": "Geneformer-V2-104M", "fine_tuning": False, "forward_batch_size": 8,
                  "gene_mapping": "exact real gene-symbol to shared Ensembl/token mapping",
                  "n_genes_used": json.loads((BASE / "revision2_disentangled" / "models" /
                                               "real_gene_mapping_summary.json").read_text())["n_matched_genes"]}
    else:
        raise ValueError(args.method)
    z = np.asarray(z)
    if z.shape[0] != a.n_obs or not np.isfinite(z).all():
        raise ValueError(f"Invalid embedding for {args.method}: {z.shape}")
    seconds = time.time() - start
    np.save(embedding_path, z)
    if corrected is not None:
        np.save(corrected_path, np.asarray(corrected))
    metadata = {"method": args.method, "target": args.target or None, "seed": args.seed,
                "protocol": "transductive_expression_all_slides",
                "target_label_access": "hidden" if args.method == "scANVI" else "not_used_for_integration",
                "evaluation_embedding": "shared" if args.method in {"full", "no_adv", "no_hierarchy",
                                                                       "no_residual", "no_struct"} else "model_latent",
                "seconds": seconds, "n_cells": a.n_obs, "n_genes": a.n_vars,
                "embedding_shape": list(z.shape), "corrected_expression_available": corrected is not None,
                "reference_batch_for_scvi_expression": "INT21" if corrected is not None and args.method not in
                {"full", "no_adv", "no_hierarchy", "no_residual", "no_struct"} else None,
                "peak_cpu_gb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
                "peak_gpu_gb": torch.cuda.max_memory_allocated() / 1e9 if torch.cuda.is_available() else 0,
                "config": config}
    (out / "run_metadata.json").write_text(json.dumps(metadata, indent=2))
    print(json.dumps(metadata), flush=True)


if __name__ == "__main__":
    main()
