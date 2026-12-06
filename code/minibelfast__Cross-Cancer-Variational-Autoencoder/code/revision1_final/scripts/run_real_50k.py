"""Train one integration method on the fixed, stratified 50k-cell benchmark."""
import os
import sys
import json
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rigorous_common import (set_seed, run_ccvae, run_scvi_default, run_scanvi,
    run_scpoli, pca_embedding, run_harmony, run_bbknn, run_scanorama, peak_gb)

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final")
METHODS = ["Uncorrected", "Harmony", "BBKNN", "Scanorama", "scVI-default",
           "CC-VAE", "scANVI", "scPoli"]
PARAMETERS = {
    "Uncorrected": {"PCA components": 50},
    "Harmony": {"PCA components": 50, "max_iter_harmony": 20},
    "BBKNN": {"PCA components": 50, "neighbors_within_batch": 15,
              "UMAP components": 50, "note": "50-D UMAP used; 2-D only for display"},
    "Scanorama": {"dimred": 50},
    "scVI-default": {"library_defaults": True, "max_epochs": 50,
                     "early_stopping_patience": 20},
    "CC-VAE": {"n_latent": 20, "n_layers": 2, "n_hidden": 128,
               "dropout": 0.1, "dispersion": "gene", "likelihood": "ZINB",
               "batch_size": 128, "learning_rate": 1e-3, "weight_decay": 1e-5,
               "max_epochs": 50, "early_stopping_patience": 20,
               "encode_covariates": False},
    "scANVI": {"library_defaults": True, "max_epochs": 50,
               "early_stopping_patience": 20, "supervision": "curated CellType_Broad"},
    "scPoli": {"condition_key": "Batch", "max_epochs": 50},
}


def main(cohort, method):
    if method not in METHODS:
        raise ValueError(method)
    out = BASE / "real50k" / cohort / "runs"
    out.mkdir(parents=True, exist_ok=True)
    if os.environ.get("FORCE") != "1" and (out / f"emb_{method}.npy").exists() and (out / f"runtime_{method}.json").exists():
        print(f"SKIP completed {cohort} {method}", flush=True)
        return
    adata = sc.read_h5ad(BASE / "real50k" / cohort / f"{cohort}_50k.h5ad")
    set_seed(0)
    start = time.time()
    graph = None
    if method == "Uncorrected":
        emb = pca_embedding(adata)
    elif method == "Harmony":
        emb = run_harmony(adata, "Batch")
    elif method == "BBKNN":
        emb, graph = run_bbknn(adata, "Batch")
    elif method == "Scanorama":
        emb = run_scanorama(adata, "Batch")
    elif method == "scVI-default":
        emb, _ = run_scvi_default(adata, "Batch")
    elif method == "CC-VAE":
        emb, _ = run_ccvae(adata, "Batch")
    elif method == "scANVI":
        emb, _ = run_scanvi(adata, "Batch", "CellType_Broad")
    elif method == "scPoli":
        emb, _ = run_scpoli(adata, "Batch")
    seconds = time.time() - start
    np.save(out / f"emb_{method}.npy", np.asarray(emb))
    if graph is not None:
        sp.save_npz(out / "bbknn_connectivities.npz", graph["connectivities"])
        sp.save_npz(out / "bbknn_distance_matrix.npz", graph["distances_matrix"])
    record = {
        "cohort": cohort, "method": method, "seconds": seconds,
        "peak_gb": peak_gb(), "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars), "seed": 0,
        "obs_order": list(adata.obs_names[:3]),
        "parameters": PARAMETERS[method],
    }
    (out / f"runtime_{method}.json").write_text(json.dumps(record, indent=2))
    print(json.dumps(record, indent=2), flush=True)


if __name__ == "__main__":
    try:
        main(sys.argv[1], sys.argv[2])
    except Exception:
        traceback.print_exc()
        raise
