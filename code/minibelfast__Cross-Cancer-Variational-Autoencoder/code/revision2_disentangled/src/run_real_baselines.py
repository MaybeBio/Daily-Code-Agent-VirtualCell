"""Run existing integration baselines on the ZINB-valid revision-2 cohorts."""
import argparse
import json
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
sys.path.insert(0, str(BASE / "revision1_final" / "scripts"))
sys.path.insert(0, str(BASE / "revision2_disentangled" / "src"))
from rigorous_common import (set_seed, run_scvi_default, run_scanvi, run_scpoli,
                             pca_embedding, run_harmony, run_bbknn, run_scanorama, peak_gb)
from real_common import real_input

METHODS = ["Uncorrected", "Harmony", "BBKNN", "Scanorama", "scVI-default", "scANVI", "scPoli"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cohort", choices=["validation", "discovery"])
    p.add_argument("method", choices=METHODS)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--epochs", type=int, default=100)
    args = p.parse_args()
    out = BASE / "revision2_disentangled" / "real" / args.cohort / "baselines"
    out.mkdir(parents=True, exist_ok=True)
    if (out / f"emb_{args.method}.npy").exists() and (out / f"runtime_{args.method}.json").exists():
        print(f"SKIP {args.method}", flush=True)
        return
    a = ad.read_h5ad(real_input(args.cohort))
    set_seed(args.seed)
    start = time.time()
    graph = None
    if args.method == "Uncorrected":
        emb = pca_embedding(a)
    elif args.method == "Harmony":
        emb = run_harmony(a, "Batch")
    elif args.method == "BBKNN":
        emb, graph = run_bbknn(a, "Batch")
    elif args.method == "Scanorama":
        emb = run_scanorama(a, "Batch")
    elif args.method == "scVI-default":
        emb, _ = run_scvi_default(a, "Batch", epochs=args.epochs)
    elif args.method == "scANVI":
        emb, _ = run_scanvi(a, "Batch", "CellType_Broad", epochs=args.epochs)
    elif args.method == "scPoli":
        emb, _ = run_scpoli(a, "Batch", epochs=args.epochs)
    seconds = time.time() - start
    np.save(out / f"emb_{args.method}.npy", np.asarray(emb))
    if graph is not None:
        sp.save_npz(out / "bbknn_connectivities.npz", graph["connectivities"])
        sp.save_npz(out / "bbknn_distance_matrix.npz", graph["distances_matrix"])
    record = {"cohort": args.cohort, "method": args.method, "seconds": seconds,
              "peak_gb": peak_gb(), "n_cells": a.n_obs, "n_genes": a.n_vars,
              "seed": args.seed, "epochs": args.epochs, "input": str(real_input(args.cohort))}
    (out / f"runtime_{args.method}.json").write_text(json.dumps(record, indent=2))
    print(json.dumps(record, indent=2), flush=True)


if __name__ == "__main__":
    main()
