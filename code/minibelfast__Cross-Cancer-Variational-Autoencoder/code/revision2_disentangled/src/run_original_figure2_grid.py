"""Reproduce original Figure 2 FC/organ grid with HD-CC-VAE ablations and matched scVI."""
import argparse
import json
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
SRC = BASE / "src"
sys.path.insert(0, str(SRC))
from original_simulation import generate_simulation_data
from original_evaluation import evaluate_integration_rigorous
from real_common import run_scvi_external, set_seed

VARIANTS = ["full", "no_adv", "no_cross_adv", "no_cancer_adv", "no_retention", "no_struct",
            "no_orth", "no_hierarchy", "no_residual", "split_only", "shuffle", "matched_scvi"]


def prepare_data(organs, fc, rep):
    work = BASE / "original_figure2_grid" / "data"
    work.mkdir(parents=True, exist_ok=True)
    path = work / f"organs_{organs}_fc_{fc}_rep_{rep}.h5ad"
    if path.exists():
        return ad.read_h5ad(path)
    np.random.seed(rep)
    a = generate_simulation_data(n_cells=2000, n_genes=2000, n_organs=organs, fc=fc)
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=1000)
    a.obs["Batch"] = a.obs["Patient_Batch"].astype(str)
    a.obs["Cancer_Type"] = a.obs["Organ"].astype(str)
    a.obs["Reference_CellType"] = a.obs["Detailed_Subtype"].astype(str)
    a.write_h5ad(path, compression="gzip")
    return a


def evaluate(a, z, corrected, variant, organs, fc, rep, seconds):
    work = a.copy()
    work.obsm["X_emb"] = np.asarray(z)
    work.X = np.asarray(corrected)
    sc.pp.normalize_total(work, target_sum=1e4)
    sc.pp.log1p(work)
    set_seed(rep)
    result = evaluate_integration_rigorous(work, "X_emb", label_key="Detailed_Subtype",
                                           batch_key="Patient_Batch")
    result.update({"variant": variant, "organs": organs, "fc": fc, "replicate": rep,
                   "seconds": seconds, "n_cells": a.n_obs, "n_genes": a.n_vars})
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--organs", type=int, choices=[2, 3, 4], required=True)
    p.add_argument("--replicates", default="0,1,2")
    p.add_argument("--fcs", default="1.2,1.3,1.4,1.5,2.0")
    p.add_argument("--epochs", type=int, default=100)
    p.add_argument("--variants", default=",".join(VARIANTS))
    args = p.parse_args()
    root = BASE / "original_figure2_grid"
    for fc in [float(x) for x in args.fcs.split(",")]:
        for rep in [int(x) for x in args.replicates.split(",")]:
            a = prepare_data(args.organs, fc, rep)
            input_path = root / "data" / f"organs_{args.organs}_fc_{fc}_rep_{rep}.h5ad"
            for variant in args.variants.split(","):
                out = root / "runs" / f"organs_{args.organs}_fc_{fc}_rep_{rep}" / variant
                metric_path = out / "metrics.json"
                if metric_path.exists():
                    print(f"SKIP {args.organs} {fc} {rep} {variant}", flush=True)
                    continue
                out.mkdir(parents=True, exist_ok=True)
                start = time.time()
                if variant == "matched_scvi":
                    order = np.random.default_rng(0).permutation(a.n_obs)
                    n_val = int(0.1 * a.n_obs)
                    indices = {"val": order[:n_val], "train": order[n_val:],
                               "test": np.asarray([], dtype=np.int64)}
                    z, model, history = run_scvi_external(a, indices, seed=rep,
                                                          epochs=args.epochs)
                    reference = sorted(a.obs["Batch"].astype(str).unique())[0]
                    corrected = np.asarray(model.get_normalized_expression(
                        a, library_size=1e4, transform_batch=reference))
                else:
                    cmd = [sys.executable, str(SRC / "run_hd_model.py"), str(input_path),
                           "--variant", variant, "--seed", str(rep), "--epochs", str(args.epochs),
                           "--patience", "20", "--output", str(out)]
                    subprocess.run(cmd, check=True)
                    zs = np.load(out / "shared.npy"); zc = np.load(out / "cancer.npy")
                    z = np.concatenate([zs, zc], axis=1)
                    corrected = np.load(out / "corrected_expression.npy")
                seconds = time.time() - start
                np.save(out / "biological_embedding.npy", z)
                np.save(out / "corrected_expression.npy", corrected)
                result = evaluate(a, z, corrected, variant, args.organs, fc, rep, seconds)
                metric_path.write_text(json.dumps(result, indent=2))
                print(json.dumps(result), flush=True)


if __name__ == "__main__":
    import subprocess
    main()
