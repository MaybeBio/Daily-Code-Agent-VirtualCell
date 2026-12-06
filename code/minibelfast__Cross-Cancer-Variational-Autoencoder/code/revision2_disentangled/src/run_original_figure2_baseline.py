"""Reproduce original CC-VAE and default-scVI baselines before any ablation."""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import scanpy as sc
import scvi

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
SRC = BASE / "src"
sys.path.insert(0, str(SRC))
from original_ccvae import CrossCancerVAE
from original_evaluation import evaluate_integration_rigorous
from integration_benchmarks import run_harmony, run_bbknn
from real_common import set_seed


def evaluate(a, z, corrected, variant, organs, fc, rep, seconds):
    work = a.copy()
    work.obsm["X_emb"] = np.asarray(z)
    if corrected is not None:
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
    p.add_argument("--fcs", default="1.2,1.3,1.4,1.5,2.0")
    p.add_argument("--replicates", default="0")
    p.add_argument("--variants", default="original_ccvae,scvi_default")
    args = p.parse_args()
    root = BASE / "original_figure2_baseline"
    for fc in [float(x) for x in args.fcs.split(",")]:
        for rep in [int(x) for x in args.replicates.split(",")]:
            input_path = BASE / "original_figure2_grid" / "data" / f"organs_{args.organs}_fc_{fc}_rep_{rep}.h5ad"
            a = sc.read_h5ad(input_path)
            for variant in args.variants.split(","):
                out = root / "runs" / f"organs_{args.organs}_fc_{fc}_rep_{rep}" / variant
                out.mkdir(parents=True, exist_ok=True)
                metric_path = out / "metrics.json"
                if metric_path.exists():
                    continue
                start = time.time()
                set_seed(rep)
                corrected = None
                if variant == "original_ccvae":
                    model = CrossCancerVAE(a.copy(), batch_key="Patient_Batch")
                    model.train(max_epochs=150)
                    z = model.get_latent_representation()
                    corrected = model.get_denoised_expression()
                elif variant == "scvi_default":
                    work = a.copy()
                    scvi.model.SCVI.setup_anndata(work, layer="counts", batch_key="Patient_Batch")
                    model = scvi.model.SCVI(work)
                    model.train(max_epochs=200, early_stopping=True)
                    z = model.get_latent_representation()
                    corrected = model.get_normalized_expression(library_size=1e4)
                elif variant == "Uncorrected":
                    work = a.copy()
                    if "X_pca" not in work.obsm:
                        sc.pp.pca(work)
                    z = work.obsm["X_pca"]
                elif variant == "Harmony":
                    import harmonypy as hm
                    work = a.copy()
                    if "X_pca" not in work.obsm:
                        sc.pp.pca(work)
                    ho = hm.run_harmony(work.obsm["X_pca"], work.obs, "Patient_Batch",
                                        max_iter_harmony=10, random_state=rep, verbose=False)
                    z = np.asarray(ho.Z_corr)
                    if z.shape[0] != a.n_obs:
                        z = z.T
                elif variant == "BBKNN":
                    z = run_bbknn(a.copy(), batch_key="Patient_Batch")
                else:
                    raise ValueError(variant)
                seconds = time.time() - start
                np.save(out / "biological_embedding.npy", np.asarray(z))
                if corrected is not None:
                    np.save(out / "corrected_expression.npy", corrected)
                result = evaluate(a, z, corrected, variant, args.organs, fc, rep, seconds)
                metric_path.write_text(json.dumps(result, indent=2))
                print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
