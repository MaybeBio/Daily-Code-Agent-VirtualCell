"""Run official scGPT/Geneformer models on the original FC/organ grid and evaluate scIB."""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import scanpy as sc

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
SRC = BASE / "src"
OLD = BASE.parent / "revision1_final" / "scripts"
sys.path.insert(0, str(SRC)); sys.path.insert(0, str(OLD))
from foundation_models import scgpt_embedding, geneformer_embedding
from original_evaluation import evaluate_integration_rigorous
from rigorous_common import evaluate_embedding
from real_common import set_seed


def evaluate_all(a, z, corrected, variant, organs, fc, rep, seconds):
    work = a.copy()
    work.obsm["X_emb"] = np.asarray(z)
    work.X = np.asarray(corrected)
    sc.pp.normalize_total(work, target_sum=1e4)
    sc.pp.log1p(work)
    set_seed(rep)
    original = evaluate_integration_rigorous(work, "X_emb", label_key="Detailed_Subtype",
                                              batch_key="Patient_Batch")
    meta = a.obs.copy()
    scib, per = evaluate_embedding(z, meta, "original_simulation", variant, k=15)
    original.update({f"scib_{k}": v for k, v in scib.items() if k not in ["cohort", "method", "n_cells", "dim"]})
    original.update({"variant": variant, "organs": organs, "fc": fc, "replicate": rep,
                     "seconds": seconds, "n_cells": a.n_obs, "n_genes": a.n_vars})
    return original, per


def main():
    p = argparse.ArgumentParser()
    p.add_argument("model", choices=["scgpt", "geneformer"])
    p.add_argument("--organs", type=int, choices=[2, 3, 4], required=True)
    p.add_argument("--fcs", default="1.2,1.3,1.4,1.5,2.0")
    p.add_argument("--replicates", default="0,1,2")
    args = p.parse_args()
    root = BASE / "original_figure2_foundation"
    for fc in [float(x) for x in args.fcs.split(",")]:
        for rep in [int(x) for x in args.replicates.split(",")]:
            input_path = BASE / "original_figure2_grid" / "data" / f"organs_{args.organs}_fc_{fc}_rep_{rep}.h5ad"
            a = sc.read_h5ad(input_path)
            out = root / "runs" / f"organs_{args.organs}_fc_{fc}_rep_{rep}" / args.model
            out.mkdir(parents=True, exist_ok=True)
            metric_path = out / "metrics.json"
            if metric_path.exists():
                continue
            start = time.time()
            if args.model == "scgpt":
                z = scgpt_embedding(a, batch_size=64)
            else:
                z = geneformer_embedding(a, out / "extraction", forward_batch_size=8)
            seconds = time.time() - start
            np.save(out / "biological_embedding.npy", z)
            # scIB uses the latent embedding; original DEG-F1 uses normalized counts for non-generative models.
            result, per = evaluate_all(a, z, a.layers["counts"], args.model,
                                       args.organs, fc, rep, seconds)
            per.to_csv(out / "scib_stratified_metrics.csv", index=False)
            metric_path.write_text(json.dumps(result, indent=2))
            print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
