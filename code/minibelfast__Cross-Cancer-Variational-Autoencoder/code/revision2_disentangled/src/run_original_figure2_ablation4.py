"""Run at most four HD-CC-VAE ablations with original backbone/training settings."""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scanpy as sc

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
SRC = BASE / "src"
sys.path.insert(0, str(SRC))
from original_evaluation import evaluate_integration_rigorous
from real_common import set_seed

VARIANTS = ["full", "no_adv", "no_hierarchy", "no_residual", "no_struct"]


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
    p.add_argument("--fcs", default="1.2,1.3,1.4,1.5,2.0")
    p.add_argument("--replicates", default="0,1,2")
    args = p.parse_args()
    root = BASE / "original_figure2_ablation4"
    for fc in [float(x) for x in args.fcs.split(",")]:
        for rep in [int(x) for x in args.replicates.split(",")]:
            input_path = BASE / "original_figure2_grid" / "data" / f"organs_{args.organs}_fc_{fc}_rep_{rep}.h5ad"
            a = sc.read_h5ad(input_path)
            for variant in VARIANTS:
                out = root / "runs" / f"organs_{args.organs}_fc_{fc}_rep_{rep}" / variant
                metric_path = out / "metrics.json"
                if metric_path.exists():
                    continue
                out.mkdir(parents=True, exist_ok=True)
                start = time.time()
                # Original CC-VAE backbone/training schedule plus original auxiliary weights.
                cmd = [sys.executable, str(SRC / "run_hd_model.py"), str(input_path),
                       "--variant", variant, "--seed", str(rep), "--epochs", "150", "--patience", "20",
                       "--adv-weight", "0.1", "--cross-adv-weight", "0.1",
                       "--cancer-adv-weight", "0.1", "--retention-weight", "0.1",
                       "--struct-weight", "0.1", "--orth-weight", "0.01",
                       "--residual-scale", "0.2", "--residual-l2-weight", "0.0001",
                       "--lr", "0.001", "--weight-decay", "0.00001", "--output", str(out)]
                subprocess.run(cmd, check=True)
                seconds = time.time() - start
                z = np.concatenate([np.load(out / "shared.npy"), np.load(out / "cancer.npy")], axis=1)
                corrected = np.load(out / "corrected_expression.npy")
                np.save(out / "biological_embedding.npy", z)
                result = evaluate(a, z, corrected, variant, args.organs, fc, rep, seconds)
                metric_path.write_text(json.dumps(result, indent=2))
                print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
