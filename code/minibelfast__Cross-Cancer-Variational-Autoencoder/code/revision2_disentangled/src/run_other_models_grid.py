"""Run Seurat v5 RPCA, scANVI, or scPoli on the original FC/organ grid."""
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
OLD = BASE.parent / "revision1_final" / "scripts"
sys.path.insert(0, str(SRC)); sys.path.insert(0, str(OLD))
from run_foundation_grid import evaluate_all
from real_common import set_seed


def main():
    p = argparse.ArgumentParser()
    p.add_argument("model", choices=["seurat", "scanvi", "scpoli"])
    p.add_argument("--organs", type=int, choices=[2, 3, 4], required=True)
    p.add_argument("--fcs", default="1.2,1.3,1.4,1.5,2.0")
    p.add_argument("--replicates", default="0,1,2")
    args = p.parse_args()
    root = BASE / "original_figure2_other_models"
    for fc in [float(x) for x in args.fcs.split(",")]:
        for rep in [int(x) for x in args.replicates.split(",")]:
            input_path = BASE / "original_figure2_grid" / "data" / f"organs_{args.organs}_fc_{fc}_rep_{rep}.h5ad"
            a = sc.read_h5ad(input_path)
            variant = {"seurat": "seurat_v5", "scanvi": "scANVI", "scpoli": "scPoli"}[args.model]
            out = root / "runs" / f"organs_{args.organs}_fc_{fc}_rep_{rep}" / variant
            out.mkdir(parents=True, exist_ok=True)
            metric_path = out / "metrics.json"
            if metric_path.exists():
                continue
            start = time.time()
            set_seed(rep)
            if args.model == "seurat":
                from prepare_real import export_seurat
                a.obs["CellType_Broad"] = a.obs["BroadType"].astype(str)
                seurat_input = out / "seurat_input"
                export_seurat(a, seurat_input)
                subprocess.run(["Rscript", str(SRC / "seurat_grid.R"), str(seurat_input)],
                               check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                z = pd.read_csv(seurat_input / "seurat_rpca_embedding.csv", index_col=0).loc[a.obs_names].values
            else:
                from rigorous_common import run_scanvi, run_scpoli
                if args.model == "scanvi":
                    z, model = run_scanvi(a.copy(), "Batch", "BroadType", epochs=100, seed=rep)
                else:
                    z, model = run_scpoli(a.copy(), "Batch", epochs=100, seed=rep)
            seconds = time.time() - start
            np.save(out / "biological_embedding.npy", np.asarray(z))
            result, per = evaluate_all(a, z, a.layers["counts"], variant,
                                       args.organs, fc, rep, seconds)
            per.to_csv(out / "scib_stratified_metrics.csv", index=False)
            metric_path.write_text(json.dumps(result, indent=2))
            print(json.dumps(result), flush=True)


if __name__ == "__main__":
    import pandas as pd
    main()
