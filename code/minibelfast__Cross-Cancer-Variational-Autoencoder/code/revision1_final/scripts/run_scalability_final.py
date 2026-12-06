"""Isolated-process runtime and peak-memory scalability benchmark."""
import os
import sys
import json
import time
import subprocess
import resource
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final/scalability")
BASE.mkdir(parents=True, exist_ok=True)
SOURCE = "/mnt/data3/STrnaseq/script/SCbatch/results_new_cross_cancer_ccvae/integrated_adata_annotated_ccvae.h5ad"
SIZES = [10000, 25000, 50000, 100000, 231209]
METHODS = ["Uncorrected", "Harmony", "BBKNN", "Scanorama", "scVI-default", "CC-VAE", "scPoli"]
EPOCHS = 30


def prepare():
    import scanpy as sc
    from prepare_real import stratified_sample
    adata = sc.read_h5ad(SOURCE)
    adata.obs["Reference_CellType"] = adata.obs["CellType_Broad"].astype(str)
    adata = adata[:, adata.var["highly_variable"]].copy()
    adata.X = adata.layers["counts"].copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    for n in SIZES:
        ids = stratified_sample(adata.obs, n, 0)
        sub = adata[ids].copy()
        sub.write_h5ad(BASE / f"input_{n}.h5ad", compression="gzip")
        print("prepared", n, sub.shape, flush=True)


def worker(n, method):
    import scanpy as sc
    sys.path.insert(0, str(HERE))
    from rigorous_common import (run_ccvae, run_scvi_default, run_scpoli,
        pca_embedding, run_harmony, run_bbknn, run_scanorama)
    adata = sc.read_h5ad(BASE / f"input_{n}.h5ad")
    start = time.time()
    if method == "Uncorrected":
        pca_embedding(adata)
    elif method == "Harmony":
        run_harmony(adata, "Batch")
    elif method == "BBKNN":
        run_bbknn(adata, "Batch")
    elif method == "Scanorama":
        run_scanorama(adata, "Batch")
    elif method == "scVI-default":
        run_scvi_default(adata, "Batch", epochs=EPOCHS, early_stopping=False)
    elif method == "CC-VAE":
        run_ccvae(adata, "Batch", epochs=EPOCHS, early_stopping=False)
    elif method == "scPoli":
        run_scpoli(adata, "Batch", epochs=EPOCHS)
    else:
        raise ValueError(method)
    seconds = time.time() - start
    record = {"n": n, "method": method, "seconds": seconds,
              "peak_gb_including_input": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024,
              "epochs": EPOCHS if method in ["scVI-default", "CC-VAE", "scPoli"] else None,
              "seed": 0, "genes": adata.n_vars}
    print("RESULT_JSON=" + json.dumps(record), flush=True)


def orchestrate():
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = env.get("SCAL_GPU", "1")
    env["OPENBLAS_NUM_THREADS"] = "4"
    env["OMP_NUM_THREADS"] = "4"
    rows = []
    for n in SIZES:
        for method in METHODS:
            print("START", n, method, flush=True)
            try:
                proc = subprocess.run([sys.executable, str(Path(__file__).resolve()), "worker", str(n), method],
                                      env=env, capture_output=True, text=True, timeout=14400)
                lines = [x for x in proc.stdout.splitlines() if x.startswith("RESULT_JSON=")]
                if not lines:
                    raise RuntimeError(proc.stdout[-1000:] + "\n" + proc.stderr[-2000:])
                record = json.loads(lines[-1].split("=", 1)[1])
            except Exception as exc:
                record = {"n": n, "method": method, "error": str(exc)[-4000:]}
                print("FAILED", n, method, exc, flush=True)
            rows.append(record)
            pd.DataFrame(rows).to_csv(BASE / "scalability_metrics.csv", index=False)
    print("SCALABILITY DONE", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "run"
    if mode == "prepare":
        prepare()
    elif mode == "worker":
        worker(int(sys.argv[2]), sys.argv[3])
    else:
        orchestrate()
