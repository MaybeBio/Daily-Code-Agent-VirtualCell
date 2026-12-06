"""Isolated fixed-budget HD/scVI scalability measurements on identical integer-count cells."""
import argparse
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import torch

from real_common import run_scvi_external

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
ROOT = BASE / "revision2_disentangled" / "scalability"
SOURCE = BASE / "results_new_cross_cancer_ccvae" / "integrated_adata_annotated_ccvae.h5ad"
VALID = BASE / "revision2_disentangled" / "real" / "validation" / "validation_zinb_valid.h5ad"
SIZES = [10000, 25000, 50000, 100000, 200000]


def prepare():
    data = ROOT / "data"
    data.mkdir(parents=True, exist_ok=True)
    full = data / "non_crc_full.h5ad"
    if not full.exists():
        valid = ad.read_h5ad(VALID, backed="r")
        source = ad.read_h5ad(SOURCE, backed="r")
        keep = np.flatnonzero(source.obs["Cancer_Type"].astype(str).values != "CRC")
        var_idx = source.var_names.get_indexer(valid.var_names)
        a = source[keep, var_idx].to_memory()
        a.write_h5ad(full, compression="gzip")
    a = ad.read_h5ad(full, backed="r")
    for size in SIZES:
        out = data / f"cells_{size}.h5ad"
        if out.exists():
            continue
        if size > a.n_obs:
            continue
        rng = np.random.default_rng(0)
        idx = np.sort(rng.choice(a.n_obs, size=size, replace=False))
        sub = a[idx].to_memory()
        sub.write_h5ad(out, compression="gzip")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("family", choices=["hd", "scvi"])
    p.add_argument("--epochs", type=int, default=5)
    p.add_argument("--force", action="store_true")
    args = p.parse_args()
    prepare()
    for size in SIZES:
        input_path = ROOT / "data" / f"cells_{size}.h5ad"
        if not input_path.exists():
            continue
        out = ROOT / args.family / f"cells_{size}"
        out.mkdir(parents=True, exist_ok=True)
        metadata_path = out / "run_metadata.json"
        if metadata_path.exists() and not args.force:
            print(f"SKIP {args.family} {size}", flush=True)
            continue
        if args.family == "hd":
            cmd = [sys.executable, str(BASE / "revision2_disentangled" / "src" / "run_hd_model.py"),
                   str(input_path), "--variant", "full", "--seed", "0", "--epochs", str(args.epochs),
                   "--adv-weight", "1", "--cross-adv-weight", "1", "--cancer-adv-weight", "1",
                   "--retention-weight", "5", "--skip-expression", "--output", str(out)]
            subprocess.run(cmd, check=True)
            metadata = json.loads(metadata_path.read_text())
            metadata["epochs"] = args.epochs
            metadata_path.write_text(json.dumps(metadata, indent=2))
        else:
            a = ad.read_h5ad(input_path)
            order = np.random.default_rng(0).permutation(a.n_obs)
            n_val = int(0.1 * a.n_obs)
            indices = {"val": order[:n_val], "train": order[n_val:], "test": np.asarray([], dtype=np.int64)}
            start = time.time()
            z, model, history = run_scvi_external(a, indices, seed=0, epochs=args.epochs, lr=0.002)
            seconds = time.time() - start
            np.save(out / "shared.npy", z)
            metadata = {"variant": "matched_scvi", "seed": 0, "seconds": seconds,
                        "n_cells": a.n_obs, "n_genes": a.n_vars, "epochs": args.epochs,
                        "peak_cpu_gb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
                        "peak_gpu_gb": torch.cuda.max_memory_allocated() / 1e9 if torch.cuda.is_available() else 0.0,
                        "n_parameters": sum(p.numel() for p in model.module.parameters())}
            metadata_path.write_text(json.dumps(metadata, indent=2))
        print(f"DONE {args.family} {size}", flush=True)
    rows = []
    for path in sorted((ROOT / args.family).glob("cells_*/run_metadata.json")):
        rows.append(json.loads(path.read_text()))
    (ROOT / f"{args.family}_scalability.json").write_text(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
