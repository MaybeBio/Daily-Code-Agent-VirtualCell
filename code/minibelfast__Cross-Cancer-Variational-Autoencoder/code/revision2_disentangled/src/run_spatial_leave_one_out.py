"""Leave-one-slide-out HD-CC-VAE and matched-scVI spatial training."""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import torch

from real_common import run_scvi_external

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
INPUT = BASE / "revision1_final" / "spatial" / "spatial_adata.h5ad"
OUT = BASE / "revision2_disentangled" / "spatial" / "leave_one_out"
SRC = BASE / "revision2_disentangled" / "src"


def slide_split(a, target, seed=0):
    slides = sorted(a.obs["slide"].astype(str).unique())
    cancers = a.obs["Cancer_Type"].astype(str)
    target_cancer = cancers[a.obs["slide"] == target].iloc[0]
    paired = [s for s in slides if s != target and
              target_cancer in set(cancers[a.obs["slide"] == s])]
    if len(paired) != 1:
        raise ValueError(f"Expected one paired training slide for {target}, got {paired}")
    candidates = [s for s in slides if s not in [target] + paired]
    val = candidates[(slides.index(target) + seed) % len(candidates)]
    test = np.flatnonzero(a.obs["slide"].astype(str).values == target)
    val_idx = np.flatnonzero(a.obs["slide"].astype(str).values == val)
    train = np.flatnonzero(~a.obs["slide"].astype(str).isin([target, val]).values)
    return {"train": train, "val": val_idx, "test": test}, val, paired[0]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("family", choices=["hd", "scvi"])
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--epochs", type=int, default=100)
    p.add_argument("--config-json", default="{}")
    args = p.parse_args()
    config = json.loads(args.config_json)
    a = ad.read_h5ad(INPUT)
    root = OUT / args.family
    root.mkdir(parents=True, exist_ok=True)
    for target in sorted(a.obs["slide"].astype(str).unique()):
        out = root / target
        out.mkdir(exist_ok=True)
        indices, val, paired = slide_split(a, target, args.seed)
        split_record = {"target": target, "validation_slide": val, "paired_training_slide": paired,
                        "seed": args.seed, "n_train": len(indices["train"]),
                        "n_val": len(indices["val"]), "n_test": len(indices["test"])}
        (out / "split.json").write_text(json.dumps(split_record, indent=2))
        pd.DataFrame({"index": np.concatenate(list(indices.values())),
                      "partition": np.concatenate([[k] * len(v) for k, v in indices.items()])}).to_csv(
            out / "split_indices.csv", index=False)
        if (out / "shared.npy").exists() and (out / "run_metadata.json").exists():
            print(f"SKIP {target}", flush=True)
            continue
        start = time.time()
        if args.family == "hd":
            split_dir = out / "arrays"
            split_dir.mkdir(exist_ok=True)
            for part, idx in indices.items():
                np.save(split_dir / f"{part}.npy", idx)
            cmd = [sys.executable, str(SRC / "run_hd_model.py"), str(INPUT), "--variant", "full",
                   "--seed", str(args.seed), "--epochs", str(args.epochs),
                   "--train-indices", str(split_dir / "train.npy"),
                   "--val-indices", str(split_dir / "val.npy"), "--structure-train-only",
                   "--output", str(out)]
            for key, value in config.items():
                cmd += ["--" + key.replace("_", "-"), str(value)]
            subprocess.run(cmd, check=True)
        else:
            latent, model, history = run_scvi_external(a, indices, seed=args.seed,
                                                        epochs=args.epochs, **config)
            np.save(out / "shared.npy", latent)
            (out / "history.json").write_text(json.dumps(history))
            torch.save({"state_dict": model.module.state_dict(), "config": config}, out / "checkpoint.pt")
            metadata = {"variant": "matched_scvi", "seed": args.seed,
                        "seconds": time.time() - start, "config": config,
                        "n_cells": a.n_obs, "n_genes": a.n_vars,
                        "n_parameters": sum(p.numel() for p in model.module.parameters())}
            (out / "run_metadata.json").write_text(json.dumps(metadata, indent=2))
        print(f"DONE {args.family} {target}", flush=True)


if __name__ == "__main__":
    main()
