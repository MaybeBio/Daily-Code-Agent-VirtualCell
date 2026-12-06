"""Run HD-CC-VAE or matched scVI on fixed real-data donor partitions."""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import torch

from real_common import real_input, run_scvi_external, set_seed

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
OLD = BASE / "revision1_final" / "real50k"
SRC = BASE / "revision2_disentangled" / "src"
HD_VARIANTS = ["full", "no_adv", "no_cross_adv", "no_cancer_adv", "no_retention",
               "no_struct", "no_orth", "no_hierarchy", "no_residual", "split_only", "shuffle"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cohort", choices=["validation", "discovery"])
    p.add_argument("method", choices=HD_VARIANTS + ["matched_scvi"])
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--epochs", type=int, default=100)
    p.add_argument("--split-dir", default="")
    p.add_argument("--transductive", action="store_true")
    p.add_argument("--config-json", default="{}")
    p.add_argument("--output", required=True)
    args = p.parse_args()
    config = json.loads(args.config_json)
    input_path = real_input(args.cohort)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    start = time.time()
    if args.method in HD_VARIANTS:
        cmd = [sys.executable, str(SRC / "run_hd_model.py"), str(input_path),
               "--variant", args.method, "--seed", str(args.seed), "--epochs", str(args.epochs),
               "--output", str(out)]
        if not args.transductive:
            split = Path(args.split_dir) if args.split_dir else (
                BASE / "revision2_disentangled" / "real" / args.cohort / "donor_split_seed_0")
            cmd += ["--train-indices", str(split / "train_indices.npy"),
                    "--val-indices", str(split / "val_indices.npy"), "--structure-train-only"]
        for key, value in config.items():
            cmd += ["--" + key.replace("_", "-"), str(value)]
        subprocess.run(cmd, check=True)
    else:
        a = ad.read_h5ad(input_path)
        if args.transductive:
            rng = np.random.default_rng(0)
            order = rng.permutation(a.n_obs)
            n_val = int(0.1 * a.n_obs)
            indices = {"val": order[:n_val], "train": order[n_val:],
                       "test": np.asarray([], dtype=np.int64)}
        else:
            split = Path(args.split_dir) if args.split_dir else (
                BASE / "revision2_disentangled" / "real" / args.cohort / "donor_split_seed_0")
            indices = {part: np.load(split / f"{part}_indices.npy") for part in ["train", "val", "test"]}
        latent, model, history = run_scvi_external(a, indices, seed=args.seed, epochs=args.epochs, **config)
        np.save(out / "shared.npy", latent)
        reference_batch = str(a.obs["Batch"].astype(str).iloc[indices["train"][0]])
        corrected = np.asarray(model.get_normalized_expression(a, library_size=1e4,
                                                               transform_batch=reference_batch))
        np.save(out / "corrected_expression.npy", corrected)
        with (out / "history.json").open("w") as f:
            json.dump(history, f)
        torch.save({"state_dict": model.module.state_dict(), "config": config}, out / "checkpoint.pt")
        metadata = {"variant": "matched_scvi", "seed": args.seed, "seconds": time.time() - start,
                    "config": {"n_latent": 20, "n_layers": 2, "n_hidden": 128,
                               "dropout_rate": 0.1, "lr": 1e-3, "weight_decay": 1e-5, **config},
                    "n_cells": a.n_obs, "n_genes": a.n_vars,
                    "n_parameters": sum(p.numel() for p in model.module.parameters()),
                    "reference_batch": reference_batch,
                    "n_epochs_trained": len(history.get("train_loss_epoch", [])),
                    "transductive": args.transductive}
        (out / "run_metadata.json").write_text(json.dumps(metadata, indent=2))
        print(json.dumps(metadata, indent=2), flush=True)


if __name__ == "__main__":
    set_seed(0)
    main()
