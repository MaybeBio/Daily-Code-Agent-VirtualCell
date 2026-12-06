"""Run one hierarchical disentangled CC-VAE variant on an existing AnnData file."""
import argparse
import copy
import json
import os
import time
import resource
from pathlib import Path

import anndata as ad
import numpy as np
import torch

from hd_ccvae import HDConfig, HDCCVAE, train_model, raw_expression_neighbors


def get_args():
    p = argparse.ArgumentParser()
    p.add_argument("input")
    p.add_argument("--batch-key", default="Batch")
    p.add_argument("--cancer-key", default="Cancer_Type")
    p.add_argument("--counts-layer", default="counts")
    p.add_argument("--variant", default="full",
                   choices=["full", "no_adv", "no_cross_adv", "no_cancer_adv", "no_retention",
                            "no_struct", "no_orth", "no_hierarchy", "no_residual", "split_only", "shuffle"])
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--epochs", type=int, default=100)
    p.add_argument("--patience", type=int, default=20)
    p.add_argument("--batch-size", type=int, default=128)
    p.add_argument("--shared-dim", type=int, default=14)
    p.add_argument("--cancer-dim", type=int, default=3)
    p.add_argument("--sample-dim", type=int, default=3)
    p.add_argument("--lr", type=float, default=1e-3)
    p.add_argument("--weight-decay", type=float, default=1e-5)
    p.add_argument("--adv-weight", type=float, default=5.0)
    p.add_argument("--cross-adv-weight", type=float, default=5.0)
    p.add_argument("--cancer-adv-weight", type=float, default=5.0)
    p.add_argument("--retention-weight", type=float, default=20.0)
    p.add_argument("--struct-weight", type=float, default=0.1)
    p.add_argument("--orth-weight", type=float, default=0.01)
    p.add_argument("--residual-scale", type=float, default=0.2)
    p.add_argument("--residual-l2-weight", type=float, default=0.0001)
    p.add_argument("--residual-warmup-epochs", type=int, default=20)
    p.add_argument("--kl-warmup-epochs", type=int, default=400)
    p.add_argument("--structure-train-only", action="store_true")
    p.add_argument("--train-indices", default="")
    p.add_argument("--val-indices", default="")
    p.add_argument("--output", required=True)
    p.add_argument("--skip-expression", action="store_true")
    return p.parse_args()


def main():
    args = get_args()
    np.random.seed(args.seed)
    torch.manual_seed(args.seed)
    torch.cuda.manual_seed_all(args.seed)
    a = ad.read_h5ad(args.input)
    X = a.layers[args.counts_layer]
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    X = np.asarray(X, dtype=np.float32)
    batches = a.obs[args.batch_key].astype(str)
    cancers = a.obs[args.cancer_key].astype(str)
    batch_levels = sorted(batches.unique().tolist())
    cancer_levels = sorted(cancers.unique().tolist())
    batch_map = {v: i for i, v in enumerate(batch_levels)}
    cancer_map = {v: i for i, v in enumerate(cancer_levels)}
    batch = batches.map(batch_map).to_numpy(dtype=np.int64)
    cancer = cancers.map(cancer_map).to_numpy(dtype=np.int64)
    if args.variant == "shuffle":
        batch = np.random.default_rng(args.seed).permutation(batch)
    cfg = HDConfig(n_input=a.n_vars, n_batches=len(batch_levels), n_cancers=len(cancer_levels),
                   shared_dim=args.shared_dim, cancer_dim=args.cancer_dim, sample_dim=args.sample_dim,
                   adv_weight=args.adv_weight, struct_weight=args.struct_weight,
                   cancer_adv_weight=args.cancer_adv_weight, retention_weight=args.retention_weight,
                   cross_adv_weight=args.cross_adv_weight,
                   orth_weight=args.orth_weight,
                   hierarchical_prior=args.variant not in ("no_hierarchy", "split_only"),
                   residual_scale=args.residual_scale, residual_l2_weight=args.residual_l2_weight,
                   residual_warmup_epochs=args.residual_warmup_epochs,
                   kl_warmup_epochs=args.kl_warmup_epochs,
                   structure_train_only=args.structure_train_only)
    if args.variant in ("no_adv", "split_only"):
        cfg.adv_weight = 0.0
        cfg.cross_adv_weight = 0.0
        cfg.cancer_adv_weight = 0.0
        cfg.retention_weight = 0.0
    if args.variant == "no_cross_adv":
        cfg.cross_adv_weight = 0.0
    if args.variant == "no_cancer_adv":
        cfg.cancer_adv_weight = 0.0
    if args.variant == "no_retention":
        cfg.retention_weight = 0.0
    if args.variant == "no_residual":
        cfg.residual_scale = 0.0
        cfg.residual_l2_weight = 0.0
    if args.variant in ("no_struct", "split_only"):
        cfg.struct_weight = 0.0
    if args.variant in ("no_orth", "split_only"):
        cfg.orth_weight = 0.0
    train_indices = np.load(args.train_indices) if args.train_indices else None
    val_indices = np.load(args.val_indices) if args.val_indices else None
    neighbor_batch_key = args.batch_key
    if args.variant == "shuffle":
        neighbor_batch_key = "_HD_shuffled_batch"
        a.obs[neighbor_batch_key] = [batch_levels[i] for i in batch]
    edges, edge_weights = raw_expression_neighbors(a, batch_key=neighbor_batch_key, n_neighbors=10, seed=args.seed)
    model = HDCCVAE(cfg)
    start = time.time()
    model, history, best = train_model(model, X, batch, cancer, edges, cfg, edge_weights,
                                       epochs=args.epochs, batch_size=args.batch_size,
                                       lr=args.lr, weight_decay=args.weight_decay,
                                       patience=args.patience, train_indices=train_indices,
                                       val_indices=val_indices, log_every=5)
    seconds = time.time() - start
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    latents = model.get_latent(torch.from_numpy(X), torch.from_numpy(batch), torch.from_numpy(cancer))
    for name, values in latents.items():
        np.save(out / f"{name}.npy", values)
    if not args.skip_expression:
        corrected = model.get_expression(torch.from_numpy(X), torch.from_numpy(batch), corrected=True,
                                         cancer_idx=torch.from_numpy(cancer))
        full = model.get_expression(torch.from_numpy(X), torch.from_numpy(batch), corrected=False,
                                    cancer_idx=torch.from_numpy(cancer))
        np.save(out / "corrected_expression.npy", corrected)
        np.save(out / "full_expression.npy", full)
    with (out / "history.json").open("w") as f:
        json.dump(history, f, indent=2)
    torch.save({"state_dict": model.state_dict(), "config": cfg.__dict__,
                "batch_levels": batch_levels, "cancer_levels": cancer_levels}, out / "checkpoint.pt")
    metadata = {"variant": args.variant, "seed": args.seed, "seconds": seconds,
                "best": {k: v for k, v in best.items() if k != "state"},
                "config": cfg.__dict__, "input": os.path.abspath(args.input),
                "n_cells": a.n_obs, "n_genes": a.n_vars, "batch_levels": batch_levels,
                "cancer_levels": cancer_levels, "n_parameters": sum(p.numel() for p in model.parameters()),
                "n_trainable_parameters": sum(p.numel() for p in model.parameters() if p.requires_grad),
                "peak_cpu_gb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
                "peak_gpu_gb": torch.cuda.max_memory_allocated() / 1e9 if torch.cuda.is_available() else 0.0}
    with (out / "run_metadata.json").open("w") as f:
        json.dump(metadata, f, indent=2)
    print(json.dumps(metadata, indent=2), flush=True)


if __name__ == "__main__":
    main()
