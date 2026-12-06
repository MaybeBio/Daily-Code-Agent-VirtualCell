#!/usr/bin/env python3
"""Train/evaluate a CPU mechanism model, preserving all observations/results."""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import sklearn
import scipy
from sklearn.cluster import AgglomerativeClustering, KMeans
from threadpoolctl import threadpool_limits
import torch
from torch.nn import functional as F

from novae_lab.mini import MiniConfig, MiniNovae, PatchCache, slide_standardize
from novae_lab.metrics import clustering_metrics


@torch.no_grad()
def infer(model: MiniNovae, cache: PatchCache, batch_size: int):
    model.eval()
    model.prototypes.copy_(F.normalize(model.prototypes, dim=1))
    latent = []
    for start in range(0, len(cache.x), batch_size):
        centers = np.arange(start, min(start + batch_size, len(cache.x)))
        latent.append(model.encode(cache.batch(centers)).numpy())
    z = np.concatenate(latent)
    scores = model.projections(torch.from_numpy(z)).numpy()
    return z, scores


def evaluate(model, cache, data, args, phase):
    z, scores = infer(model, cache, args.batch_size)
    normalized = z / np.maximum(1e-8, np.linalg.norm(z, axis=1, keepdims=True))
    common_kmeans = KMeans(n_clusters=args.domains, random_state=0, n_init=10).fit_predict(normalized)
    prototype_groups = AgglomerativeClustering(
        n_clusters=args.domains, metric="cosine", linkage="average"
    ).fit_predict(model.prototypes.detach().numpy())
    leaves = scores.argmax(1)
    prototype_prediction = prototype_groups[leaves]
    label = data["y"]
    slides = data["slide"]
    kmeans_metrics = clustering_metrics(label, common_kmeans, slides, data["edge_index"], args.rare_label, data.get("boundary"))
    prototype_metrics = clustering_metrics(label, prototype_prediction, slides, data["edge_index"], args.rare_label, data.get("boundary"))
    centered = normalized - normalized.mean(0)
    singular_values = np.linalg.svd(centered, compute_uv=False)
    variance_weights = singular_values**2 / max(1e-20, float(np.sum(singular_values**2)))
    entropy = -np.sum(variance_weights * np.log(np.maximum(variance_weights, 1e-20)))
    diagnostics = {
        "embedding_effective_rank": float(np.exp(entropy)),
        "mean_embedding_variance": float(np.var(normalized, axis=0).mean()),
        "used_prototypes": int(len(np.unique(leaves))),
        "prototype_count": model.config.prototypes,
        "largest_prototype_fraction": float(np.bincount(leaves, minlength=model.config.prototypes).max() / len(leaves)),
    }
    np.savez_compressed(
        args.out / f"{phase}_outputs.npz", embedding=z, cosine_scores=scores,
        prediction_kmeans=common_kmeans, prediction_prototype=prototype_prediction,
        prototype_leaves=leaves, prototype_to_domain=prototype_groups,
        y=label, slide=slides, xy=data["xy"],
    )
    return {"kmeans_readout": kmeans_metrics, "prototype_readout": prototype_metrics, "diagnostics": diagnostics}


def run(args):
    start = time.perf_counter()
    args.out.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    threadpool_limits(args.threads)
    np.random.seed(args.seed)
    torch.manual_seed(args.seed)
    torch.use_deterministic_algorithms(True)
    rng = np.random.default_rng(args.seed)
    with np.load(args.dataset, allow_pickle=False) as file:
        data = {k: file[k] for k in file.files}
    for key in ["X", "xy", "slide", "y", "edge_index"]:
        if key not in data:
            raise ValueError(f"dataset missing required key {key!r}")
    slides, mapped_slides = np.unique(data["slide"], return_inverse=True)
    config = MiniConfig(
        embedding_dim=args.width, hidden_dim=args.width, output_dim=args.width,
        num_layers=args.layers, heads=args.heads, prototypes=args.prototypes,
        local_hops=args.local_hops, view_hops=args.view_hops, method=args.method,
        rho=args.rho, sinkhorn_iterations=args.sinkhorn_iterations,
    )
    x = slide_standardize(data["X"], mapped_slides) if args.standardize == "slide" else np.asarray(data["X"], dtype=np.float32)
    cache_start = time.perf_counter()
    cache = PatchCache(x, data["xy"], mapped_slides, data["edge_index"], config)
    cache_seconds = time.perf_counter() - cache_start
    model = MiniNovae(x.shape[1], len(slides), config)
    optimizer = torch.optim.Adam(model.parameters(), lr=args.lr)
    manifest = {
        "experiment_kind": "synthetic_mechanism_model_not_official_foundation_model",
        "reference_version": "Novae v1.0.1 / 7ec930584b422543abd1679fc873e56db6a0c905",
        "dataset": str(args.dataset.resolve()),
        "dataset_sha256": hashlib.sha256(args.dataset.read_bytes()).hexdigest(),
        "arguments": {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
        "model": asdict(config), "parameter_count": sum(p.numel() for p in model.parameters()),
        "n_cells": int(len(x)), "n_genes": int(x.shape[1]), "n_slides": int(len(slides)),
        "valid_training_centers": int(len(cache.valid)),
        "patch_size_mean": float(np.mean([len(v) for v in cache.nodes])),
        "patch_size_max": int(max(len(v) for v in cache.nodes)),
        "cache_seconds": cache_seconds,
        "python": platform.python_version(), "torch": torch.__version__, "device": "cpu",
        "numpy": np.__version__, "scipy": scipy.__version__, "sklearn": sklearn.__version__,
        "warmup": "prototypes frozen for first epoch; support queue active from first batch, matching released v1.0.1 code (paper text differs)",
        "readouts": ["K-means of L2-normalized learned embeddings (common diagnostic)", "nearest learned prototype followed by cosine-average hierarchical merge"],
        "evaluation": "transductive diagnostic; ground truth never used by encoder/training; requested domain count is an oracle evaluation setting",
        "preprocessing": "lognormalized X followed by per-slide gene z-score" if args.standardize == "slide" else "X used without extra standardization",
        "gene_embedding": "random trainable weights; no scGPT initialization",
    }
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    initial = evaluate(model, cache, data, args, "initial")
    history = []
    train_start = time.perf_counter()
    for epoch in range(args.epochs):
        model.train()
        model.prototypes.requires_grad_(epoch >= 1)
        batches = []
        for s in range(len(slides)):
            ids = cache.valid[mapped_slides[cache.valid] == s]
            ids = rng.permutation(ids)
            for i in range(0, len(ids), args.batch_size):
                part = ids[i:i+args.batch_size]
                if len(part) >= 3:
                    batches.append((s, part))
        rng.shuffle(batches)
        if args.max_batches:
            batches = batches[:args.max_batches]
        values = []
        epoch_start = time.perf_counter()
        for s, centers in batches:
            paired = cache.pair_centers(centers, rng)
            view1, view2 = cache.batch(centers, True), cache.batch(paired, True)
            optimizer.zero_grad(set_to_none=True)
            loss, diagnostics = model.loss(view1, view2, s)
            if not torch.isfinite(loss):
                raise RuntimeError("nonfinite training loss")
            loss.backward()
            norm = torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
            if not torch.isfinite(norm):
                raise RuntimeError("nonfinite gradient norm")
            optimizer.step()
            values.append(diagnostics)
        row = {"epoch": epoch + 1, "steps": len(batches), "seconds": time.perf_counter() - epoch_start}
        row.update({k: float(np.mean([v[k] for v in values])) for k in values[0]})
        history.append(row)
        with (args.out / "training.csv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(history[0]))
            writer.writeheader()
            writer.writerows(history)
        print(json.dumps(row), flush=True)
    train_seconds = time.perf_counter() - train_start
    final = evaluate(model, cache, data, args, "final")
    torch.save({"state_dict": model.state_dict(), "config": asdict(config), "n_genes": x.shape[1], "n_slides": len(slides)}, args.out / "model.pt")
    result = {
        "method": args.method, "rho": args.rho, "seed": args.seed,
        "initial": initial, "final": final,
        "runtime_seconds": time.perf_counter() - start,
        "training_seconds": train_seconds, "training_steps": sum(h["steps"] for h in history),
        "status": "completed", "claims_scope": "This small synthetic transductive experiment is not evidence of Novae foundation-model performance on real biological data.",
    }
    (args.out / "metrics.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2), flush=True)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--method", choices=["no_ot", "full_ot", "slide_ot"], default="slide_ot")
    parser.add_argument("--rho", type=float, default=0.3)
    parser.add_argument("--epochs", type=int, default=10)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--max-batches", type=int, default=0, help="Optional smoke-test cap per epoch; 0 visits all training centers")
    parser.add_argument("--width", type=int, default=24)
    parser.add_argument("--layers", type=int, default=2)
    parser.add_argument("--heads", type=int, default=2)
    parser.add_argument("--prototypes", type=int, default=16)
    parser.add_argument("--domains", type=int, default=4)
    parser.add_argument("--rare-label", type=int, default=3)
    parser.add_argument("--local-hops", type=int, default=2)
    parser.add_argument("--view-hops", type=int, default=2)
    parser.add_argument("--sinkhorn-iterations", type=int, default=3)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--standardize", choices=["slide", "none"], default="slide")
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    if args.epochs < 1 or args.batch_size < 3 or args.prototypes < args.domains:
        parser.error("epochs >= 1, batch-size >= 3, and prototypes >= domains are required")
    return args


if __name__ == "__main__":
    run(parse_args())
