"""Small scFoundation cell-embedding pilot using the authors' model code."""

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "work" / "scfoundation_deps"),
    str(ROOT / "work" / "gpu_deps"),
    str(ROOT / "work" / "pilot_deps"),
    str(ROOT / "work" / "scFoundation_source" / "model"),
]

import anndata as ad
import numpy as np
import pandas as pd
import torch
from load import gatherData, load_model_frommmf


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cells", type=int, default=20)
    parser.add_argument("--input", default=str(ROOT / "data" / "kang_pilot_500.h5ad"))
    parser.add_argument("--batch-key", default="replicate")
    parser.add_argument("--tag", default=None)
    args = parser.parse_args()
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA PyTorch did not detect the NVIDIA GPU")

    model_dir = ROOT / "work" / "scFoundation_source" / "model"
    checkpoint = model_dir / "models" / "models.ckpt"
    if not checkpoint.exists():
        raise FileNotFoundError(checkpoint)
    gene_table = pd.read_csv(model_dir / "OS_scRNA_gene_index.19264.tsv", sep="\t")
    model_genes = gene_table["gene_name"].tolist()
    if len(model_genes) != 19264 or len(set(model_genes)) != 19264:
        raise ValueError("Unexpected scFoundation gene list")

    source = ad.read_h5ad(args.input)
    if args.cells > source.n_obs:
        raise ValueError(f"Requested {args.cells} cells, input only has {source.n_obs}")
    pilot = source[: args.cells, :].copy()
    if not pilot.var_names.is_unique:
        raise ValueError("Input gene symbols are not unique")
    matched = sum(g in pilot.var_names for g in model_genes)
    if matched == 0:
        raise ValueError("No input genes match the scFoundation gene list")
    print(f"GPU: {torch.cuda.get_device_name(0)}", flush=True)
    print(f"Genes matched: {matched}/{len(model_genes)}", flush=True)

    # The official pipeline pads absent genes with zeros in its fixed gene order.
    # For this small pilot, the dense alignment uses the same order and values.
    source = pilot.X.toarray() if hasattr(pilot.X, "toarray") else np.asarray(pilot.X)
    aligned = np.zeros((pilot.n_obs, len(model_genes)), dtype=np.float32)
    positions = pd.Index(model_genes).get_indexer(pilot.var_names)
    keep = positions >= 0
    aligned[:, positions[keep]] = source[:, keep]
    totals = aligned.sum(axis=1)
    if np.any(totals <= 0):
        raise ValueError("At least one cell has no counts in the model gene list")

    torch.manual_seed(0)
    np.random.seed(0)
    model, config = load_model_frommmf(checkpoint, "cell")
    model.eval()
    torch.cuda.reset_peak_memory_stats()
    embeddings = []
    start = time.perf_counter()
    with torch.inference_mode(), torch.amp.autocast("cuda", dtype=torch.float16):
        for i in range(pilot.n_obs):
            normalized = np.log1p(aligned[i] / totals[i] * 10000)
            # t4 and the log10(total count) token follow get_embedding.py.
            values = np.concatenate((normalized, [4.0, np.log10(totals[i])]))
            expression = torch.as_tensor(values, device="cuda", dtype=torch.float32)[None, :]
            gene_ids = torch.arange(19266, device="cuda")[None, :]
            labels = expression > 0
            x, padding = gatherData(expression, labels, config["pad_token_id"])
            position_ids, _ = gatherData(gene_ids, labels, config["pad_token_id"])
            x = model.token_emb(x.unsqueeze(2), output_weight=0)
            x += model.pos_emb(position_ids)
            hidden = model.encoder(x, padding)
            pooled = torch.cat(
                [
                    hidden[:, -1, :],
                    hidden[:, -2, :],
                    hidden[:, :-2, :].max(dim=1).values,
                    hidden[:, :-2, :].mean(dim=1),
                ],
                dim=1,
            )
            embeddings.append(pooled.float().cpu().numpy()[0])
            if (i + 1) % 100 == 0 or i + 1 == pilot.n_obs:
                print(f"Embedded {i + 1}/{pilot.n_obs} cells", flush=True)

    elapsed = time.perf_counter() - start
    matrix = np.stack(embeddings).astype(np.float32)
    if not np.isfinite(matrix).all():
        raise ValueError("scFoundation produced non-finite embeddings")
    tag = args.tag or str(pilot.n_obs)
    output = ROOT / "work" / f"scfoundation_local_{tag}_embeddings.h5ad"
    ad.AnnData(X=matrix, obs=pilot.obs[["cell_type", args.batch_key]].copy()).write_h5ad(output)
    summary = {
        "model": "scFoundation",
        "input": args.input,
        "cells": pilot.n_obs,
        "embedding_dimension": matrix.shape[1],
        "model_inference_seconds": round(elapsed, 2),
        "peak_gpu_memory_gb": round(torch.cuda.max_memory_allocated() / 2**30, 3),
        "device": torch.cuda.get_device_name(0),
        "genes_matched_to_model": matched,
        "pool_type": "all",
        "target_resolution": "t4",
        "input_normalization": "raw counts to log1p(count/total*10000)",
        "output": str(output),
        "cell_order_matches_input": True,
        "all_values_finite": True,
        "checkpoint_source": "genbio-ai/scFoundation Hugging Face mirror, not independently hash-matched to BioMap SharePoint",
        "note": "Technical embedding pilot, not a cell-type performance benchmark.",
    }
    info = ROOT / "work" / f"scfoundation_local_{tag}_run_info.json"
    info.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
