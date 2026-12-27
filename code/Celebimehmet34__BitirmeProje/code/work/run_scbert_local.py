"""scBERT pretrained cell-representation pilot on a fixed 16,906-gene panel."""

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
    str(ROOT / "work" / "scBERT_source"),
]

import anndata as ad
import numpy as np
import torch
from performer_pytorch import PerformerLM


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cells", type=int, default=20)
    parser.add_argument("--input", default=str(ROOT / "data" / "kang_pilot_500.h5ad"))
    parser.add_argument("--batch-key", default="replicate")
    parser.add_argument("--tag", default=None)
    parser.add_argument("--batch-size", type=int, default=4)
    args = parser.parse_args()
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA PyTorch did not detect the NVIDIA GPU")
    assets = ROOT / "work" / "scBERT_assets"
    reference = ad.read_h5ad(assets / "Neurips_scbert_300.h5ad", backed="r")
    model_genes = reference.var_names.tolist()
    reference.file.close()
    if len(model_genes) != 16906 or len(set(model_genes)) != 16906:
        raise ValueError("Unexpected scBERT gene panel")
    source_adata = ad.read_h5ad(args.input)
    if args.cells > source_adata.n_obs:
        raise ValueError(f"Requested {args.cells} cells, input only has {source_adata.n_obs}")
    pilot = source_adata[: args.cells, :].copy()
    if not pilot.var_names.is_unique:
        raise ValueError("Input gene symbols are not unique")
    positions = {gene: i for i, gene in enumerate(model_genes)}
    source_cols = [i for i, gene in enumerate(pilot.var_names) if gene in positions]
    target_cols = [positions[pilot.var_names[i]] for i in source_cols]
    if not source_cols:
        raise ValueError("No input genes match the scBERT panel")
    print(f"GPU: {torch.cuda.get_device_name(0)}", flush=True)
    print(f"Genes matched: {len(source_cols)}/{len(model_genes)}", flush=True)
    source = pilot.X.toarray() if hasattr(pilot.X, "toarray") else np.asarray(pilot.X)
    aligned = np.zeros((pilot.n_obs, len(model_genes)), dtype=np.float32)
    aligned[:, target_cols] = source[:, source_cols]
    totals = aligned.sum(axis=1)
    if np.any(totals <= 0):
        raise ValueError("At least one cell has no counts in the scBERT gene panel")
    # Official preprocess.py: normalize_total(1e4), then log1p(base=2).
    normalized = np.log1p(aligned / totals[:, None] * 10000) / np.log(2)
    # Official inference code clips to CLASS-2 (=5) and casts to long.
    tokens = np.minimum(normalized, 5).astype(np.int64)

    # The official positional embedding loader uses a relative path. Point that
    # one load to the downloaded file; the checkpoint then overwrites its weights.
    checkpoint = torch.load(assets / "panglao_pretrain.pth", map_location="cpu", weights_only=True)
    gene2vec = np.load(assets / "gene2vec_16906.npy")
    checkpoint_pos = checkpoint["model_state_dict"]["pos_emb.emb.weight"].numpy()
    if gene2vec.shape != (16906, 200) or not np.array_equal(checkpoint_pos[:-1], gene2vec):
        raise ValueError("scBERT positional vectors do not match the checkpoint")
    original_load = np.load
    try:
        np.load = lambda path, *a, **kw: original_load(
            assets / "gene2vec_16906.npy" if str(path).endswith("gene2vec_16906.npy") else path,
            *a,
            **kw,
        )
        model = PerformerLM(
            num_tokens=7,
            dim=200,
            depth=6,
            max_seq_len=16907,
            heads=10,
            local_attn_heads=0,
            g2v_position_emb=True,
        )
    finally:
        np.load = original_load
    model.load_state_dict(checkpoint["model_state_dict"])
    model = model.eval().to("cuda")
    del checkpoint
    torch.cuda.reset_peak_memory_stats()

    outputs_mean_all = []
    outputs_mean_detected = []
    outputs_max = []
    start = time.perf_counter()
    with torch.inference_mode():
        for start_idx in range(0, len(tokens), args.batch_size):
            batch_rows = tokens[start_idx : start_idx + args.batch_size]
            batch_ids = np.concatenate([batch_rows, np.zeros((len(batch_rows), 1), dtype=np.int64)], axis=1)
            ids = torch.as_tensor(batch_ids, device="cuda")
            encoded = model(ids, return_encodings=True)
            # The upstream model has no trained CLS cell vector. Save multiple
            # transparent pooling choices so their effect can be measured.
            gene_hidden = encoded[:, :-1, :]
            outputs_mean_all.extend(gene_hidden.mean(dim=1).float().cpu().numpy())
            outputs_max.extend(gene_hidden.max(dim=1).values.float().cpu().numpy())
            for b_i, row in enumerate(batch_rows):
                detected = torch.as_tensor(row > 0, device="cuda")
                outputs_mean_detected.append(
                    gene_hidden[b_i, detected, :].mean(dim=0).float().cpu().numpy()
                )
            done = min(start_idx + len(batch_rows), pilot.n_obs)
            if done % 100 == 0 or done == pilot.n_obs:
                print(f"Embedded {done}/{pilot.n_obs} cells", flush=True)
    elapsed = time.perf_counter() - start
    matrix_mean_all = np.stack(outputs_mean_all).astype(np.float32)
    matrix_mean_detected = np.stack(outputs_mean_detected).astype(np.float32)
    matrix_max = np.stack(outputs_max).astype(np.float32)
    if not all(np.isfinite(x).all() for x in (matrix_mean_all, matrix_mean_detected, matrix_max)):
        raise ValueError("scBERT produced non-finite embeddings")
    tag = args.tag or str(pilot.n_obs)
    output = ROOT / "work" / f"scbert_local_{tag}_embeddings.h5ad"
    result = ad.AnnData(X=matrix_mean_all, obs=pilot.obs[["cell_type", args.batch_key]].copy())
    result.obsm["X_scbert_mean_detected"] = matrix_mean_detected
    result.obsm["X_scbert_max"] = matrix_max
    result.write_h5ad(output)
    summary = {
        "model": "scBERT pretrained Panglao",
        "input": args.input,
        "cells": pilot.n_obs,
        "embedding_dimension": matrix_mean_all.shape[1],
        "model_inference_seconds": round(elapsed, 2),
        "peak_gpu_memory_gb": round(torch.cuda.max_memory_allocated() / 2**30, 3),
        "device": torch.cuda.get_device_name(0),
        "genes_matched_to_model": len(source_cols),
        "normalization": "normalize_total(10000), log1p(base=2), clip at 5, cast to integer",
        "pooling_variants": ["mean across all genes", "mean across detected genes", "max across all genes"],
        "output": str(output),
        "cell_order_matches_input": True,
        "all_values_finite": True,
        "checkpoint_source": "GlyGen public mirror; matches official Weixin filename and byte count",
        "gene_order_source": "Neurips_scbert_300.h5ad; its 16,906 gene order was checked against Panglao H5AD var_names",
        "note": "Technical representation pilot; pooling remains a sensitivity choice because original scBERT fine-tunes a supervised head over all genes.",
    }
    info = ROOT / "work" / f"scbert_local_{tag}_run_info.json"
    info.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
