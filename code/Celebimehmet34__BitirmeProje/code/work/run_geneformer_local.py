"""Geneformer V2 104M cell-embedding pilot on the local NVIDIA GPU."""

import argparse
import json
from pathlib import Path
import pickle
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "work" / "pilot_deps"))
sys.path.insert(0, str(ROOT / "work" / "gpu_deps"))

import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch


def prepare_tokens(adata, dict_dir):
    with (dict_dir / "token_dictionary_gc104M.pkl").open("rb") as f:
        tokens = pickle.load(f)
    with (dict_dir / "gene_median_dictionary_gc104M.pkl").open("rb") as f:
        medians = pickle.load(f)
    with (dict_dir / "ensembl_mapping_dict_gc104M.pkl").open("rb") as f:
        mapping = pickle.load(f)

    original_ids = adata.var["ensembl_id"].tolist()
    canonical = [mapping.get(gene) if isinstance(gene, str) else None for gene in original_ids]
    selected = [i for i, gene in enumerate(canonical) if gene in tokens and gene in medians]
    unique_ids = list(dict.fromkeys(canonical[i] for i in selected))
    new_index = {gene: i for i, gene in enumerate(unique_ids)}
    old_to_new = np.full(adata.n_vars, -1, dtype=np.int32)
    for i in selected:
        old_to_new[i] = new_index[canonical[i]]

    original = adata.X.tocoo()
    keep = old_to_new[original.col] >= 0
    collapsed = sp.coo_matrix(
        (original.data[keep], (original.row[keep], old_to_new[original.col[keep]])),
        shape=(adata.n_obs, len(unique_ids)),
    ).tocsr()
    collapsed.sum_duplicates()
    token_ids = np.asarray([tokens[g] for g in unique_ids], dtype=np.int64)
    median_values = np.asarray([medians[g] for g in unique_ids], dtype=np.float64)
    total_counts = adata.obs["n_counts"].to_numpy(dtype=np.float64)
    if np.any(total_counts <= 0) or np.any(median_values <= 0):
        raise ValueError("Geneformer normalization requires positive totals and medians")

    sequences = []
    for i in range(adata.n_obs):
        row = collapsed.getrow(i)
        values = row.data / total_counts[i] * 10_000 / median_values[row.indices]
        ranked = token_ids[row.indices[np.argsort(-values)]]
        ranked = ranked[:4094]  # V2 reserves slots for CLS and EOS.
        seq = np.concatenate(([tokens["<cls>"]], ranked, [tokens["<eos>"]]))
        if len(seq) <= 2:
            raise ValueError(f"Cell {i} has no genes in the Geneformer vocabulary")
        sequences.append(seq)
    stats = {
        "source_genes": adata.n_vars,
        "genes_matching_token_and_median_dictionaries": len(selected),
        "unique_canonical_genes": len(unique_ids),
        "min_sequence_length": min(map(len, sequences)),
        "max_sequence_length": max(map(len, sequences)),
    }
    return sequences, stats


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
    print("GPU:", torch.cuda.get_device_name(0), flush=True)
    torch.manual_seed(42)
    np.random.seed(42)
    source = ad.read_h5ad(args.input)
    if args.cells > source.n_obs:
        raise ValueError(f"Requested {args.cells} cells, input only has {source.n_obs}")
    pilot = source[: args.cells, :].copy()
    model_root = ROOT / "work" / "geneformer_v2_104m"
    sequences, stats = prepare_tokens(pilot, model_root / "geneformer")
    print("Tokenization:", stats, flush=True)

    with (model_root / "geneformer" / "token_dictionary_gc104M.pkl").open("rb") as f:
        pad_id = pickle.load(f)["<pad>"]

    from transformers import BertForMaskedLM

    model = BertForMaskedLM.from_pretrained(
        model_root / "Geneformer-V2-104M",
        output_hidden_states=True,
    ).eval().to("cuda")
    print("Model loaded on GPU.", flush=True)
    torch.cuda.reset_peak_memory_stats()
    embeddings = [None] * len(sequences)
    order = sorted(range(len(sequences)), key=lambda idx: len(sequences[idx]))
    started = time.perf_counter()
    with torch.inference_mode(), torch.amp.autocast("cuda", dtype=torch.float16):
        done = 0
        for start in range(0, len(order), args.batch_size):
            batch_indices = order[start : start + args.batch_size]
            max_len = max(len(sequences[idx]) for idx in batch_indices)
            b_ids = np.full((len(batch_indices), max_len), pad_id, dtype=np.int64)
            b_mask = np.zeros((len(batch_indices), max_len), dtype=np.int64)
            for row_i, orig_idx in enumerate(batch_indices):
                seq = sequences[orig_idx]
                b_ids[row_i, : len(seq)] = seq
                b_mask[row_i, : len(seq)] = 1
            ids = torch.as_tensor(b_ids, dtype=torch.long, device="cuda")
            mask = torch.as_tensor(b_mask, dtype=torch.long, device="cuda")
            result = model.bert(input_ids=ids, attention_mask=mask)
            cls_vecs = result.last_hidden_state[:, 0, :].float().cpu().numpy()
            for row_i, orig_idx in enumerate(batch_indices):
                embeddings[orig_idx] = cls_vecs[row_i]
            done += len(batch_indices)
            if done % 100 == 0 or done == len(sequences):
                print(f"Embedded {done}/{len(sequences)} cells", flush=True)
    elapsed = time.perf_counter() - started
    matrix = np.stack(embeddings).astype(np.float32)
    if not np.isfinite(matrix).all():
        raise ValueError("Geneformer produced non-finite embeddings")
    tag = args.tag or str(args.cells)
    output = ROOT / "work" / f"geneformer_local_{tag}_embeddings.h5ad"
    ad.AnnData(X=matrix, obs=pilot.obs[["cell_type", args.batch_key]].copy()).write_h5ad(output)
    summary = {
        "model": "Geneformer-V2-104M",
        "input": args.input,
        "cells": args.cells,
        "embedding_dimension": matrix.shape[1],
        "seconds": round(elapsed, 2),
        "peak_gpu_gb": round(torch.cuda.max_memory_allocated() / 2**30, 3),
        "output": str(output),
        **stats,
    }
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
