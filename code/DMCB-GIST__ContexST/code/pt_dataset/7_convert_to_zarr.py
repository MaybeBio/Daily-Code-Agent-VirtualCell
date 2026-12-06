"""
Default usage:
    python pt_dataset/7_convert_to_zarr.py \
        --input_dir pt_dataset/st_vocab_filter \
        --output_dir pt_dataset/st_vocab_filter_zarr_full \
        --n_neighbors 1023 \
        --max_cells_per_shard 1024 \
        --workers 32
"""

import os
import json
import pickle
import argparse
import numpy as np
import anndata as ad
import zarr
import scipy.sparse as sp
from scipy.spatial import KDTree
from tqdm import tqdm
from multiprocessing import Pool, cpu_count
from functools import partial


def _process_one_file(task, input_dir, output_dir, vocab, n_neighbors, max_cells_per_shard, chunk_rows):
    file_idx, fname = task
    try:
        adata = ad.read_h5ad(os.path.join(input_dir, fname))
        n_cells = adata.shape[0]
        n_genes = adata.shape[1]

        gene_indices = np.array([vocab[g] for g in adata.var_names])

        X = adata.X
        if sp.issparse(X):
            X = np.asarray(X.todense()).astype(np.float32)
        else:
            X = np.asarray(X).astype(np.float32)

        spatial = adata.obsm["spatial"].copy().astype(np.float32)
        xy_min = spatial.min(axis=0)
        xy_max = spatial.max(axis=0)
        xy_range = xy_max - xy_min 
        xy_range[xy_range == 0] = 1.0
        spatial = (spatial - xy_min) / xy_range * 1000.0 

        del adata

        full_path = os.path.join(output_dir, f"full_{file_idx:05d}.zarr")  
        full_root = zarr.open(full_path, mode="w")
        full_root.create_dataset( 
            "X", data=X,
            chunks=(min(chunk_rows, n_cells), n_genes), 
            dtype="float32",
            compressor=zarr.Blosc(cname="zstd", clevel=3, shuffle=zarr.Blosc.BITSHUFFLE), # BITSHUFFLE for high compression rate
        ) 
        full_root.create_dataset("spatial", data=spatial, dtype="float32")

        kdtree = KDTree(spatial) 
        knn_idx = np.zeros((n_cells, n_neighbors), dtype=np.int32) 
        knn_rel_coords = np.zeros((n_cells, n_neighbors, 2), dtype=np.float32) 
        n_valid = np.zeros(n_cells, dtype=np.int32)

        for cell_idx in range(n_cells):
            k = min(n_neighbors + 1, n_cells)
            dists, nids = kdtree.query(spatial[cell_idx], k=k) 

            mask = nids != cell_idx
            dists = dists[mask]
            nids = nids[mask]

            order = np.argsort(-dists) 
            dists = dists[order]
            nids = nids[order]

            n_actual = len(nids)
            n_valid[cell_idx] = min(n_actual, n_neighbors)

            max_dist = dists[0] if len(dists) > 0 else 1.0
            max_dist = max(max_dist, 1e-6)

            if n_actual < n_neighbors:
                knn_idx[cell_idx, :n_actual] = nids 
                knn_rel_coords[cell_idx, :n_actual] = (spatial[nids] - spatial[cell_idx]) / max_dist
            else:
                nids = nids[:n_neighbors]
                knn_idx[cell_idx] = nids
                knn_rel_coords[cell_idx] = (spatial[nids] - spatial[cell_idx]) / max_dist

        sub_shards = []
        n_sub = max(1, (n_cells + max_cells_per_shard - 1) // max_cells_per_shard)

        for sub_idx in range(n_sub):
            start = sub_idx * max_cells_per_shard
            end = min(start + max_cells_per_shard, n_cells)
            cell_indices = np.arange(start, end, dtype=np.int32)

            shard_name = f"shard_{file_idx:05d}_{sub_idx:03d}.zarr"
            shard_path = os.path.join(output_dir, shard_name)
            shard_root = zarr.open(shard_path, mode="w")

            shard_root.create_dataset("cell_indices", data=cell_indices, dtype="int32")
            shard_root.create_dataset(
                "knn_idx", data=knn_idx[start:end], dtype="int32",
                chunks=(min(chunk_rows, end - start), n_neighbors),
                compressor=zarr.Blosc(cname="zstd", clevel=3),
            )
            shard_root.create_dataset(
                "knn_rel_coords", data=knn_rel_coords[start:end], dtype="float32",
                chunks=(min(chunk_rows, end - start), n_neighbors, 2),
                compressor=zarr.Blosc(cname="zstd", clevel=3),
            )
            shard_root.create_dataset(
                "n_valid_neighbors", data=n_valid[start:end], dtype="int32",
            )
            shard_root.attrs["batch_id"] = int(file_idx)
            shard_root.attrs["file_idx"] = int(file_idx)

            sub_shards.append({
                "shard_name": shard_name,
                "file_idx": file_idx,
                "batch_id": file_idx,
                "n_cells": end - start,
            })

        return {
            "file_idx": file_idx,
            "fname": fname,
            "n_cells": n_cells,
            "n_genes": n_genes,
            "n_sub_shards": n_sub,
            "gene_indices": gene_indices,
            "sub_shards": sub_shards,
            "status": "ok",
        }
    except Exception as e:
        return {
            "file_idx": file_idx,
            "fname": fname,
            "status": f"error: {e}",
        }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_dir", default="pt_dataset/st_vocab_filter")
    parser.add_argument("--output_dir", default="pt_dataset/st_vocab_filter_zarr_full")
    parser.add_argument("--vocab_path", type=str, default="vocab.json")
    parser.add_argument("--n_neighbors", type=int, default=1023)
    parser.add_argument("--max_cells_per_shard", type=int, default=1024,
                        help="Cells per sub-shard. Smaller = more shards = finer")
    parser.add_argument("--chunk_rows", type=int, default=256)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    with open(args.vocab_path, "r") as f:
        vocab = json.load(f)

    files = sorted([f for f in os.listdir(args.input_dir) if f.endswith(".h5ad")])
    tasks = list(enumerate(files))
    print(f"Converting {len(files)} files, n_neighbors={args.n_neighbors}, "
          f"max_cells_per_shard={args.max_cells_per_shard}")

    n_workers = args.workers if args.workers > 0 else min(cpu_count(), 16)
    worker_fn = partial(
        _process_one_file,
        input_dir=args.input_dir,
        output_dir=args.output_dir,
        vocab=vocab,
        n_neighbors=args.n_neighbors,
        max_cells_per_shard=args.max_cells_per_shard,
        chunk_rows=args.chunk_rows,
    )

    results = []
    if n_workers == 1:
        for task in tqdm(tasks, desc="Converting"):
            r = worker_fn(task)
            results.append(r)
            if r["status"] != "ok":
                tqdm.write(f"ERROR {r['fname']}: {r['status']}")
    else:
        print(f"Using {n_workers} workers")
        with Pool(n_workers) as pool:
            for r in tqdm(
                pool.imap_unordered(worker_fn, tasks),
                total=len(tasks),
                desc="Converting",
            ):
                results.append(r)
                if r["status"] != "ok":
                    tqdm.write(f"ERROR {r['fname']}: {r['status']}")

    ok_results = sorted(
        [r for r in results if r["status"] == "ok"],
        key=lambda r: r["file_idx"],
    )

    gene_indices = ok_results[0]["gene_indices"]
    shard_info = []
    total_cells = 0
    total_sub_shards = 0

    for r in ok_results:
        for sub in r["sub_shards"]:
            shard_info.append(sub)
            total_cells += sub["n_cells"]
            total_sub_shards += 1

    meta = {
        "gene_indices": gene_indices,
        "shard_info": shard_info,
        "n_neighbors": args.n_neighbors,
        "n_genes": ok_results[0]["n_genes"],
        "n_batch_ids": len(ok_results),
    }
    with open(os.path.join(args.output_dir, "metadata.pkl"), "wb") as f:
        pickle.dump(meta, f)

    n_errors = len(results) - len(ok_results)
    print(f"\nDone - Output: {args.output_dir}/")
    print(f"- {len(ok_results)} files -> {total_sub_shards} sub-shards ({n_errors} errors)")
    print(f"- {total_cells:,} total cells, {len(ok_results)} batch IDs")
    print(f"- n_neighbors={args.n_neighbors}, cells/shard≈{args.max_cells_per_shard}")


if __name__ == "__main__":
    main()
