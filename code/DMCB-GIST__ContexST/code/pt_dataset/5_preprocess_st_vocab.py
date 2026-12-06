import os
import argparse
import numpy as np
import scipy.sparse as sp
import anndata as ad
from tqdm import tqdm
import pandas as pd
from multiprocessing import Pool, cpu_count 
from functools import partial 


def preprocess_file(fname, input_dir, output_dir):
    out_path = os.path.join(output_dir, fname)
    if os.path.exists(out_path):
        return {"file": fname, "status": "skipped_exists"}

    try:
        adata = ad.read_h5ad(os.path.join(input_dir, fname))
        n_cells_before = adata.n_obs

        X = adata.X
        if sp.issparse(X):
            genes_per_cell = np.diff(X.tocsr().indptr) 
        else:
            genes_per_cell = (X > 0).sum(axis=1)
        mask = np.asarray(genes_per_cell >= 10).flatten()
        adata = adata[mask].copy()

        n_cells_after = adata.n_obs
        if n_cells_after == 0:
            return {"file": fname, "status": "empty_after_filter",
                    "n_before": n_cells_before, "n_after": 0}

        X = adata.X
        if sp.issparse(X):
            row_sums = np.asarray(X.sum(axis=1)).flatten()
        else:
            row_sums = X.sum(axis=1)
        row_sums[row_sums == 0] = 1  
        scale = 1e4 / row_sums

        if sp.issparse(X):
            X = X.multiply(scale[:, np.newaxis]).tocsr()
        else:
            X = X * scale[:, np.newaxis]

        X = X.log1p() if sp.issparse(X) else np.log1p(X)

        adata.X = X.astype(np.float32)

        adata.write_h5ad(out_path)
        return {"file": fname, "status": "done",
                "n_before": n_cells_before, "n_after": n_cells_after,
                "n_filtered": n_cells_before - n_cells_after}

    except Exception as e:
        return {"file": fname, "status": f"error: {e}"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_dir", default="pt_dataset/st_vocab")
    parser.add_argument("--output_dir", default="pt_dataset/st_vocab_filter")
    parser.add_argument("--workers", type=int, default=0)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    files = sorted([f for f in os.listdir(args.input_dir) if f.endswith(".h5ad")])
    print(f"Total files: {len(files)}")

    n_workers = args.workers if args.workers > 0 else min(cpu_count(), 16)
    worker_fn = partial(preprocess_file, input_dir=args.input_dir, output_dir=args.output_dir)

    results = []
    if n_workers == 1:
        for fname in tqdm(files, desc="Preprocessing"):
            result = worker_fn(fname)
            results.append(result)
            if result["status"].startswith("error"):
                tqdm.write(f"ERROR {fname}: {result['status']}")
    else:
        print(f"Using {n_workers} workers")
        with Pool(n_workers) as pool:
            for result in tqdm(pool.imap_unordered(worker_fn, files), 
                               total=len(files), desc="Preprocessing"):
                results.append(result)
                if result["status"].startswith("error"):
                    tqdm.write(f"ERROR {result['file']}: {result['status']}")

    df = pd.DataFrame(results)
    print("\n=== Summary ===")
    print(df["status"].value_counts().to_string())

    done = df[df["status"] == "done"]
    if len(done) > 0:
        print(f"\nTotal cells before: {done['n_before'].sum():,}")
        print(f"Total cells after: {done['n_after'].sum():,}")
        print(f"Total filtered: {done['n_filtered'].sum():,}")
        print(f"Files with 0 filtered: {(done['n_filtered'] == 0).sum()}")

    empty = df[df["status"] == "empty_after_filter"]
    if len(empty) > 0:
        print(f"\nFiles empty after filter: {len(empty)}")
        print(empty[["file"]].to_string(index=False))

    log_path = os.path.join(os.path.dirname(args.input_dir), "preprocess_log.csv")
    df.to_csv(log_path, index=False)
    print(f"\nLog saved to {log_path}")


if __name__ == "__main__":
    main()
