"""
Output:
    ft_dataset/st_is/<fname>.h5ad
    ft_dataset/st_is/align_log.csv

Usage:
    python ft_dataset/align_obs_to_filter.py
    python ft_dataset/align_obs_to_filter.py --output_dir ft_dataset/st_is
"""

import os
import argparse
import numpy as np
import pandas as pd
import anndata as ad
from tqdm import tqdm


ST_DIR = "ft_dataset/st"
FILTER_DIR = "ft_dataset/st_vocab_filter"
OUTPUT_DIR = "ft_dataset/st_is"


def align_one(fname, st_dir, filter_dir, output_dir):
    st_path = os.path.join(st_dir, fname)
    filter_path = os.path.join(filter_dir, fname)
    if not os.path.isfile(filter_path):
        return {"file": fname, "status": "skipped_no_filter_file",
                "n_st": 0, "n_filter": 0, "n_aligned": 0}

    adata_st = ad.read_h5ad(st_path)

    adata_f = ad.read_h5ad(filter_path, backed="r")
    f_names = adata_f.obs_names.astype(str)
    n_filter = adata_f.n_obs
    adata_f.file.close()

    st_names = adata_st.obs_names.astype(str)
    st_name_to_idx = {n: i for i, n in enumerate(st_names)}

    take_idx = [st_name_to_idx[n] for n in f_names if n in st_name_to_idx]

    if not take_idx:
        return {"file": fname, "status": "empty_intersection",
                "n_st": adata_st.n_obs, "n_filter": n_filter, "n_aligned": 0}

    take_idx = np.array(take_idx, dtype=np.int64)
    aligned = adata_st[take_idx, :].copy()

    out_path = os.path.join(output_dir, fname)
    aligned.write_h5ad(out_path)

    return {
        "file": fname,
        "status": "ok",
        "n_st": adata_st.n_obs,
        "n_filter": n_filter,
        "n_aligned": aligned.n_obs,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--st_dir", default=ST_DIR)
    ap.add_argument("--filter_dir", default=FILTER_DIR)
    ap.add_argument("--output_dir", default=OUTPUT_DIR)
    args = ap.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    files = sorted([
        f for f in os.listdir(args.st_dir)
        if f.endswith(".h5ad") and os.path.isfile(os.path.join(args.st_dir, f))
    ])
    print(f"Found {len(files)} files in {args.st_dir}")

    rows = []
    for fname in tqdm(files, desc="Aligning"):
        try:
            r = align_one(fname, args.st_dir, args.filter_dir, args.output_dir)
        except Exception as e:
            r = {"file": fname, "status": f"error: {type(e).__name__}: {e}"}
        rows.append(r)
        tqdm.write(
            f"{fname}: {r.get('status')} | "
            f"st={r.get('n_st')} filter={r.get('n_filter')} aligned={r.get('n_aligned')}"
        )

    log = pd.DataFrame(rows)
    log_path = os.path.join(args.output_dir, "align_log.csv")
    log.to_csv(log_path, index=False)

    ok = log[log["status"] == "ok"]
    print("\n=== Summary ===")
    print(f"ok: {len(ok)}")
    print(f"skipped: {len(log) - len(ok)}")
    if len(ok):
        print(f"total aligned cells: {int(ok['n_aligned'].sum()):,}")
    print(f"Log -> {log_path}")


if __name__ == "__main__":
    main()
