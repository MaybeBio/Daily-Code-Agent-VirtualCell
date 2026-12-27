"""Convert the four public GSE137299 matrices into sparse cell-by-gene files."""

from __future__ import annotations

import argparse
import gc
import json
import pathlib
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp


ROOT = pathlib.Path(__file__).resolve().parents[2]
RAW = ROOT / "work" / "data" / "GSE137299"
OUT = ROOT / "work" / "gse137299" / "prepared"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", required=True, choices=["E14", "E16", "P1", "P7"])
    args = parser.parse_args()
    path = RAW / f"GSE137299_{args.stage}_Normalized_Counts.txt.gz"
    cell_path = OUT / f"{args.stage}_counts.npz"
    var_path = OUT / f"{args.stage}_var.csv"
    obs_path = OUT / f"{args.stage}_obs.csv"
    stats_path = OUT / f"{args.stage}_prepare.json"
    if cell_path.exists() and var_path.exists() and obs_path.exists():
        print(json.dumps({"stage": args.stage, "event": "already_prepared"}))
        return

    started = time.time()
    print(json.dumps({"stage": args.stage, "event": "read_start"}), flush=True)
    frame = pd.read_csv(path, sep="\t", index_col=0, engine="c")
    elapsed_read = time.time() - started
    print(
        json.dumps(
            {
                "stage": args.stage,
                "event": "read_done",
                "shape_genes_cells": list(frame.shape),
                "elapsed_s": round(elapsed_read, 1),
                "dtype": str(frame.to_numpy(copy=False).dtype),
            }
        ),
        flush=True,
    )
    genes = frame.index.astype(str).to_numpy()
    cells = frame.columns.astype(str).to_numpy()
    dense = frame.to_numpy(copy=False)
    data_max = float(np.nanmax(dense))
    data_min = float(np.nanmin(dense))
    finite = bool(np.isfinite(dense).all())
    del frame
    x = sp.csr_matrix(dense.T, dtype=np.float32)
    del dense
    gc.collect()
    if not finite:
        raise ValueError(f"{args.stage}: non-finite entries")
    sp.save_npz(cell_path, x, compressed=True)
    pd.DataFrame({"gene": genes}).to_csv(var_path, index=False)
    pd.DataFrame(
        {
            "cell_id": cells,
            "stage": args.stage,
            "n_detected_genes": np.diff(x.indptr).astype(np.int32),
            "normalized_sum": np.asarray(x.sum(axis=1)).ravel(),
        }
    ).to_csv(obs_path, index=False)
    stats = {
        "stage": args.stage,
        "n_cells": x.shape[0],
        "n_genes": x.shape[1],
        "nnz": int(x.nnz),
        "density": float(x.nnz / (x.shape[0] * x.shape[1])),
        "min": data_min,
        "max": data_max,
        "finite": finite,
        "integer_like": bool(np.allclose(x.data, np.rint(x.data), atol=1e-5)),
        "matrix_orientation_raw": "genes x cells",
        "matrix_orientation_saved": "cells x genes",
        "values": "GEO Normalized_Counts as supplied; numeric range is not re-scaled",
        "elapsed_s": time.time() - started,
    }
    stats_path.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    print(json.dumps(stats), flush=True)


if __name__ == "__main__":
    main()
