"""
Whole-atlas summary per (label, condition), streamed read-only from ~/Desktop/Biohack_dataset:
  out/v6/atlas_detect.parquet-like CSVs: fraction of cells with a count > 0, and mean counts-per-10k,
  for every gene in each of the 57 labels x 3 conditions.
Used only to (a) check that an inferred upstream ligand is actually expressed somewhere in the tissue and
by which cell type, and (b) report how specific a target is to the myeloid / fibroblast compartment.
The atlas file is opened in mode "r" and never written.
"""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

SRC = Path.home() / "Desktop" / "Biohack_dataset"
OUT = Path(__file__).resolve().parent / "out" / "v6"
OUT.mkdir(parents=True, exist_ok=True)
CHUNK = 20_000

meta = ad.read_h5ad(SRC, backed="r")
obs, var_names = meta.obs[["label", "condition"]].copy(), np.array(meta.var_names)
meta.file.close()
grp = (obs["label"].astype(str) + "|" + obs["condition"].astype(str)).values
codes, names = pd.factorize(grp)
G, n_vars = len(names), len(var_names)
det = np.zeros((G, n_vars), dtype=np.float64)
cpm = np.zeros((G, n_vars), dtype=np.float64)
n_cells = np.bincount(codes, minlength=G)

with h5py.File(SRC, "r") as f:
    data, indices, indptr = f["X/data"], f["X/indices"], f["X/indptr"][:]
    n = len(indptr) - 1
    for start in range(0, n, CHUNK):
        stop = min(start + CHUNK, n)
        lo, hi = indptr[start], indptr[stop]
        X = sp.csr_matrix((data[lo:hi], indices[lo:hi], indptr[start : stop + 1] - lo), shape=(stop - start, n_vars))
        lib = np.asarray(X.sum(axis=1)).ravel()
        Xn = sp.diags(1e4 / np.maximum(lib, 1)) @ X
        M = sp.csr_matrix((np.ones(stop - start), (codes[start:stop], np.arange(stop - start))), shape=(G, stop - start))
        cpm += (M @ Xn).toarray()
        Xb = X.copy()
        Xb.data = np.ones_like(Xb.data)
        det += (M @ Xb).toarray()
        print(f"  {stop}/{n}", end="\r", flush=True)
print()
det /= np.maximum(n_cells, 1)[:, None]
cpm /= np.maximum(n_cells, 1)[:, None]
keep = det.max(axis=0) >= 0.005
pd.DataFrame(det[:, keep].T.astype(np.float32), index=var_names[keep], columns=names).to_csv(OUT / "atlas_detect.csv.gz")
pd.DataFrame(cpm[:, keep].T.astype(np.float32), index=var_names[keep], columns=names).to_csv(OUT / "atlas_cp10k.csv.gz")
pd.Series(n_cells, index=names).to_csv(OUT / "atlas_group_cells.csv", header=["n_cells"])
print(f"wrote atlas summaries: {G} label x condition groups, {int(keep.sum())} genes")
