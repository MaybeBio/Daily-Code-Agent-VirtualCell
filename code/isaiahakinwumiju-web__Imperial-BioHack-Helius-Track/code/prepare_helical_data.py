"""
Convert ~/Desktop/Biohack_dataset (IBDverse TI atlas, 300K cells, raw counts) into Helical-ready .h5ad files.

  python prepare_helical_data.py            # -> out/focus.h5ad (7 focus labels, all conditions)
  python prepare_helical_data.py --full     # also -> out/atlas_helical.h5ad (all 300K cells)

Helical format used for every output:
  .X                raw integer UMI counts, CSR float32 (no normalisation, no log)
  var index         HGNC symbols (scGPT, TranscriptFormer, C2S match on these)
  var.ensembl_id    Ensembl gene IDs (Geneformer tokenises on these)
  var.gene_name     symbols as a column, for models that read a named column
  obs.n_counts      total UMI per cell (Geneformer's rank-value tokeniser needs it)
  obs               original metadata as plain string categoricals
out/focus.h5ad is also the cache that ibd_pipeline_v3.py `load_focus()` reads, so DE and the
perturbation build start from exactly the same cells that Helical embeds.
"""

import argparse
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

SRC = Path.home() / "Desktop" / "Biohack_dataset"
OUT = Path(__file__).resolve().parent / "out"
FOCUS_LABELS = [
    "Fibroblasts",
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
]
CHUNK = 20_000


def read_rows(f, rows):
    """Stream selected CSR rows from the HDF5 file without loading the full 900M-nnz matrix."""
    data, indices, indptr = f["X/data"], f["X/indices"], f["X/indptr"][:]
    n_vars = int(f["X"].attrs["shape"][1])
    parts = []
    rows = np.sort(rows)
    for start in range(0, len(rows), CHUNK):
        r = rows[start : start + CHUNK]
        lo, hi = indptr[r[0]], indptr[r[-1] + 1]
        block = sp.csr_matrix(
            (data[lo:hi], indices[lo:hi], indptr[r[0] : r[-1] + 2] - lo),
            shape=(r[-1] - r[0] + 1, n_vars),
        )
        parts.append(block[r - r[0]])
        print(f"  rows {start + len(r):>7}/{len(rows)}", end="\r")
    print()
    return sp.vstack(parts).tocsr()


def helical_format(X, obs, var):
    X = X.astype(np.float32)
    X.sort_indices()
    vals = X.data[:1_000_000]
    assert np.allclose(vals, np.round(vals)), "expected raw integer counts in .X"
    obs = obs.copy()
    for c in obs.columns:
        if obs[c].dtype == object or isinstance(obs[c].dtype, pd.CategoricalDtype):
            obs[c] = obs[c].astype(str).astype("category")
    obs["n_counts"] = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
    obs["n_genes"] = np.diff(X.indptr).astype(np.int32)
    var = pd.DataFrame(
        {
            "gene_name": var.index.astype(str),
            "ensembl_id": var["gene_ids"].astype(str).values,
            "feature_types": var["feature_types"].astype(str).values,
        },
        index=var.index.astype(str),
    )
    a = ad.AnnData(X=X, obs=obs, var=var)
    a.obs_names = a.obs_names.astype(str)
    a.var_names_make_unique()
    a.uns["source"] = "IBDverse terminal ileum atlas (Biohack_dataset), raw counts"
    return a


def report(a, path):
    print(f"wrote {path}  {a.n_obs} cells x {a.n_vars} genes  ({path.stat().st_size / 1e9:.2f} GB)")
    print(f"  median UMI/cell {np.median(a.obs['n_counts']):.0f}, median genes/cell {np.median(a.obs['n_genes']):.0f}")
    if "label" in a.obs:
        print(a.obs.groupby(["label", "condition"], observed=True).size().unstack().to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true", help="also write the full 300K-cell atlas")
    args = ap.parse_args()
    OUT.mkdir(exist_ok=True)

    meta = ad.read_h5ad(SRC, backed="r")
    obs, var = meta.obs.copy(), meta.var.copy()
    meta.file.close()

    with h5py.File(SRC, "r") as f:
        rows = np.where(obs["label"].isin(FOCUS_LABELS).values)[0]
        print(f"focus subset: {len(rows)} cells")
        a = helical_format(read_rows(f, rows), obs.iloc[rows], var)
        path = OUT / "focus.h5ad"
        a.write_h5ad(path, compression="gzip")
        report(a, path)

        if args.full:
            print(f"full atlas: {len(obs)} cells")
            a = helical_format(read_rows(f, np.arange(len(obs))), obs, var)
            path = OUT / "atlas_helical.h5ad"
            a.write_h5ad(path, compression="gzip")
            report(a, path)


if __name__ == "__main__":
    main()
