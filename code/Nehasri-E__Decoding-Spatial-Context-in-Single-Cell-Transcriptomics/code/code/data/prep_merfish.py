"""Download and package the Allen/Zhuang MERFISH mouse-brain dataset (Zhuang-ABCA-4).

One adult mouse, 3 sagittal sections, 1,122 genes, 162,578 annotated cells.
Cell types come from the Allen Brain Cell Atlas taxonomy (label transfer from the
scRNA-seq reference), so they are not obtained by clustering this MERFISH data.
Total download: about 115 MB, from the public Allen Brain Cell Atlas S3 bucket.

Usage:  python data/prep_merfish.py [--dataset Zhuang-ABCA-4]
Writes: data/merfish_<dataset>.h5ad with
    X                 raw counts (sparse float32)
    obs               section, class, subclass, supertype, high_quality_transfer
    obsm["spatial"]   (x, y) in micrometres, within-section coordinates
"""
import argparse
import urllib.request
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

BUCKET = "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com"
EXPR = "expression_matrices/{d}/20230830/{d}-raw.h5ad"
META = "metadata/{d}/20241115/views/cell_metadata_with_cluster_annotation.csv"

ap = argparse.ArgumentParser()
ap.add_argument("--dataset", default="Zhuang-ABCA-4")
args = ap.parse_args()

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"; DATA.mkdir(exist_ok=True)


def fetch(rel, dest):
    if not dest.exists():
        print("downloading", rel)
        urllib.request.urlretrieve(f"{BUCKET}/{rel}", dest)
    return dest


d = args.dataset
expr = ad.read_h5ad(fetch(EXPR.format(d=d), DATA / f"{d}-raw.h5ad"))
meta = pd.read_csv(fetch(META.format(d=d), DATA / f"{d}-meta.csv"),
                   index_col="cell_label", dtype={"cell_label": str})
expr.obs_names = expr.obs_names.astype(str)

# keep cells that have a taxonomy label and coordinates
meta = meta.dropna(subset=["class", "x", "y"])
cells = expr.obs_names.intersection(meta.index)
print(f"{expr.n_obs} cells in matrix, {len(meta)} annotated, {len(cells)} kept")
a = expr[cells].copy()
m = meta.loc[cells]

a.X = sp.csr_matrix(a.X, dtype=np.float32)
a.var["gene_identifier"] = a.var_names.astype(str)   # mouse Ensembl ID (needed by Nicheformer)
a.var_names = a.var["gene_symbol"].astype(str).to_numpy()
a.var_names_make_unique()
a.obs = pd.DataFrame({
    "section": m["brain_section_label"].astype("category"),
    "class": m["class"].astype("category"),
    "subclass": m["subclass"].astype("category"),
    "supertype": m["supertype"].astype("category"),
    "high_quality_transfer": m["high_quality_transfer"].astype(bool),
}, index=cells)
# ABC atlas coordinates are in millimetres; convert to micrometres
a.obsm["spatial"] = m[["x", "y"]].to_numpy(float) * 1000.0
assert np.allclose(a.X.data, np.round(a.X.data)), "expected raw integer counts"

out = DATA / f"merfish_{d}.h5ad"
a.write_h5ad(out, compression="gzip")
print("wrote", out, a)
print(a.obs.section.value_counts().to_string())
