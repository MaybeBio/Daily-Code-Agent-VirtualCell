"""Rebuild raw integer counts for the processed CosMx file.

The preprocessing notebook (data/preprocess_cosmx.ipynb) stores log1p(count / cell_total * 1e4) in layers['counts'].
This undoes it exactly: count = round(expm1(value) * total_counts / 1e4), puts the counts in
layers['counts'] (X is left unchanged) and writes CosMx_Lung9Rep1_rawfix.h5ad, which every
CosMx step reads.

python data/fix_cosmx_counts.py --h5ad data/CosMx_Lung9Rep1_processed.h5ad \
    --out data/CosMx_Lung9Rep1_rawfix.h5ad
"""
import argparse
import anndata as ad
import numpy as np
import scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()

adata = ad.read_h5ad(a.h5ad)
L = adata.layers["counts"]
L = L.toarray() if sp.issparse(L) else np.asarray(L)
tot = adata.obs["total_counts"].to_numpy(dtype=np.float64)[:, None]
raw = np.expm1(L.astype(np.float64)) * tot / 1e4
print("max distance from whole numbers:", float(np.abs(raw - np.round(raw)).max()))
raw = np.round(raw).astype(np.float32)
adata.layers["counts"] = sp.csr_matrix(raw)
adata.uns["note_counts"] = "layers['counts'] rebuilt as round(expm1(v) * total_counts / 1e4); X unchanged"
adata.write_h5ad(a.out)
print("wrote", a.out, adata.shape)
