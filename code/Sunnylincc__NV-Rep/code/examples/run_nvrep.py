"""Minimal example. Train NV-Rep on an .h5ad file and report test accuracy.

    python examples/run_nvrep.py --h5ad cells.h5ad --label cell_type \
        --vectors genept_ada_subset.npy --genes genept_ada_subset_genes.txt

The .h5ad must hold raw counts in .X (or .raw.X with --use-raw) and a label column in .obs.
Gene vectors come from 01_prep (GenePT ada-002, or any encoder from text_encoder_genevec.ipynb).
K is chosen by 5-fold cross-validation inside the training cells unless --k is given.
"""
import argparse
import os
import sys

import anndata as ad
import numpy as np
from sklearn.model_selection import train_test_split

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from nvrep import NVRep, knn_predict, load_gene_vectors  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--label", required=True, help="column in .obs")
ap.add_argument("--vectors", required=True)
ap.add_argument("--genes", required=True)
ap.add_argument("--use-raw", action="store_true")
ap.add_argument("--k", type=int, default=None, help="fix K instead of choosing it")
ap.add_argument("--seed", type=int, default=42)
ap.add_argument("--out", default="nvrep_embedding.npy")
a = ap.parse_args()

adata = ad.read_h5ad(a.h5ad)
X = adata.raw.X if a.use_raw else adata.X
genes = adata.raw.var_names if a.use_raw else adata.var_names
y = adata.obs[a.label].astype(str).values
tr, te = train_test_split(np.arange(adata.n_obs), test_size=0.2, stratify=y, random_state=a.seed)

gv, gidx = load_gene_vectors(a.vectors, a.genes)
model = NVRep(gv, gidx, k=a.k, seed=a.seed)
Z = model.fit_transform(X, genes, y, tr)
p, _, _ = knn_predict(Z, y, tr, te)
print(f"K = {model.k_}   test accuracy = {(p == y[te]).mean():.3f}")
if model.inner_scores_:
    print("inner accuracy per K:", {k: round(v, 3) for k, v in model.inner_scores_.items()})
np.save(a.out, Z)
print("embedding saved to", a.out)
