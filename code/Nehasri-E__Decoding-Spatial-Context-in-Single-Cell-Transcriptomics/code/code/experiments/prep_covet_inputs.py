"""Prepare a dataset for the team score.py (COVET etc.): score.py wants RAW counts in X,
so write a copy with X = layers['counts'], and save the PCA-HVG baseline embedding (same recipe as core_benchmark.py).
Usage: python prep_covet_inputs.py --h5ad in.h5ad [--out_h5ad in_counts.h5ad] --pca_out PCA-HVG_<tag>.npy
(--out_h5ad is optional: leave it out when X already holds raw counts, e.g. MERFISH).
"""
import argparse, sys
from pathlib import Path
import numpy as np, anndata as ad
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from spatialbench.embeddings import pca_hvg
p = argparse.ArgumentParser(); p.add_argument("--h5ad"); p.add_argument("--out_h5ad"); p.add_argument("--pca_out")
a = p.parse_args()
x = ad.read_h5ad(a.h5ad)
if "counts" in x.layers: x.X = x.layers["counts"]
x.layers = {}
for k in list(x.obsp): del x.obsp[k]
if a.out_h5ad:
    x.write_h5ad(a.out_h5ad)
Z = pca_hvg(x, n_pcs=50, seed=0).astype(np.float32)
np.save(a.pca_out, Z); np.save(a.pca_out.replace(".npy", "_obs.npy"), x.obs_names.astype(str).to_numpy())
print("wrote", a.out_h5ad or "(no h5ad)", a.pca_out, Z.shape)
