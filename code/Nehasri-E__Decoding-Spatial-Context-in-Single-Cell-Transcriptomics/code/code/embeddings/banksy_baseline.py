"""BANKSY, a named position-aware baseline that needs no deep learning.

BANKSY (Singhal et al., Nature Genetics 2024) describes each cell by
  (1) its own genes,
  (2) the weighted average of its tissue neighbours' genes (m = 0), and
  (3) the azimuthal Gabor filter (m = 1): how unevenly those genes are spread AROUND the cell.
The three blocks are z-scored and weighted: own block sqrt(1 - lambda), neighbour blocks share lambda
(m=0 gets 2/3, m=1 gets 1/3, as in pybanksy's concatenate_all), then PCA to 20 dimensions.
lambda = 0.2 is the authors' setting for cell typing, lambda = 0.8 for tissue domains. We make both.

Restaurant picture: PCA reads only the order slip of one table; BANKSY also reads the slips of the
nearby tables (m = 0) and whether the busy tables are all on one side of it (m = 1).

Per slice (positions are only comparable within a slice). Neighbour weights as in BANKSY's
"scaled_gaussian": 15 nearest cells for m = 0, 30 for m = 1, Gaussian weights with sigma = the cell's
median neighbour distance, normalised to sum 1.

Output: ../embeddings_baselines/BANKSY_l{0.2,0.8}.npy (+ _obs.npy), rows in h5ad order.
"""
import sys
from pathlib import Path
import numpy as np, anndata as ad, scanpy as sc
from scipy.stats import zscore
from sklearn.neighbors import NearestNeighbors
from sklearn.decomposition import PCA

import argparse
ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", default=str(ROOT / "data/merfish_Zhuang-ABCA-4.h5ad"))
ap.add_argument("--out", default=str(ROOT / "emb"))
ap.add_argument("--tag", default="", help="suffix for the file names, e.g. _Xenium-BreastCancer")
args = ap.parse_args()
H5 = Path(args.h5ad)
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)
LAMBDAS, NPC = [0.2, 0.8], 20


def weights(xy, k):
    d, idx = NearestNeighbors(n_neighbors=k + 1).fit(xy).kneighbors(xy)
    d, idx = d[:, 1:], idx[:, 1:]                                  # drop the cell itself
    sig = np.median(d, axis=1, keepdims=True) + 1e-9
    w = np.exp(-d ** 2 / (2 * sig ** 2)); w /= w.sum(1, keepdims=True)
    return idx, w


full = ad.read_h5ad(H5)
names = full.obs_names.astype(str)
res = {l: np.zeros((full.n_obs, NPC), np.float32) for l in LAMBDAS}
for sec in sorted(full.obs.section.astype(str).unique()):
    rows = np.where(full.obs.section.astype(str).to_numpy() == sec)[0]
    a = full[rows].copy()
    if "counts" in a.layers:
        a.X = a.layers["counts"].copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    X = X.astype(np.float32)
    xy = np.asarray(a.obsm["spatial"], dtype=float)[:, :2]
    i0, w0 = weights(xy, 15)
    i1, w1 = weights(xy, 30)
    M0 = np.empty_like(X); M1 = np.empty_like(X)
    for c in range(0, len(X), 2000):                                # chunks keep memory small
        sl = slice(c, c + 2000)
        M0[sl] = np.einsum("nk,nkg->ng", w0[sl], X[i0[sl]])          # weighted neighbour mean
        diff = xy[i1[sl]] - xy[sl, None, :]
        phase = np.exp(1j * np.arctan2(diff[..., 1], diff[..., 0]))  # direction of each neighbour
        Xn = X[i1[sl]]; Xn = Xn - Xn.mean(1, keepdims=True)         # spread around the local mean
        M1[sl] = np.abs(np.einsum("nk,nkg->ng", w1[sl] * phase, Xn)) # AGF magnitude, m = 1
    Z = [np.nan_to_num(zscore(m, axis=0)) for m in (X, M0, M1)]
    for l in LAMBDAS:
        s = np.sqrt([1 - l, l * 2 / 3, l * 1 / 3])
        B = np.concatenate([si * zi for si, zi in zip(s, Z)], axis=1)
        res[l][rows] = PCA(NPC, random_state=0).fit_transform(B)
    print(sec, a.n_obs, "cells done", flush=True)

for l in LAMBDAS:
    np.save(OUT / f"BANKSY_l{l}{args.tag}.npy", res[l]); np.save(OUT / f"BANKSY_l{l}{args.tag}_obs.npy", names.to_numpy())
print("saved", OUT)
