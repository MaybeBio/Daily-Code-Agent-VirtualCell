#!/usr/bin/env python3
"""Build a vocabulary-ablation pair for the causal test of "how much of the model's vocabulary it
can see determines its deficit".

Writes two files with identical cell sets (same order):
  <out>_uce.h5ad : raw counts, only the retained UCE-vocabulary genes are kept in .var
  <out>_ref.h5ad : raw counts, all genes kept  -> PCA / random-projection baseline sees everything

usage: gb_make_ablation.py <prep.h5ad> <full_uce.h5ad> <out_prefix> <n_cells> <frac> <seed>
"""
import sys
import numpy as np
import scanpy as sc
import anndata as ad

prep, full_uce, out, ncell, frac, seed = sys.argv[1:7]
ncell, frac, seed = int(ncell), float(frac), int(seed)

a = sc.read_h5ad(prep)
vocab = set(ad.read_h5ad(full_uce, backed="r").var_names)
present = np.array([g in vocab for g in a.var_names])
idx_vocab = np.where(present)[0]

if a.n_obs > ncell:
    rng = np.random.default_rng(seed)
    cells = rng.choice(a.n_obs, ncell, replace=False)
    cells.sort()
    a = a[cells].copy()

k = max(int(round(frac * len(idx_vocab))), 1)
rng = np.random.default_rng(seed * 7919 + 13)
keep = np.sort(rng.choice(idx_vocab, k, replace=False))

ref = a.copy()
uce = a[:, keep].copy()

ref.write_h5ad(f"{out}_ref.h5ad", compression="gzip")
uce.write_h5ad(f"{out}.h5ad", compression="gzip")
print(f"frac={frac} seed={seed} cells={a.n_obs} vocab_in_prep={len(idx_vocab)} kept={k} "
      f"({k/max(len(idx_vocab),1):.3f}) -> {out}.h5ad")
