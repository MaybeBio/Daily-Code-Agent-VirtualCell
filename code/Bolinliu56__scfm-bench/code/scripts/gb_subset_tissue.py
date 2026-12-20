#!/usr/bin/env python3
"""Subset one tissue from a CELLxGENE atlas into its own h5ad (raw, obs kept).

usage: gb_subset_tissue.py <src.h5ad> <tissue> <out.h5ad> <n_cells> [label_col]
"""
import sys
import numpy as np
import scanpy as sc

src, tissue, out, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
label = sys.argv[5] if len(sys.argv) > 5 else "tissue"

a = sc.read_h5ad(src)
col = label if label in a.obs.columns else "tissue"
mask = (a.obs[col].astype(str).str.lower() == tissue.lower()).values
sub = a[mask].copy()
if sub.n_obs == 0:
    print(f"!! no cells for {tissue}; available: {sorted(a.obs[col].astype(str).unique())[:12]}")
    sys.exit(2)
if sub.n_obs > n:
    rng = np.random.default_rng(0)
    idx = np.sort(rng.choice(sub.n_obs, n, replace=False))
    sub = sub[idx].copy()
sub.write_h5ad(out, compression="gzip")
print(f"{tissue}: {int(mask.sum())} cells -> kept {sub.n_obs} -> {out}")
