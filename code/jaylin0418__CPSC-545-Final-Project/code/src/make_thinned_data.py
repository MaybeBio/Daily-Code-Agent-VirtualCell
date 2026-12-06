"""Depth-thinning experiment input: the same cells at lower sequencing depth.

Takes 3000 held-out-donor cells and binomially thins their UMI counts, keeping each
molecule with probability f. Biology is unchanged by construction; only depth moves.
Writes data/thin/pbmc_thin_<f*100>.h5ad (f = 1.0, 0.5, 0.25, 0.1), same cell order in each.
"""
import argparse
import os

import numpy as np
import scanpy as sc

p = argparse.ArgumentParser()
p.add_argument("--data", default="data/pbmc50k.h5ad")
p.add_argument("--outdir", default="data/thin")
p.add_argument("--prefix", default="pbmc_thin")
p.add_argument("--split", default="test_ood", help="split the 3000 cells are drawn from (train: used to estimate depth directions)")
p.add_argument("--fracs", default="1,0.5,0.25,0.1")
args = p.parse_args()

SEED, N = 0, 3000
rng = np.random.default_rng(SEED)
ad = sc.read_h5ad(args.data)
cells = np.sort(rng.choice(np.where(ad.obs["split"] == args.split)[0], N, replace=False))
sub = ad[cells].copy()
os.makedirs(args.outdir, exist_ok=True)
np.save(f"{args.outdir}/cell_index.npy", cells)
for f in [float(x) for x in args.fracs.split(",")]:
    t = sub.copy()
    if f < 1:
        t.X.data = rng.binomial(sub.X.data.astype(np.int64), f).astype(np.float32)
        t.X.eliminate_zeros()
    t.obs["log_ncounts"] = np.log(np.asarray(t.X.sum(1)).ravel())
    t.obs["log_ngenes"] = np.log(np.asarray((t.X > 0).sum(1)).ravel())
    t.write_h5ad(f"{args.outdir}/{args.prefix}_{int(f * 100):03d}.h5ad")
    print(f, "median counts", np.exp(t.obs["log_ncounts"]).median(), "median genes", np.exp(t.obs["log_ngenes"]).median())
