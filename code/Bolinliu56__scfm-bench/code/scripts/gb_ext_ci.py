#!/usr/bin/env python3
"""Donor-clustered bootstrap CI for the curated-label comparison.

usage: gb_ext_ci.py <ext_<tag>.json> <prep.h5ad>
writes <ext_<tag>>_ci.json next to it.
"""
import json
import sys

import numpy as np
import scanpy as sc

ext_path, prep_path = sys.argv[1], sys.argv[2]
d = json.load(open(ext_path))
npz = np.load(ext_path[:-5] + "_pred.npz", allow_pickle=True)
y = npz["labels"]
pca, uce = npz["pca50_hvg"], npz["uce"]

p = sc.read_h5ad(prep_path, backed="r")
donor = None
for col in ("donor_id", "donor", "batch", "sample_id"):
    if col in p.obs.columns:
        donor = np.asarray(p.obs[col].astype(str))
        break
if donor is not None:
    pos = {name: i for i, name in enumerate(np.asarray(p.obs_names))}
    try:
        donor = np.array([donor[pos[c]] for c in npz["cells"]])
    except KeyError:
        donor = None
if donor is None or len(donor) != len(y):
    donor = np.arange(len(y)).astype(str)

groups = [np.where(donor == u)[0] for u in np.unique(donor)]
rng = np.random.default_rng(0)
ca, cu = (pca == y), (uce == y)
boots = []
for _ in range(500):
    pick = rng.integers(0, len(groups), len(groups))
    idx = np.concatenate([groups[i] for i in pick])
    boots.append(cu[idx].mean() - ca[idx].mean())
boots = np.array(boots)
out = {"tag": ext_path.split("ext_")[-1][:-5], "n_clusters": len(groups),
       "delta": float(cu.mean() - ca.mean()),
       "lo": float(np.percentile(boots, 2.5)), "hi": float(np.percentile(boots, 97.5))}
with open(ext_path[:-5] + "_ci.json", "w") as f:
    json.dump(out, f, indent=2)
print(f"{out['tag']:14s} Δ={out['delta']:+.4f} [{out['lo']:+.4f}, {out['hi']:+.4f}] clusters={out['n_clusters']}")
