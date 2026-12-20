#!/usr/bin/env python3
"""Bootstrap CIs for Δacc between representations, with optional donor-clustered resampling.

usage: gb_ci.py <pred.npz> [prep.h5ad] [n_boot]
  pred.npz  : per-cell predictions written by uce_eval2.py
  prep.h5ad : optional; if it has an obs column donor_id / donor, donors are resampled as clusters
              (the statistically honest unit); otherwise cells are resampled.
Writes <pred>.ci.json and prints a table.
"""
import json
import sys

import numpy as np
import scanpy as sc

npz_path = sys.argv[1]
prep_path = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2].endswith(".h5ad") else None
n_boot = int([a for a in sys.argv[2:] if a.isdigit()][0]) if any(a.isdigit() for a in sys.argv[2:]) else 1000
z = np.load(npz_path, allow_pickle=True)
PAIRS = [("uce", "pca50_hvg"), ("uce", "random50_hvg")]

donor = None
if prep_path:
    a = sc.read_h5ad(prep_path, backed="r")
    for col in ("donor_id", "donor", "batch", "sample_id"):
        if col in a.obs.columns:
            donor = a.obs[col].astype(str).values
            break
    if donor is not None and len(donor) != len(z["cells"]):
        donor = None

out = {"n_boot": n_boot, "cluster": "donor" if donor is not None else "cell", "blocks": {}}
rng = np.random.default_rng(0)

for blk in ("labels_hvg", "labels_subset"):
    y = z.get(f"{blk}__labels")
    if y is None:
        continue
    n = len(y)
    if donor is not None:
        uniq = np.unique(donor)
        groups = [np.where(donor == u)[0] for u in uniq]
        boot = []
        for _ in range(n_boot):
            pick = rng.integers(0, len(uniq), len(uniq))
            boot.append(np.concatenate([groups[i] for i in pick]))
    else:
        boot = [rng.integers(0, n, n) for _ in range(n_boot)]

    accs, deltas = {}, {}
    for a_m, b_m in PAIRS:
        pa, pb = z.get(f"{blk}__{a_m}"), z.get(f"{blk}__{b_m}")
        if pa is None or pb is None:
            continue
        ca, cb = (pa == y), (pb == y)
        accs[a_m], accs[b_m] = float(ca.mean()), float(cb.mean())
        d = np.array([ca[i].mean() - cb[i].mean() for i in boot])
        deltas[f"{a_m}-{b_m}"] = {"delta": float(ca.mean() - cb.mean()),
                                  "lo": float(np.percentile(d, 2.5)),
                                  "hi": float(np.percentile(d, 97.5))}
    out["blocks"][blk] = {"n_cells": int(n),
                          "n_clusters": int(len(np.unique(donor))) if donor is not None else int(n),
                          "accuracy": accs, "delta": deltas}

dst = npz_path.replace("_pred.npz", "_pred.ci.json")
with open(dst, "w") as f:
    json.dump(out, f, indent=2)
print(f"{dst}  (cluster={out['cluster']})")
for blk, v in out["blocks"].items():
    print(f"[{blk}] n={v['n_cells']} clusters={v['n_clusters']} " + " ".join(f"{k}={x:.4f}" for k, x in v["accuracy"].items()))
    for k, x in v["delta"].items():
        star = "*" if (x["lo"] > 0 or x["hi"] < 0) else " "
        print(f"   {k:22s} {x['delta']:+.4f}  [{x['lo']:+.4f}, {x['hi']:+.4f}] {star}")
