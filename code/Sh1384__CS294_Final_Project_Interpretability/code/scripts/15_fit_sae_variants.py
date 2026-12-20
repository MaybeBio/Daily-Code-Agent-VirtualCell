"""Fit SAE architectures other than TopK (L1-ReLU, BatchTopK, JumpReLU, Gated) on the same TRAIN token activations as 02_fit_dicts.py,
and assemble a dictionary directory that stages 3-5 can use via --dict_run:
    results/dicts/<run>_sae<ARCH>/L<l>_token/{sae_s0..}.pt  + copies of the in-distribution pca / ica / diffmeans /
    probe / random / random_cov dictionaries (so tier 1 has its shared references).
"""
import argparse
import json
import os
import shutil

import numpy as np
import pandas as pd
import torch

from scsteer.sae_variants import fit_sae_variant

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--layer", type=int, required=True)
p.add_argument("--arch", choices=["l1", "batchtopk", "jumprelu", "gated"], required=True)
p.add_argument("--seeds", type=int, default=5)
p.add_argument("--n_latents", type=int, default=2048)
p.add_argument("--k", type=int, default=32)
p.add_argument("--epochs", type=int, default=None,
               help="default: 8 (batchtopk), 40 (l1 / jumprelu / gated - need ~5x more steps)")
p.add_argument("--l1_grid", type=float, nargs="+", default=None,
               help="sparsity-coefficient sweep grid (l1 / gated: L1 coefficient, jumprelu: L0 coefficient). "
                    "default: 0.3 0.6 1.2 2.4 4.8 (l1), per-arch defaults otherwise")
p.add_argument("--refine", type=int, default=0,
               help="after the grid, up to this many extra full-length fits at coefficients log-interpolated towards "
                    "L0 = k (stops once |log(L0 / k)| <= --refine_tol). default 0 = grid only")
p.add_argument("--refine_tol", type=float, default=0.1)
p.add_argument("--lr", type=float, default=None, help="default: 4e-4 (batchtopk), 1e-3 (others)")
p.add_argument("--bandwidth", type=float, default=0.1, help="jumprelu: STE kernel bandwidth")
p.add_argument("--theta_init", type=float, default=0.1, help="jumprelu: initial threshold")
p.add_argument("--coef_warmup", type=float, default=0.0, help="jumprelu / gated: fraction of training with a linear ramp of the coefficient")
p.add_argument("--sweep_only", action="store_true", help="run the coefficient sweep (seed 0), print it and exit without writing")
p.add_argument("--root", default="results")
a = p.parse_args()

src = f"{a.root}/acts/{a.run}"
base = f"{a.root}/dicts/{a.run}/L{a.layer}_token"
out = f"{a.root}/dicts/{a.run}_sae{ {'l1': 'L1', 'batchtopk': 'BTK', 'jumprelu': 'JR', 'gated': 'GATED'}[a.arch] }/L{a.layer}_token"
if not a.sweep_only:
    os.makedirs(out, exist_ok=True)
meta = pd.read_parquet(f"{src}/meta.parquet")
X = np.load(f"{src}/tok_L{a.layer}.npy", mmap_mode="r")
cell = np.load(f"{src}/tok_cell.npy")
tr, va = (meta["split"] == "train").values[cell], (meta["split"] == "val").values[cell]
Xtr, Xva = np.asarray(X[tr], dtype=np.float32), np.asarray(X[va], dtype=np.float32)
print(f"{a.arch} layer {a.layer}: train {Xtr.shape} val {Xva.shape}", flush=True)
summ = {}
epochs = a.epochs or (8 if a.arch == "batchtopk" else 40)
lr = a.lr or (4e-4 if a.arch == "batchtopk" else 1e-3)
kw = dict(bandwidth=a.bandwidth, theta_init=a.theta_init, coef_warmup=a.coef_warmup) if a.arch in ("jumprelu", "gated") else {}
lam, d0 = 1.0, None
if a.arch != "batchtopk":
    # full-length sweep of the fixed sparsity coefficient (seed 0); keep the fit whose held-out L0 is closest to k
    import time
    grid = a.l1_grid or dict(l1=[0.3, 0.6, 1.2, 2.4, 4.8], gated=[0.3, 0.6, 1.2, 2.4, 4.8],
                             jumprelu=[0.1, 0.2, 0.4, 0.8, 1.6])[a.arch]
    sweep = []

    def dist(l0):
        return abs(np.log(max(l0, 1e-6)) - np.log(a.k))

    def one(g):
        global d0, lam
        t0 = time.time()
        d = fit_sae_variant(Xtr, a.arch, n_latents=a.n_latents, k=a.k, epochs=epochs, lr=lr, seed=0, X_val=Xva, l1_coef=g, **kw)
        sweep.append(dict(l1_coef=g, val_l0=d.meta["val_l0"], val_fvu=d.meta["val_fvu"], alive=d.meta["val_alive_frac"]))
        print("SWEEP", sweep[-1], f"({time.time() - t0:.0f}s)", flush=True)
        if d0 is None or dist(d.meta["val_l0"]) < dist(d0.meta["val_l0"]):
            d0, lam = d, g

    for g in grid:
        one(g)
    for _ in range(a.refine):
        if dist(d0.meta["val_l0"]) <= a.refine_tol:
            break
        pts = sorted((np.log(r["l1_coef"]), np.log(max(r["val_l0"], 1e-6))) for r in sweep)
        above = [q for q in pts if q[1] > np.log(a.k)]  # too dense: coefficient too small
        below = [q for q in pts if q[1] <= np.log(a.k)]
        if above and below:
            (c1, l1), (c2, l2) = max(above), min(below)
            if c1 >= c2:  # non-monotone sweep: fall back to the two fits closest to the target
                (c1, l1), (c2, l2) = sorted(pts, key=lambda q: abs(q[1] - np.log(a.k)))[:2]
        else:  # target not bracketed: extrapolate from the two nearest fits
            (c1, l1), (c2, l2) = sorted(pts, key=lambda q: abs(q[1] - np.log(a.k)))[:2]
        if abs(l2 - l1) < 1e-6:
            break
        c = c1 + (np.log(a.k) - l1) * (c2 - c1) / (l2 - l1)
        c = float(np.clip(c, pts[0][0] - np.log(4), pts[-1][0] + np.log(4)))
        if any(abs(c - q[0]) < 0.02 for q in pts):
            break
        one(float(np.exp(c)))
    summ["sweep"] = sweep
    summ["coef_chosen"] = lam
    if a.arch == "l1":
        summ["l1_sweep"] = sweep
        summ["l1_coef_chosen"] = lam
    if a.sweep_only:
        print("SWEEP_ONLY chosen", lam, d0.meta, flush=True)
        raise SystemExit(0)
for s in range(a.seeds):
    d = d0 if (s == 0 and d0 is not None) else fit_sae_variant(Xtr, a.arch, n_latents=a.n_latents, k=a.k, epochs=epochs,
                                                                lr=lr, seed=s, X_val=Xva, l1_coef=lam, **kw)
    d.name = f"sae_s{s}"
    torch.save(d.state(), f"{out}/sae_s{s}.pt")
    summ[f"sae_s{s}"] = {k: v for k, v in d.meta.items() if v is None or np.isscalar(v)}
for nm in ("pca", "ica", "diffmeans", "probe", "random", "random_cov"):
    shutil.copy(f"{base}/{nm}.pt", f"{out}/{nm}.pt")
json.dump(summ, open(f"{out}/fit_summary.json", "w"), indent=1)
print("DONE", out, flush=True)
