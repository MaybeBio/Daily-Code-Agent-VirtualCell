"""Planted-feature validation of the SAE architectures in scsteer.sae_variants (and the TopK SAE).

Synthetic data: x = sum_j s_j m_j d_j + noise, with G unit-norm planted directions d_j in R^D, s_j ~ Bernoulli(p),
m_j = 0.5 + Exp(1). An SAE with n_latents latents is fit; a planted direction counts as recovered when some
decoder column has cosine > 0.9 with it. For the penalised architectures the sparsity coefficient is swept and
the fit whose held-out L0 is closest to the true L0 (G * p) is reported, as scripts/15_fit_sae_variants.py does.
    PYTHONPATH=src python scripts/16_sae_planted_validation.py --arch jumprelu gated --out results/report/sae_planted_validation.json
"""
import argparse
import json

import numpy as np
import torch

from scsteer.dictionaries import fit_sae
from scsteer.sae_variants import fit_sae_variant


def planted(n, D=64, G=128, p=0.03, noise=0.05, seed=0, dirs=None):
    rng = np.random.default_rng(seed)
    if dirs is None:
        dirs = rng.standard_normal((G, D))
        dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    S = (rng.random((n, G)) < p) * (0.5 + rng.exponential(1.0, (n, G)))
    return (S @ dirs + noise * rng.standard_normal((n, D))).astype(np.float32), dirs.astype(np.float32)


def recovery(d, dirs, thr=0.9):
    c = (dirs @ d.directions.T).max(1)
    return float((c > thr).mean()), float(np.median(c))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--arch", nargs="+", default=["topk", "batchtopk", "l1", "jumprelu", "gated"])
    p.add_argument("--n", type=int, default=200000)
    p.add_argument("--D", type=int, default=64)
    p.add_argument("--G", type=int, default=128)
    p.add_argument("--p", type=float, default=0.03)
    p.add_argument("--noise", type=float, default=0.05)
    p.add_argument("--n_latents", type=int, default=256)
    p.add_argument("--epochs", type=int, nargs="+", default=[40], help="one value, or one per --arch")
    p.add_argument("--lr", type=float, nargs="+", default=[1e-3], help="one value, or one per --arch (topk: 4e-4 fixed)")
    p.add_argument("--batch", type=int, default=1024)
    p.add_argument("--grid", type=float, nargs="+", default=None, help="sparsity coefficients (default: per arch)")
    p.add_argument("--bandwidth", type=float, nargs="+", default=[0.1])
    p.add_argument("--theta_init", type=float, default=0.1)
    p.add_argument("--coef_warmup", type=float, default=0.0)
    p.add_argument("--seeds", type=int, default=1)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--out", default=None)
    a = p.parse_args()
    torch.set_num_threads(a.threads)
    X, dirs = planted(a.n, a.D, a.G, a.p, a.noise, seed=0)
    Xv, _ = planted(20000, a.D, a.G, a.p, a.noise, seed=1, dirs=dirs)
    l0_true = a.G * a.p
    k = int(round(l0_true))
    GRID = dict(l1=[0.5, 1, 2, 4, 8], gated=[1, 2, 3, 4, 6, 8], jumprelu=[0.25, 0.5, 0.75, 1, 2])
    quiet = lambda *x: None
    res = []
    for ai, arch in enumerate(a.arch):
        ep = a.epochs[ai] if len(a.epochs) > 1 else a.epochs[0]
        lr = a.lr[ai] if len(a.lr) > 1 else a.lr[0]
        for seed in range(a.seeds):
            rows = []

            def done(g, bw, d):
                rec, medcos = recovery(d, dirs)
                rows.append(dict(arch=arch, seed=seed, epochs=ep, steps=ep * (a.n // a.batch + 1), lr=lr, coef=g, bandwidth=bw,
                                 recovered=rec, median_max_cos=medcos, val_fvu=d.meta["val_fvu"], val_l0=d.meta["val_l0"],
                                 alive=d.meta["val_alive_frac"], l0_true=l0_true))
                print("FIT", json.dumps(rows[-1]), flush=True)

            if arch == "topk":
                done(None, None, fit_sae(X, n_latents=a.n_latents, k=k, epochs=ep, batch=a.batch, seed=seed, X_val=Xv, log=quiet))
            elif arch == "batchtopk":
                done(None, None, fit_sae_variant(X, arch, n_latents=a.n_latents, k=k, epochs=ep, batch=a.batch, lr=lr,
                                                 seed=seed, X_val=Xv, log=quiet))
            else:
                for bw in (a.bandwidth if arch == "jumprelu" else [None]):
                    for g in (a.grid or GRID[arch]):
                        done(g, bw, fit_sae_variant(X, arch, n_latents=a.n_latents, k=k, epochs=ep, batch=a.batch, lr=lr,
                                                    seed=seed, X_val=Xv, l1_coef=g, log=quiet, bandwidth=bw or 0.1,
                                                    theta_init=a.theta_init, coef_warmup=a.coef_warmup))
            best = min(rows, key=lambda r: abs(np.log(max(r["val_l0"], 1e-6)) - np.log(l0_true)))
            best = dict(best, chosen=True)
            print("CHOSEN", json.dumps(best), flush=True)
            res.append(dict(chosen=best, sweep=rows))
    if a.out:
        json.dump(dict(args=vars(a), results=res), open(a.out, "w"), indent=1)
    print("DONE", flush=True)
