"""Stage 2: fit feature dictionaries (PCA / ICA / TopK-SAE x seeds / diff-of-means / probe / random)
on TRAIN-split activations of one layer. Uses only train cells.

Inputs  (from 01_extract.py): results/acts/<run>/{meta.parquet, tok_L<l>.npy, tok_cell.npy, cell_L<l>.npy}
Outputs: results/dicts/<run>/L<l>_<level>/<name>.pt  (+ fit_summary.json)
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd
import torch

from scsteer.dictionaries import (fit_diffmeans, fit_ica, fit_pca, fit_probe, fit_sae, linear_fvu,
                                  random_dictionary)

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--layer", type=int, required=True)
p.add_argument("--level", choices=["token", "cell"], default="token")
p.add_argument("--k_lin", type=int, default=128, help="components for PCA / ICA")
p.add_argument("--sae_latents", type=int, default=2048)
p.add_argument("--sae_k", type=int, default=32)
p.add_argument("--sae_epochs", type=int, default=8)
p.add_argument("--sae_seeds", type=int, default=5)
p.add_argument("--ica_max_n", type=int, default=400000)
p.add_argument("--ica_max_iter", type=int, default=1000, help="FastICA iteration cap (default 1000 = previous behaviour)")
p.add_argument("--root", default="results")
a = p.parse_args()

src = f"{a.root}/acts/{a.run}"
out = f"{a.root}/dicts/{a.run}/L{a.layer}_{a.level}"
os.makedirs(out, exist_ok=True)
meta = pd.read_parquet(f"{src}/meta.parquet")
is_train = (meta["split"] == "train").values
y_cell = (meta["y"] == 1).values.astype(int)  # 1 = target state

if a.level == "token":
    X = np.load(f"{src}/tok_L{a.layer}.npy", mmap_mode="r")
    cell = np.load(f"{src}/tok_cell.npy")
    tr, va = is_train[cell], (meta["split"] == "val").values[cell]
    y = y_cell[cell]
else:
    X = np.load(f"{src}/cell_L{a.layer}.npy", mmap_mode="r")
    tr, va = is_train, (meta["split"] == "val").values
    y = y_cell
Xtr, ytr = np.asarray(X[tr], dtype=np.float32), y[tr]
Xva = np.asarray(X[va], dtype=np.float32)
print(f"layer {a.layer} level {a.level}: train {Xtr.shape} val {Xva.shape} frac_target {ytr.mean():.3f}", flush=True)

summary = {}


def save(d, name):
    d.name = name
    torch.save(d.state(), f"{out}/{name}.pt")
    summary[name] = dict(n_features=int(d.n_features), **{k: v for k, v in d.meta.items() if np.isscalar(v)})


t = time.time()
d = fit_pca(Xtr, a.k_lin)
d.meta["val_fvu"] = linear_fvu(d, Xva)
save(d, "pca")
print(f"pca done {time.time() - t:.0f}s val_fvu={d.meta['val_fvu']:.3f}", flush=True)

t = time.time()
rng = np.random.default_rng(0)
sub = rng.choice(len(Xtr), min(a.ica_max_n, len(Xtr)), replace=False)
d = fit_ica(Xtr[sub], a.k_lin, max_iter=a.ica_max_iter)
d.meta["val_fvu"] = linear_fvu(d, Xva)
save(d, "ica")
print(f"ica done {time.time() - t:.0f}s n_iter={d.meta['n_iter']}", flush=True)

save(fit_diffmeans(Xtr, ytr), "diffmeans")
sub = rng.choice(len(Xtr), min(200000, len(Xtr)), replace=False)
save(fit_probe(Xtr[sub], ytr[sub]), "probe")
mu = Xtr.mean(0)
save(random_dictionary(Xtr.shape[1], 16, mu, seed=0), "random")
C = np.cov(Xtr[sub].T)
w, V = np.linalg.eigh(C)
save(random_dictionary(Xtr.shape[1], 16, mu, seed=1, cov_sqrt=(V * np.sqrt(np.maximum(w, 0))).astype(np.float32)), "random_cov")

n_lat, k = a.sae_latents, a.sae_k
if a.level == "cell":  # far fewer samples: smaller dictionary, more epochs
    epochs, batch = max(a.sae_epochs * 25, 200), 1024
else:
    epochs, batch = a.sae_epochs, 4096
for s in range(a.sae_seeds):
    t = time.time()
    d = fit_sae(Xtr, n_latents=n_lat, k=k, epochs=epochs, batch=batch, seed=s, X_val=Xva)
    save(d, f"sae_s{s}")
    print(f"sae seed {s} done {time.time() - t:.0f}s", flush=True)

json.dump(summary, open(f"{out}/fit_summary.json", "w"), indent=1)
print("DONE", flush=True)
