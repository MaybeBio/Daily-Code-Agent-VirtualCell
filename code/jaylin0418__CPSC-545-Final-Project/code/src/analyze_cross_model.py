"""Do the three models converge on the same representation, and is it the one PCA finds?

Linear CKA between mean-pooled hidden states on 6,000 held-out-donor cells:
  * between every pair of layers of different models (and of the same model),
  * between every layer and the references PCA-50 / HVG-2000 / sequencing depth / cell-type one-hot.
CKA is also computed after the cell-type means are removed from every representation ("within type"), which
asks whether the models agree on the variation among cells of the same type that carries the protein signal.

Writes results/cross_model_layers.csv (long format) and results/cross_model_refs.csv.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import torch

from common import DEV as dev, MODELS

ad = sc.read_h5ad("data/pbmc50k.h5ad", backed="r")
obs = ad.obs
te = np.where(obs["split"].astype(str).values == "test_ood")[0]
idx = np.sort(np.random.default_rng(0).choice(te, min(6000, len(te)), replace=False))
ct = pd.factorize(obs["celltype.l2"].astype(str).values[idx])[0]
ct_t = torch.as_tensor(ct, device=dev)
onehot = torch.nn.functional.one_hot(ct_t).float()


def centre(X, within):
    X = X - X.mean(0)
    if within:  # remove the mean of each cell type
        M = (onehot.T @ X) / onehot.sum(0)[:, None]
        X = X - onehot @ M
    return X


def cka(X, Y):
    """Linear CKA of column-centred matrices (feature-space form)."""
    xy = (X.T @ Y).pow(2).sum()
    return (xy / ((X.T @ X).pow(2).sum().sqrt() * (Y.T @ Y).pow(2).sum().sqrt())).item()


H = {}
for m, L in MODELS.items():
    E = np.load(f"emb/{m}_mean.npy", mmap_mode="r")
    layers = list(range(L + 1)) if L == 12 else list(range(0, 34, 3))
    for l in layers:
        H[(m, l)] = torch.as_tensor(np.asarray(E[idx, l], dtype=np.float64), device=dev)
REF = {b: torch.as_tensor(np.load(f"emb/base_{b}.npy")[idx].astype(np.float64), device=dev) for b in ["pca50", "hvg2000"]}
REF["depth"] = torch.as_tensor(obs["log_ncounts"].values[idx][:, None].astype(np.float64), device=dev)
REF["celltype"] = onehot.double()
onehot = onehot.double()

rows, refs = [], []
for within in [False, True]:
    C = {k: centre(v, within) for k, v in H.items()}
    R = {k: centre(v, within) for k, v in REF.items() if not (within and k == "celltype")}
    keys = list(C)
    for i, a in enumerate(keys):
        for b in keys[i:]:
            v = cka(C[a], C[b])
            rows.append(dict(within_type=within, model_a=a[0], layer_a=a[1], model_b=b[0], layer_b=b[1], cka=v))
            if a != b:
                rows.append(dict(within_type=within, model_a=b[0], layer_a=b[1], model_b=a[0], layer_b=a[1], cka=v))
        for r, Rv in R.items():
            refs.append(dict(within_type=within, model=a[0], layer=a[1], ref=r, cka=cka(C[a], Rv)))
    for r1 in R:
        for r2 in R:
            if r1 < r2:
                refs.append(dict(within_type=within, model=r1, layer=-1, ref=r2, cka=cka(R[r1], R[r2])))
d = pd.DataFrame(rows); d.to_csv("results/cross_model_layers.csv", index=False)
f = pd.DataFrame(refs); f.to_csv("results/cross_model_refs.csv", index=False)
pd.set_option("display.width", 220)
last = MODELS
for within in [False, True]:
    print("within_type =", within)
    q = d[d.within_type == within]
    print("last-layer CKA between models:")
    for a in last:
        print("  ", a, {b: round(q[(q.model_a == a) & (q.layer_a == last[a]) & (q.model_b == b) & (q.layer_b == last[b])].cka.iloc[0], 3) for b in last})
    print("layer-0 CKA between models:")
    for a in last:
        print("  ", a, {b: round(q[(q.model_a == a) & (q.layer_a == 0) & (q.model_b == b) & (q.layer_b == 0)].cka.iloc[0], 3) for b in last})
    print(f[f.within_type == within].pivot_table(index=["model", "layer"], columns="ref", values="cka").round(3).to_string())
