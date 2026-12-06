"""Label efficiency: how do probe scores depend on the number of labelled training cells?

For each representation (last layer of each scFM, PCA-50, HVG-2000) linear probes are fitted on random subsets of n
training cells, n in {100, 300, 1000, 3000, 10000, all}, 5 seeds each, with the penalty chosen on the full validation
split, and scored on held-out cells. The unsupervised steps (PCA, HVG selection, the scFMs themselves) are not refitted:
only labels are limited. The within-type protein target keeps the cell-type means of the full training split.

Writes <out>.csv with one row per representation, size and seed.
"""
import argparse

import numpy as np
import pandas as pd
import torch

from common import MODELS, fit_cls, load, macro_f1, pearson_cols, ridge, standardise, DEV

p = argparse.ArgumentParser()
p.add_argument("--data", default="data/pbmc50k.h5ad")
p.add_argument("--emb", default="emb")
p.add_argument("--out", default="results/label_efficiency.csv")
args = p.parse_args()

D = load(args.data, backed="r")
S, y = D.S, D.y
Pr = torch.as_tensor(D.Pr, device=DEV)


def fit(X, tr):
    """X standardised on the full training split; tr: labelled cells. Returns held-out macro-F1 and protein r."""
    va, te = D.S["val"], D.S["test_ood"]
    W, b, _, _ = fit_cls(X, y, D.n_cls, tr[y[tr] >= 0], va)
    with torch.no_grad():
        f1 = macro_f1(y[te], (X[te] @ W + b).argmax(1))
    Wr, ymu, _ = ridge(X, Pr, tr, va)
    return f1, pearson_cols(X[te] @ Wr + ymu, Pr[te]).mean().item()


REPS = [(m, f"{args.emb}/{m}_mean.npy", L) for m, L in MODELS.items()]
REPS += [(b, f"{args.emb}/base_{b}.npy", None) for b in ["pca50", "hvg2000"]]
SIZES = [100, 300, 1000, 3000, 10000, len(S["train"])]
rows = []
for name, f, L in REPS:
    E = np.load(f, mmap_mode="r")
    X = standardise(E[:, L] if L is not None else E, S["train"])
    for n in SIZES:
        for seed in range(1 if n == len(S["train"]) else 5):
            f1, r = fit(X, np.sort(np.random.default_rng(seed).choice(S["train"], n, replace=False)))
            rows.append(dict(rep=name, size=n, seed=seed, celltype_f1=f1, protein_resid_r=r))
    print("done", name, flush=True)
    del X
    torch.cuda.empty_cache()
d = pd.DataFrame(rows)
d.to_csv(args.out, index=False)
pd.set_option("display.width", 200)
print(d.groupby(["size", "rep"])[["celltype_f1", "protein_resid_r"]].mean().unstack("rep").round(3).to_string())
