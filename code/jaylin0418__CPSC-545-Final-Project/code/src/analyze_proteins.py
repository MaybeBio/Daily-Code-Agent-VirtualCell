"""Per-protein view of the within-type protein target in blood (fixed split).

Ridge probes (as in probe.py) on PCA-50 and on the last layer of each model predict the 224 within-type protein
residuals, and the Pearson r of every protein on held-out donors is kept (the text compares Geneformer with PCA-50
protein by protein). Eleven proteins were measured with two antibody clones (names ending in -1 / -2; TCR-1/-2 and
Notch-1/-2 are different proteins): the correlation between the residuals of the two clones shows how reproducible the
target is (Table S5). Writes results/protein_per_marker.csv and results/protein_clone_reliability.csv.
"""
import re

import numpy as np
import pandas as pd
import torch

from common import DEV, MODELS, load, pearson_cols, ridge, standardise

D = load()
tr, va, te = D.S["train"], D.S["val"], D.S["test_ood"]
names = [str(n) for n in D.ad.uns["protein_names"]]
Y = torch.as_tensor(D.Pr, device=DEV)
REPS = {"pca50": np.load("emb/base_pca50.npy")}
REPS |= {f"{m}_last": np.load(f"emb/{m}_mean.npy", mmap_mode="r")[:, L] for m, L in MODELS.items()}

rows = []
for rep, x in REPS.items():
    X = standardise(x, tr)
    W, ymu, _ = ridge(X, Y, tr, va)
    rows += [dict(rep=rep, protein=n, r=float(v)) for n, v in zip(names, pearson_cols(X[te] @ W + ymu, Y[te]).cpu().numpy())]
d = pd.DataFrame(rows)
d.to_csv("results/protein_per_marker.csv", index=False)
w = d.pivot(index="protein", columns="rep", values="r")
print(f"Geneformer's last layer is above PCA-50 for {100 * (w.geneformer_last > w.pca50).mean():.0f}% of the proteins")

pairs = {}
for i, n in enumerate(names):
    k = re.match(r"(.+)-([12])$", n)
    if k and k.group(1) not in ("TCR", "Notch"):
        pairs.setdefault(k.group(1), {})[k.group(2)] = i
rel = []
for prot, ij in pairs.items():
    if len(ij) == 2:
        a, b = Y[te][:, ij["1"]], Y[te][:, ij["2"]]
        rel.append(dict(protein=prot, clone_clone_r=pearson_cols(a[:, None], b[:, None]).item(),
                        **{rep: (w.loc[f"{prot}-1", rep] + w.loc[f"{prot}-2", rep]) / 2 for rep in REPS}))
r = pd.DataFrame(rel)
r.to_csv("results/protein_clone_reliability.csv", index=False)
print(r.round(3).to_string(index=False))
