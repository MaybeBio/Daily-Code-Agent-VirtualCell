"""A small masked-gene model on PBMC3k, the pretraining idea behind single-cell foundation models, scored
against simple baselines.

Input: log-normalised expression of the 1,838 highly variable genes for each cell.
Pretraining: hide 30% of a cell's genes and predict them from the rest (MLP encoder -> 128-d embedding ->
decoder). Trained on 80% of cells; everything is scored on the held-out 20%.

  1. Masked-gene reconstruction (held-out cells, same masks for every method):
       gene mean | PCA (50 components, fitted on training cells) | k-nearest training cells | masked model
  2. Label efficiency: cell-type classification with a linear probe trained on 1%, 5%, 20% or 100% of the
     training cells' labels, using the model embedding, PCA-50, raw genes, or an untrained (random) encoder.
Caveat: the cell-type labels come from Louvain clustering on a PCA of these same genes, so PCA has a built-in
advantage on task 2.
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import train_test_split
from sklearn.neighbors import NearestNeighbors

from .data import RAW, ROOT, pbmc

MASK = 0.3


def load_matrix():
    import anndata as ad
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        hv = ad.read_h5ad(RAW / "pbmc3k.h5ad").var_names
    a = pbmc()
    X = a[:, hv].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    return X.astype(np.float32), a.obs.cell_type.values, list(hv)


class MaskedGeneModel(nn.Module):
    def __init__(self, n_genes: int, hidden: int = 512, emb: int = 128, dropout: float = 0.1):
        super().__init__()
        self.enc = nn.Sequential(nn.Linear(2 * n_genes, hidden), nn.GELU(), nn.Dropout(dropout), nn.Linear(hidden, emb))
        self.dec = nn.Sequential(nn.GELU(), nn.Linear(emb, hidden), nn.GELU(), nn.Linear(hidden, n_genes))

    def encode(self, x, mask=None):
        if mask is None:
            mask = torch.zeros_like(x)
        return self.enc(torch.cat([x * (1 - mask), mask], dim=1))

    def forward(self, x, mask):
        return self.dec(self.encode(x, mask))


def train_model(Xtr, epochs=150, seed=0, lr=1e-3, batch=128):
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    m = MaskedGeneModel(Xtr.shape[1])
    opt = torch.optim.AdamW(m.parameters(), lr=lr, weight_decay=1e-4)
    X = torch.tensor(Xtr)
    hist = []
    for ep in range(epochs):
        m.train()
        perm = rng.permutation(len(X))
        tot = 0.0
        for i in range(0, len(X), batch):
            xb = X[perm[i:i + batch]]
            mask = (torch.rand_like(xb) < MASK).float()
            pred = m(xb, mask)
            loss = (((pred - xb) ** 2) * mask).sum() / mask.sum()
            opt.zero_grad(); loss.backward(); opt.step()
            tot += loss.item() * len(xb)
        hist.append(tot / len(X))
    m.eval()
    return m, hist


def reconstruction_study(Xtr, Xte, model, seed=0, k=15):
    rng = np.random.default_rng(seed + 100)
    mask = rng.random(Xte.shape) < MASK
    gm = Xtr.mean(0)
    preds = {}
    preds["gene_mean"] = np.broadcast_to(gm, Xte.shape)
    filled = np.where(mask, gm, Xte)
    pca = PCA(50, random_state=seed).fit(Xtr)
    preds["pca_50"] = pca.inverse_transform(pca.transform(filled))
    # kNN on observed genes only: z-score with training stats, zero the masked entries
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-6
    Ztr, Zte = (Xtr - mu) / sd, np.where(mask, 0.0, (Xte - mu) / sd)
    knn_pred = np.zeros_like(Xte)
    for i in range(len(Xte)):
        obs = ~mask[i]
        d = ((Ztr[:, obs] - Zte[i, obs]) ** 2).sum(1)
        nn_idx = np.argpartition(d, k)[:k]
        knn_pred[i] = Xtr[nn_idx].mean(0)
    preds["knn_15"] = knn_pred
    with torch.no_grad():
        preds["masked_model"] = model(torch.tensor(Xte), torch.tensor(mask.astype(np.float32))).numpy()
    out = {}
    truth = Xte[mask]
    nz = truth > 0
    for name, p in preds.items():
        v = p[mask]
        out[name] = {"mse_masked": float(np.mean((v - truth) ** 2)),
                     "mse_masked_nonzero": float(np.mean((v[nz] - truth[nz]) ** 2)),
                     "pearson_masked": float(np.corrcoef(v, truth)[0, 1])}
    return out


def label_efficiency(Etr: dict, Ete: dict, ytr, yte, fracs=(0.01, 0.05, 0.2, 1.0), seeds=range(10)):
    classes = np.unique(ytr)
    res = {name: {} for name in Etr}
    for f in fracs:
        scores = {name: [] for name in Etr}
        for s in seeds:
            rng = np.random.default_rng(s)
            idx = []
            for c in classes:  # at least one labelled cell per type
                pool = np.flatnonzero(ytr == c)
                n = max(1, int(round(f * len(pool))))
                idx.extend(rng.choice(pool, n, replace=False))
            idx = np.array(idx)
            for name in Etr:
                clf = LogisticRegression(max_iter=3000, C=1.0).fit(Etr[name][idx], ytr[idx])
                scores[name].append(f1_score(yte, clf.predict(Ete[name]), average="macro"))
        for name in Etr:
            res[name][str(f)] = {"macro_f1_mean": float(np.mean(scores[name])), "macro_f1_sd": float(np.std(scores[name])),
                                 "labelled_cells": int(sum(max(1, int(round(f * (ytr == c).sum()))) for c in classes))}
    return res


def main(seed: int = 0):
    X, y, genes = load_matrix()
    tr, te = train_test_split(np.arange(len(X)), test_size=0.2, random_state=seed, stratify=y)
    Xtr, Xte, ytr, yte = X[tr], X[te], y[tr], y[te]
    model, hist = train_model(Xtr, seed=seed)
    rec = reconstruction_study(Xtr, Xte, model, seed)
    torch.manual_seed(seed + 1)
    rand = MaskedGeneModel(X.shape[1]).eval()
    pca = PCA(50, random_state=seed).fit(Xtr)
    with torch.no_grad():
        emb = lambda m, A: m.encode(torch.tensor(A)).numpy()
        Etr = {"masked_model_embedding": emb(model, Xtr), "pca_50": pca.transform(Xtr), "raw_genes": Xtr,
               "random_encoder": emb(rand, Xtr)}
        Ete = {"masked_model_embedding": emb(model, Xte), "pca_50": pca.transform(Xte), "raw_genes": Xte,
               "random_encoder": emb(rand, Xte)}
    lab = label_efficiency(Etr, Ete, ytr, yte)
    # reconstruction repeated on two more train/test splits (fresh model each time)
    recs = [rec]
    for s2 in (1, 2):
        tr2, te2 = train_test_split(np.arange(len(X)), test_size=0.2, random_state=s2, stratify=y)
        m2, _ = train_model(X[tr2], seed=s2)
        recs.append(reconstruction_study(X[tr2], X[te2], m2, s2))
    rec_summary = {name: {metric: {"mean": float(np.mean([r[name][metric] for r in recs])),
                                   "sd": float(np.std([r[name][metric] for r in recs]))}
                          for metric in recs[0][name]} for name in recs[0]}
    model_best_all = all(min(r, key=lambda n: r[n]["mse_masked"]) == "masked_model" for r in recs)
    out = {"cells": int(len(X)), "genes": len(genes), "train_cells": int(len(tr)), "test_cells": int(len(te)),
           "mask_fraction": MASK, "epochs": len(hist), "final_train_loss": hist[-1],
           "reconstruction": rec, "reconstruction_3_splits": rec_summary,
           "masked_model_lowest_mse_on_every_split": model_best_all, "label_efficiency": lab}
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "model_study.json").write_text(json.dumps(out, indent=2))
    torch.save(model.state_dict(), ROOT / "results" / "masked_gene_model.pt")
    print(json.dumps({"reconstruction": rec, "label_efficiency": lab}, indent=1))


if __name__ == "__main__":
    main()
