"""Pieces shared by the probe harness and the analyses: data, splits, the linear probes and the PCA-50 baseline.

Every probe is fitted on training cells with its penalty chosen on validation cells from one grid:
  cell type   multinomial logistic regression (L-BFGS from zero), penalty chosen by validation macro-F1
  continuous  closed-form ridge regression, penalty (x number of training cells) chosen by mean validation R^2
"""
from types import SimpleNamespace

import numpy as np
import scanpy as sc
import torch
from sklearn.decomposition import PCA
from sklearn.metrics import f1_score

DEV = "cuda"
CLS_L2 = [1e-5, 1e-4, 1e-3, 1e-2]          # weight on ||W||^2 added to the mean cross-entropy
RIDGE_L2 = [1e-2, 1e-1, 1, 10, 100, 1000]  # multiplied by the number of training cells
MODELS = {"scgpt": 12, "geneformer": 12, "uce33": 33}  # model -> last layer
FRACS = ["100", "050", "025", "010"]  # thinned copies of 3,000 held-out cells (percent of counts kept)


def labels(values, train):
    """Integer labels of the classes seen in training cells, -1 for the rest."""
    values = np.asarray(values).astype(str)
    lut = {c: i for i, c in enumerate(sorted(set(values[train])))}
    return np.array([lut.get(c, -1) for c in values]), len(lut)


def remove_means(Y, lab, train):
    """Subtract from every cell the training mean of its class."""
    R = Y.copy()
    for c in np.unique(lab[train]):
        R[lab == c] -= Y[train][lab[train] == c].mean(0)
    return R


def load(path="data/pbmc50k.h5ad", backed=None):
    """The dataset with its splits, cell-type (l2) labels, proteins and within-type protein residuals."""
    ad = sc.read_h5ad(path, backed=backed)
    split = ad.obs["split"].astype(str).values
    S = {s: np.where(split == s)[0] for s in ["train", "val", "test_id", "test_ood"]}
    y, n_cls = labels(ad.obs["celltype.l2"], S["train"])
    P = np.asarray(ad.obsm["protein"], dtype=np.float32)
    return SimpleNamespace(ad=ad, obs=ad.obs, S=S, y=y, n_cls=n_cls, P=P, Pr=remove_means(P, y, S["train"]))


def standardise(x, train):
    """z-score with training statistics, on the GPU, dropping constant features."""
    X = x if torch.is_tensor(x) else torch.as_tensor(np.asarray(x, dtype=np.float32), device=DEV)
    mu, sd = X[train].mean(0), X[train].std(0)
    return ((X - mu) / (sd + 1e-6))[:, sd > 1e-8]


def pearson_cols(a, b):
    a = a - a.mean(0); b = b - b.mean(0)
    return (a * b).sum(0) / (a.norm(dim=0) * b.norm(dim=0) + 1e-8)


def r2_cols(yh, yt):
    return 1 - ((yh - yt) ** 2).sum(0) / ((yt - yt.mean(0)) ** 2).sum(0)


def macro_f1(y, pred):
    """Macro-F1 over cells whose class was seen in training (y >= 0)."""
    pred = pred.cpu().numpy() if torch.is_tensor(pred) else pred
    ok = y >= 0
    return f1_score(y[ok], pred[ok], average="macro")


def fit_logreg(X, y, n_cls, l2, tolerance_grad=1e-6):
    """Multinomial logistic regression from zero: mean cross-entropy + l2 * ||W||^2, at most 300 L-BFGS iterations."""
    W = torch.zeros(X.shape[1], n_cls, device=DEV, requires_grad=True)
    b = torch.zeros(n_cls, device=DEV, requires_grad=True)
    opt = torch.optim.LBFGS([W, b], lr=1.0, max_iter=300, history_size=20, tolerance_grad=tolerance_grad,
                            tolerance_change=1e-9, line_search_fn="strong_wolfe")
    y = torch.as_tensor(y, device=DEV)

    def closure():
        opt.zero_grad()
        loss = torch.nn.functional.cross_entropy(X @ W + b, y) + l2 * (W ** 2).sum()
        loss.backward()
        return loss

    opt.step(closure)
    return W.detach(), b.detach()


def fit_cls(X, y, n_cls, tr, va):
    """Cell-type probe: one fit per penalty, the best validation macro-F1 wins. Returns W, b, penalty, val macro-F1."""
    best = None
    for l2 in CLS_L2:
        W, b = fit_logreg(X[tr], y[tr], n_cls, l2)
        with torch.no_grad():
            v = macro_f1(y[va], (X[va] @ W + b).argmax(1))
        if best is None or v > best[3]:
            best = (W, b, l2, v)
    return best


def ridge(X, Y, tr, va):
    """Ridge regression with the penalty chosen by mean validation R^2. Returns W, intercept, penalty."""
    Xtr, ymu = X[tr], Y[tr].mean(0)
    if len(tr) >= X.shape[1]:
        evals, evecs = torch.linalg.eigh((Xtr.T @ Xtr).double())
        proj = evecs.T @ (Xtr.T @ (Y[tr] - ymu)).double()
        solve = lambda lam: (evecs @ (proj / (evals + lam * len(tr))[:, None])).float()
    else:  # fewer cells than features: dual form
        evals, evecs = torch.linalg.eigh((Xtr @ Xtr.T).double())
        proj = evecs.T @ (Y[tr] - ymu).double()
        solve = lambda lam: (Xtr.T.double() @ (evecs @ (proj / (evals + lam * len(tr))[:, None]))).float()
    best = None
    for lam in RIDGE_L2:
        W = solve(lam)
        yv = Y[va]
        v = -((X[va] @ W + ymu - yv) ** 2).sum(0).div(((yv - yv.mean(0)) ** 2).sum(0)).mean().item()
        if best is None or v > best[0]:
            best = (v, W, lam)
    return best[1], ymu, best[2]


def lognorm(ad, genes, lib=None):
    """log1p of counts per 10^4, normalised by the total over all genes, for the selected genes."""
    lib = np.asarray(ad.X.sum(1)).ravel() if lib is None else lib
    return np.log1p(ad[:, genes].X.multiply(1e4 / lib[:, None]).toarray()).astype(np.float32)


def hvg2000(ad, train):
    """The 2,000 Seurat highly variable genes of the training cells (boolean mask over genes)."""
    t = ad[train].copy()
    sc.pp.normalize_total(t, target_sum=1e4); sc.pp.log1p(t)
    sc.pp.highly_variable_genes(t, n_top_genes=2000, flavor="seurat")
    return t.var["highly_variable"].values


def pca50(H, train):
    """PCA-50 of log-normalised HVGs H: standardised and clipped with training statistics, 768 randomised components
    fitted on training cells, the first 50 kept in float16. Returns a function that applies it to any such matrix."""
    mu, sd = H[train].mean(0), H[train].std(0) + 1e-6
    z = lambda x: np.clip((x - mu) / sd, -10, 10)
    pca = PCA(n_components=768, svd_solver="randomized", random_state=0).fit(z(H[train]))
    return lambda x: pca.transform(z(x))[:, :50].astype(np.float16).astype(np.float32)
