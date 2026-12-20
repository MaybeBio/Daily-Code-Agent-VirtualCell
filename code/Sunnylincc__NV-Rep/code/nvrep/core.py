"""NV-Rep core: text-derived gene vectors -> cell embeddings -> supervised contrastive refinement.

This is a standalone version of the model used in the benchmark (02_benchmark/genept_lib.py and
02_benchmark/fm_plus_nvrep.py). Given the same inputs, seed and K it returns identical embeddings.

Stage 1  For each cell, take the top K genes by log-normalized expression, keep those that have a gene
         vector, and average their vectors weighted by expression. Two views are built per cell: all genes,
         and the same cell without housekeeping-like genes (detected in at least 90% of cells).
Stage 2  A projection head (linear 512, batch norm, ReLU, linear 128, L2 normalization) is trained with a
         supervised contrastive loss (temperature 0.07) on the labelled training cells only, with 10% of
         them held out for early stopping. Inputs are standardized with training-cell statistics.
K        Chosen inside the training cells by stratified 5-fold cross-validation (or leave-one-group-out),
         from K = 5, 10, 20, 50, 100, 200, scored by KNN accuracy (k = 10, cosine). Ties go to the smaller K.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.model_selection import StratifiedKFold
from sklearn.neighbors import KNeighborsClassifier
from sklearn.preprocessing import StandardScaler
from torch.utils.data import DataLoader, TensorDataset, random_split

K_CANDIDATES = (5, 10, 20, 50, 100, 200)


# ----------------------------------------------------------------------------- inputs
def load_gene_vectors(vectors_npy: str, genes_txt: str):
    """Gene vectors (genes x d) and their upper-case gene symbols, one per line."""
    gv = np.load(vectors_npy)
    names = open(genes_txt).read().split("\n")
    return gv, {g.upper(): i for i, g in enumerate(names)}


def lognorm(X) -> sp.csr_matrix:
    """Library-size normalize each cell to 10,000 counts, then log1p. X is cells x genes (raw counts)."""
    X = sp.csr_matrix(X, dtype=np.float32, copy=True)
    s = np.asarray(X.sum(1)).ravel()
    s[s == 0] = 1
    X = sp.diags(1e4 / s) @ X
    X.data = np.log1p(X.data)
    return sp.csr_matrix(X)


def housekeeping_mask(X, min_detection: float = 0.9) -> np.ndarray:
    """Genes detected in at least `min_detection` of cells. Label-free, so it may use all cells."""
    X = sp.csr_matrix(X, copy=True)   # comparisons can reorder the stored indices in place, so work on a copy
    return np.asarray((X > 0).mean(0)).ravel() >= min_detection


# ----------------------------------------------------------------------------- stage 1
def topk_embed(L: sp.csr_matrix, genes, gv: np.ndarray, gidx: dict, k: int = 20,
               exclude: np.ndarray | None = None) -> np.ndarray:
    """Expression-weighted mean of the gene vectors of each cell's top-k expressed genes.

    Genes in `exclude` are removed before the top k are chosen. Genes without a vector are dropped after
    the top k are chosen, as in the original implementation.
    """
    genes = np.asarray([g.upper() for g in genes])
    ok = np.ones(len(genes), bool) if exclude is None else ~exclude
    vec = np.array([gidx.get(g, -1) for g in genes])
    L = sp.csr_matrix(L)
    out = np.zeros((L.shape[0], gv.shape[1]), np.float32)
    for i in range(L.shape[0]):
        s, e = L.indptr[i], L.indptr[i + 1]
        c, v = L.indices[s:e], L.data[s:e]
        m = ok[c]
        c, v = c[m], v[m]
        if len(c) == 0:
            continue
        o = np.argsort(-v)[:k]
        c, v = c[o], v[o]
        h = vec[c] >= 0
        c, v = c[h], v[h]
        if len(c) and v.sum() > 0:
            out[i] = (gv[vec[c]] * v[:, None]).sum(0) / v.sum()
    return out


def two_views(L, genes, gv, gidx, k, hk):
    """View 1 with all genes, view 2 without housekeeping-like genes."""
    return topk_embed(L, genes, gv, gidx, k=k), topk_embed(L, genes, gv, gidx, k=k, exclude=hk)


# ----------------------------------------------------------------------------- stage 2
class Head(nn.Module):
    def __init__(self, d: int):
        super().__init__()
        self.fc1 = nn.Linear(d, 512, bias=False)
        self.bn1 = nn.BatchNorm1d(512)
        self.fc2 = nn.Linear(512, 128)

    def forward(self, x):
        return F.normalize(self.fc2(F.relu(self.bn1(self.fc1(x)))), dim=1)


def supcon(f: torch.Tensor, lab: torch.Tensor, t: float = 0.07) -> torch.Tensor:
    """Supervised contrastive loss (Khosla et al. 2020). f is cells x views x dim."""
    nv = f.shape[1]
    lab = lab.view(-1, 1)
    m = torch.eq(lab, lab.T).float()
    cf = torch.cat(torch.unbind(f, 1), 0)
    lg = cf @ cf.T / t
    lg = lg - lg.max(1, keepdim=True)[0].detach()
    m = m.repeat(nv, nv)
    lm = torch.ones_like(m) - torch.eye(m.shape[0])
    m = m * lm
    lp = lg - torch.log((torch.exp(lg) * lm).sum(1, keepdim=True) + 1e-12)
    return -((m * lp).sum(1) / (m.sum(1) + 1e-12)).mean()


def train_module(A: np.ndarray, V: np.ndarray, y, train_idx, seed: int = 42,
                 dropout_view: bool = False, max_epochs: int = 50, patience: int = 7) -> np.ndarray:
    """Train the projection head on training cells only; return refined embeddings (view 1) of all cells.

    A, V: the two views (cells x d). With dropout_view=True, V is ignored and the second view is feature
    dropout (p = 0.1) of A, which is how the module is added to scGPT and scFoundation.
    """
    y = np.asarray(y)
    tr = np.asarray(train_idx)
    A = StandardScaler().fit(A[tr]).transform(A).astype(np.float32)
    V = A.copy() if dropout_view else StandardScaler().fit(V[tr]).transform(V).astype(np.float32)
    torch.manual_seed(seed)
    cls = {c: i for i, c in enumerate(np.unique(y[tr]))}
    yi = torch.tensor([cls[c] for c in y[tr]])
    d = TensorDataset(torch.tensor(A[tr]), torch.tensor(V[tr]), yi)
    nv = int(len(d) * 0.1)
    a_, b_ = random_split(d, [len(d) - nv, nv], generator=torch.Generator().manual_seed(seed))
    tl = DataLoader(a_, batch_size=256, shuffle=True, drop_last=len(a_) > 256)
    vl = DataLoader(b_, batch_size=256)
    m = Head(A.shape[1])
    opt = torch.optim.Adam(m.parameters(), lr=1e-3, weight_decay=1e-6)
    best, bad, state = 1e9, 0, None
    aug = (lambda x: F.dropout(x, 0.1, training=True)) if dropout_view else (lambda x: x)
    for _ in range(max_epochs):
        m.train()
        for a, v, b in tl:
            if len(b) < 2:
                continue
            loss = supcon(torch.stack([m(aug(a)), m(aug(v))], 1), b)
            opt.zero_grad()
            loss.backward()
            opt.step()
        m.eval()
        with torch.no_grad():
            vls = np.mean([supcon(torch.stack([m(aug(a)), m(aug(v))], 1), b).item() for a, v, b in vl])
        if best - vls > 1e-4:
            best, bad, state = vls, 0, {k: x.clone() for k, x in m.state_dict().items()}
        else:
            bad += 1
            if bad >= patience:
                break
    m.load_state_dict(state)
    m.eval()
    with torch.no_grad():
        return m(torch.tensor(A)).numpy()


# ----------------------------------------------------------------------------- evaluation and K
def knn_predict(Z, y, train_idx, test_idx, k: int = 10):
    """KNN (k = 10, cosine) trained on train_idx. Returns predictions, class probabilities, classes."""
    y = np.asarray(y)
    clf = KNeighborsClassifier(k, metric="cosine").fit(Z[train_idx], y[train_idx])
    return clf.predict(Z[test_idx]), clf.predict_proba(Z[test_idx]), clf.classes_


def select_k(views: dict, y, train_idx, seed: int = 42, groups=None, ks=K_CANDIDATES):
    """Choose K inside the training cells only.

    views   {K: (view1, view2)} for every candidate K (label-free, so they may be computed on all cells).
    groups  None for stratified 5-fold CV; an array of group labels (one per cell) for leave-one-group-out
            with pooled accuracy, as in the held-out subtype task.
    Returns (chosen K, {K: inner accuracy}). Ties go to the smaller K.
    """
    y = np.asarray(y)
    tr = np.asarray(train_idx)
    scores = {}
    for K in ks:
        A, V = views[K]
        if groups is None:
            acc = []
            for itr, iva in StratifiedKFold(5, shuffle=True, random_state=seed).split(tr, y[tr]):
                Z = train_module(A, V, y, tr[itr], seed)
                p, _, _ = knn_predict(Z, y, tr[itr], tr[iva])
                acc.append((p == y[tr[iva]]).mean())
            scores[K] = float(np.mean(acc))
        else:
            g = np.asarray(groups)
            yt, pp = [], []
            for h in sorted(np.unique(g[tr])):
                iva = tr[g[tr] == h]
                itr = tr[g[tr] != h]
                Z = train_module(A, V, y, itr, seed)
                p, _, _ = knn_predict(Z, y, itr, iva)
                yt.append(y[iva])
                pp.append(p)
            scores[K] = float((np.concatenate(yt) == np.concatenate(pp)).mean())
    best = max(scores.values())
    return min(k for k, v in scores.items() if v >= best - 1e-12), scores


class NVRep:
    """Convenience wrapper. fit_transform builds both views, chooses K on the training cells (unless k is
    given), trains the module on the training cells and returns embeddings for all cells."""

    def __init__(self, gene_vectors: np.ndarray, gene_index: dict, k: int | None = None,
                 ks=K_CANDIDATES, seed: int = 42, hk_detection: float = 0.9):
        self.gv, self.gidx, self.k, self.ks, self.seed, self.hk_detection = gene_vectors, gene_index, k, ks, seed, hk_detection
        self.k_, self.inner_scores_ = None, None

    def fit_transform(self, counts, genes, y, train_idx, groups=None) -> np.ndarray:
        # Ties in expression are broken by the stored order of each cell's genes, so the input is copied once
        # and never modified; this keeps results identical to the benchmark scripts.
        counts = sp.csr_matrix(counts, dtype=np.float32, copy=True)
        L = lognorm(counts)
        hk = housekeeping_mask(counts, self.hk_detection)
        ks = [self.k] if self.k is not None else list(self.ks)
        views = {K: two_views(L, genes, self.gv, self.gidx, K, hk) for K in ks}
        if self.k is None:
            self.k_, self.inner_scores_ = select_k(views, y, train_idx, self.seed, groups, ks)
        else:
            self.k_ = self.k
        A, V = views[self.k_]
        return train_module(A, V, y, train_idx, self.seed)
