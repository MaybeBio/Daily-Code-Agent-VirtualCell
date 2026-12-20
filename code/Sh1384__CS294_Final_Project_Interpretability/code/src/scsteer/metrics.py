"""Steering-evaluation metrics (all operate on numpy arrays of cells x dims / cells x genes).

Notation: R = unsteered source cells (resting), S = the same cells after steering,
A = real target cells (activated). Reference statistics / probes are fit on TRAIN cells
only; metrics are computed on held-out cells.
"""
from __future__ import annotations

import numpy as np
from scipy import stats


# ----------------------------------------------------------------------------- embedding-space
def energy_distance(X: np.ndarray, Y: np.ndarray, max_n: int = 2000, seed: int = 0) -> float:
    rng = np.random.default_rng(seed)
    if len(X) > max_n:
        X = X[rng.choice(len(X), max_n, replace=False)]
    if len(Y) > max_n:
        Y = Y[rng.choice(len(Y), max_n, replace=False)]
    from scipy.spatial.distance import cdist

    return float(2 * cdist(X, Y).mean() - cdist(X, X).mean() - cdist(Y, Y).mean())


class EmbeddingReference:
    """Final-layer reference fitted on unsteered TRAIN cells: whitening (PCA), a
    source-vs-target logistic probe, the class-mean axis, and nuisance probes
    (e.g. cell subtype, donor) used to measure preservation of unrelated properties."""

    def __init__(self, E: np.ndarray, y: np.ndarray, nuisance: dict[str, np.ndarray] | None = None, n_pc: int = 50):
        from sklearn.decomposition import PCA
        from sklearn.linear_model import LogisticRegression

        self.pca = None if n_pc is None else PCA(n_components=min(n_pc, E.shape[1]), whiten=True, random_state=0).fit(E)
        Z = self.z(E)
        self.clf = LogisticRegression(C=1.0, max_iter=2000).fit(Z, y)
        self.mu0, self.mu1 = Z[y == 0].mean(0), Z[y == 1].mean(0)
        ax = self.mu1 - self.mu0
        self.gap = float(np.linalg.norm(ax))
        self.axis = ax / self.gap
        self.nuis = {}
        for k, lab in (nuisance or {}).items():
            lab = np.asarray(lab).astype(str)
            if len(np.unique(lab)) < 2:
                continue
            self.nuis[k] = LogisticRegression(C=1.0, max_iter=2000).fit(Z, lab)

    def z(self, E):
        E = np.asarray(E, dtype=np.float32)
        return E if self.pca is None else self.pca.transform(E)

    def evaluate(self, E_R, E_S, E_A, nuis_R: dict[str, np.ndarray] | None = None,
                 A_groups: np.ndarray | None = None, R_groups: np.ndarray | None = None) -> dict:
        """E_R/E_S: paired unsteered/steered source cells; E_A: real target cells (held out)."""
        ZR, ZS, ZA = self.z(E_R), self.z(E_S), self.z(E_A)
        out = {}
        # --- effectiveness
        out["probe_frac_target"] = float(self.clf.predict(ZS).mean())
        out["probe_logit_shift"] = float((self.clf.decision_function(ZS) - self.clf.decision_function(ZR)).mean())
        d = ZS - ZR
        along = d @ self.axis
        out["axis_shift"] = float(along.mean() / self.gap)  # 1.0 = moved the full resting->activated gap
        ed0 = energy_distance(ZR, ZA)
        ed1 = energy_distance(ZS, ZA)
        out["ed_to_target"] = ed1
        out["ed_reduction"] = float(1 - ed1 / ed0)  # 1 = distribution matches real activated cells
        # --- specificity
        tot = np.linalg.norm(d, axis=1)
        out["displacement"] = float(tot.mean() / self.gap)
        out["off_axis"] = float(np.sqrt(np.maximum(tot ** 2 - along ** 2, 0)).mean() / self.gap)
        out["selectivity"] = float((along ** 2).sum() / (tot ** 2).sum() * np.sign(along.mean())) if tot.sum() > 0 else 0.0
        # nuisance preservation: do steered cells keep the labels the probes gave / the true labels?
        for k, clf in self.nuis.items():
            pr, ps = clf.predict(ZR), clf.predict(ZS)
            out[f"keep_{k}"] = float((pr == ps).mean())
            # class-balanced version: mean over original classes of the per-class keep rate, so that a
            # collapse of all cells onto one label scores 1/n_classes (chance) regardless of class mix
            out[f"keepbal_{k}"] = float(np.mean([(ps[pr == c] == c).mean() for c in clf.classes_ if (pr == c).any()]))
            if nuis_R is not None and k in nuis_R:
                lab = np.asarray(nuis_R[k]).astype(str)
                out[f"acc_{k}_steered"] = float((ps == lab).mean())
                out[f"acc_{k}_base"] = float((pr == lab).mean())
        # subtype-consistent matching: is the steered cell's nearest real target cell of the same group?
        if A_groups is not None and R_groups is not None:
            from sklearn.neighbors import NearestNeighbors

            nn = NearestNeighbors(n_neighbors=15).fit(ZA)
            _, idx = nn.kneighbors(ZS)
            A_groups, R_groups = np.asarray(A_groups).astype(str), np.asarray(R_groups).astype(str)
            out["nn_group_match"] = float((A_groups[idx] == R_groups[:, None]).mean())
            _, idx0 = nn.kneighbors(ZR)
            out["nn_group_match_base"] = float((A_groups[idx0] == R_groups[:, None]).mean())
        # kNN target fraction among real held-out cells of both classes
        from sklearn.neighbors import NearestNeighbors

        ref = np.vstack([ZR, ZA])
        lab = np.r_[np.zeros(len(ZR)), np.ones(len(ZA))]
        nn = NearestNeighbors(n_neighbors=15).fit(ref)
        _, idx = nn.kneighbors(ZS)
        out["knn_frac_target"] = float(lab[idx].mean())
        return out


# ----------------------------------------------------------------------------- expression-space
def geneset_z(delta: np.ndarray, genes: list[str], geneset: list[str], base: np.ndarray | None = None,
              n_perm: int = 1000, n_bins: int = 10, seed: int = 0) -> tuple[float, float, int]:
    """Mean delta over the gene set, z-scored against random gene sets matched on baseline
    expression bin. Returns (mean_delta, z, n_genes_found)."""
    rng = np.random.default_rng(seed)
    gi = {g: i for i, g in enumerate(genes)}
    idx = np.array([gi[g] for g in geneset if g in gi], dtype=int)
    ok = np.isfinite(delta)
    idx = idx[ok[idx]]
    if len(idx) < 5:
        return np.nan, np.nan, len(idx)
    obs = delta[idx].mean()
    pool = np.where(ok)[0]
    if base is not None:
        q = np.quantile(base[pool], np.linspace(0, 1, n_bins + 1)[1:-1])
        b = np.digitize(base, q)
        bins = [pool[b[pool] == k] for k in range(n_bins)]
        counts = np.bincount(b[idx], minlength=n_bins)
        null = np.zeros(n_perm)
        for k in range(n_bins):
            if counts[k] == 0:
                continue
            samp = rng.choice(bins[k], size=(n_perm, counts[k]), replace=True)
            null += delta[samp].sum(1)
        null /= len(idx)
    else:
        null = delta[rng.choice(pool, size=(n_perm, len(idx)), replace=True)].mean(1)
    return float(obs), float((obs - null.mean()) / (null.std() + 1e-12)), len(idx)


def signature_agreement(delta: np.ndarray, genes: list[str], sig: dict[str, float], top: int = 200) -> dict:
    """Agreement between a steering-induced per-gene delta and an experimental logFC signature."""
    gi = {g: i for i, g in enumerate(genes)}
    common = [g for g in sig if g in gi and np.isfinite(delta[gi[g]]) and np.isfinite(sig[g])]
    if len(common) < 20:
        return dict(n=len(common))
    d = np.array([delta[gi[g]] for g in common])
    s = np.array([sig[g] for g in common])
    out = dict(n=len(common), spearman=float(stats.spearmanr(d, s)[0]), pearson=float(stats.pearsonr(d, s)[0]))
    from sklearn.metrics import roc_auc_score

    k = min(top, len(common) // 5)
    order = np.argsort(s)
    up, dn = np.zeros(len(s), bool), np.zeros(len(s), bool)
    up[order[-k:]] = True
    dn[order[:k]] = True
    out["auroc_up"] = float(roc_auc_score(up, d))
    out["auroc_down"] = float(roc_auc_score(dn, -d))
    out["sign_acc_top"] = float((np.sign(d[up | dn]) == np.sign(s[up | dn])).mean())
    return out


def auroc_features(F: np.ndarray, y: np.ndarray) -> np.ndarray:
    """AUROC of every feature column for a binary label (rank-based, vectorised)."""
    y = np.asarray(y).astype(bool)
    r = stats.rankdata(F, axis=0)
    n1, n0 = y.sum(), (~y).sum()
    return (r[y].sum(0) - n1 * (n1 + 1) / 2) / (n1 * n0)


def score_genesets(logX: np.ndarray, genes: list[str], genesets: dict[str, list[str]], ctrl_size: int = 50,
                   n_bins: int = 25, seed: int = 0) -> dict[str, np.ndarray]:
    """Scanpy-style score_genes on a dense/sparse log-normalised matrix: mean of set genes
    minus mean of expression-matched control genes. Returns {program: [cells]}."""
    import scipy.sparse as sp

    rng = np.random.default_rng(seed)
    mean = np.asarray(logX.mean(0)).ravel()
    order = np.argsort(np.argsort(mean))
    bins = (order * n_bins // len(mean)).astype(int)
    gi = {g: i for i, g in enumerate(genes)}
    out = {}
    for name, gs in genesets.items():
        idx = np.array([gi[g] for g in gs if g in gi], dtype=int)
        if len(idx) < 5:
            continue
        ctrl = []
        for b in np.unique(bins[idx]):
            cand = np.setdiff1d(np.where(bins == b)[0], idx)
            ctrl.append(rng.choice(cand, size=min(ctrl_size, len(cand)), replace=False))
        ctrl = np.concatenate(ctrl)
        a = np.asarray(logX[:, idx].mean(1)).ravel()
        c = np.asarray(logX[:, ctrl].mean(1)).ravel()
        out[name] = a - c
    return out
