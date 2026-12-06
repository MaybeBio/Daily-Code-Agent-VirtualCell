"""
Weighted reduced-rank ridge for knockdown-response prediction.

Model:   Y ~ X W,  rank(W) <= K
  X : (n_perturb, p)  gene features (diffusion kernel eigvecs, graphlets, ESM, ...)
  Y : (n_perturb, q)  DE profiles (pseudobulk logFC vs matched NTC)
  w : (n_perturb,)    row weights   -> reliability of each measured profile
  g : (q,)            column weights -> precision of each readout gene

Everything is closed form. No epochs. LOO over perturbations comes free
from the hat matrix, so lambda and K are chosen without refitting.

Row weights always matter. Column weights matter ONLY under the rank
constraint (plain ridge is separable across output columns).
"""
import numpy as np


# ----------------------------------------------------------------- weights
def row_weights(n_cells, kd_efficiency=None, cap=0.99):
    """Reliability of each perturbation's profile.

    Pseudobulk SE ~ 1/sqrt(n_cells), so precision ~ n_cells.
    A knockdown that didn't take is an uninformative row, not a null one.
    """
    w = np.asarray(n_cells, float)
    if kd_efficiency is not None:
        w = w * np.clip(np.asarray(kd_efficiency, float), 0.0, 1.0) ** 2
    w = np.clip(w, 1e-8, None)
    return w / w.mean()


def col_weights(control_var, floor_quantile=0.05):
    """Precision of each readout gene, from its variance in control cells.

    A gene that swings on its own carries less information per unit of
    logFC -- the fluctuation-dissipation argument, used as a weight.
    """
    v = np.asarray(control_var, float)
    v = np.maximum(v, np.quantile(v[v > 0], floor_quantile))
    g = 1.0 / v
    return g / g.mean()


# ------------------------------------------------------------------- core
class WeightedRRR:
    """Closed-form weighted ridge, optionally truncated to rank K."""

    def __init__(self, lam=1.0, rank=None):
        self.lam, self.rank = lam, rank

    def fit(self, X, Y, w=None, g=None):
        n, p = X.shape
        w = np.ones(n) if w is None else np.asarray(w, float)
        g = np.ones(Y.shape[1]) if g is None else np.asarray(g, float)
        self.g_ = g

        sw = np.sqrt(w)[:, None]
        Xw, Yw = X * sw, Y * sw                      # whiten rows

        # thin SVD once -> all lambdas cheap
        U, s, Vt = np.linalg.svd(Xw, full_matrices=False)
        self.U_, self.s_, self.Vt_ = U, s, Vt
        self.Yw_ = Yw

        d = s / (s ** 2 + self.lam)
        self.W_ = (Vt.T * d) @ (U.T @ Yw)            # (p, q) full-rank ridge

        if self.rank is not None:
            self.W_ = self._truncate(Xw, self.W_, g, self.rank)
        return self

    @staticmethod
    def _truncate(Xw, W, g, K):
        """Reinsel-Velu: project fitted values onto top-K right singular
        subspace, in the metric set by the column weights."""
        rg = np.sqrt(g)
        Fh = (Xw @ W) * rg                            # weighted fitted values
        _, _, Vt = np.linalg.svd(Fh, full_matrices=False)
        Vk = Vt[:K].T                                 # (q, K)
        return ((W * rg) @ Vk) @ (Vk.T / rg)

    def predict(self, Xnew, expr_mask=None):
        P = Xnew @ self.W_
        if expr_mask is not None:                     # context gating
            P = P * expr_mask
        return P

    # ---- LOO over perturbations, no refitting -------------------------
    def loo_residuals(self, lam=None):
        lam = self.lam if lam is None else lam
        f = self.s_ ** 2 / (self.s_ ** 2 + lam)
        h = (self.U_ ** 2) @ f                        # leverages
        Yhat = (self.U_ * f) @ (self.U_.T @ self.Yw_)
        return (self.Yw_ - Yhat) / (1.0 - h)[:, None]

    def loo_mse(self, lam=None):
        R = self.loo_residuals(lam)
        return float(np.mean(R ** 2))


def sweep_lambda(X, Y, w=None, lams=None):
    """Full LOO curve from one SVD."""
    lams = np.logspace(-4, 4, 40) if lams is None else lams
    m = WeightedRRR(lam=lams[0]).fit(X, Y, w=w)
    errs = np.array([m.loo_mse(l) for l in lams])
    return lams, errs, lams[int(errs.argmin())]


def rank_spectrum(X, Y, w=None, lam=1.0):
    """Singular values of the fitted operator = how many response programs
    the features can actually resolve. This is the 'number of modes'
    question, measured in the space that predicts."""
    m = WeightedRRR(lam=lam).fit(X, Y, w=w)
    sw = np.sqrt(np.ones(X.shape[0]) if w is None else w)[:, None]
    return np.linalg.svd((X * sw) @ m.W_, compute_uv=False)


# ---------------------------------------------------------------- metrics
def perturbation_discrimination(P, Y):
    """Normalised rank of the true profile among all candidates. 0 = perfect."""
    Pz = (P - P.mean(1, keepdims=True)) / (P.std(1, keepdims=True) + 1e-9)
    Yz = (Y - Y.mean(1, keepdims=True)) / (Y.std(1, keepdims=True) + 1e-9)
    S = Pz @ Yz.T / P.shape[1]                        # (pred, truth)
    n = S.shape[0]
    rank = (S > S[np.arange(n), np.arange(n)][:, None]).sum(1)
    return float(np.mean(rank / (n - 1)))


def de_overlap(P, Y, top=100):
    hits = []
    for i in range(P.shape[0]):
        a = set(np.argsort(-np.abs(Y[i]))[:top])
        b = set(np.argsort(-np.abs(P[i]))[:top])
        hits.append(len(a & b) / top)
    return float(np.mean(hits))


def delta_pearson(P, Y):
    r = [np.corrcoef(P[i], Y[i])[0, 1] for i in range(P.shape[0])]
    return float(np.nanmean(r))


def report(P, Y, tag=""):
    print(f"  {tag:<26} pdisc={perturbation_discrimination(P, Y):.4f}  "
          f"DE@100={de_overlap(P, Y):.3f}  r={delta_pearson(P, Y):.3f}")


# ------------------------------------------------------------------ demo
def diffusion_features(n_genes, p, seed=0):
    """Graph -> normalised Laplacian -> heat kernel -> leading eigvecs."""
    rng = np.random.default_rng(seed)
    pos = rng.normal(size=(n_genes, 6))
    D2 = ((pos[:, None] - pos[None]) ** 2).sum(-1)
    A = np.exp(-D2 / 2.0)
    np.fill_diagonal(A, 0)
    A[A < np.quantile(A, 0.97)] = 0                   # sparsify
    d = A.sum(1) + 1e-9
    L = np.eye(n_genes) - A / np.sqrt(np.outer(d, d))
    ev, V = np.linalg.eigh(L)
    H = V[:, :p] * np.exp(-1.0 * ev[:p])              # heat kernel, t=1
    return H / (np.linalg.norm(H, axis=1, keepdims=True) + 1e-9)


def make_demo(n=1200, p=200, q=2500, K_true=12, seed=1):
    rng = np.random.default_rng(seed)
    X = diffusion_features(n, p, seed)
    B = rng.normal(size=(p, K_true)) / np.sqrt(p)
    C = rng.normal(size=(K_true, q)) * rng.gamma(2, .5, (K_true, 1))
    W = B @ C

    n_cells = rng.lognormal(4.5, .8, n).clip(15, 900)
    kd_eff = rng.beta(5, 2, n)
    silent = rng.random(n) < .22                      # gene not expressed -> null
    kd_eff[silent] = 0.02

    gene_sd = rng.lognormal(-.6, .7, q)               # control variance
    signal = (X @ W) * kd_eff[:, None]
    noise = rng.normal(size=(n, q)) * gene_sd / np.sqrt(n_cells)[:, None]
    return X, signal + noise, n_cells, kd_eff, gene_sd ** 2, W


def demo():
    np.set_printoptions(precision=3, suppress=True)
    X, Y, ncell, kd, cvar, _ = make_demo()
    n = X.shape[0]
    rng = np.random.default_rng(7)
    te = rng.permutation(n)[:300]
    tr = np.setdiff1d(np.arange(n), te)

    w = row_weights(ncell[tr], kd[tr])
    g = col_weights(cvar)

    lams, errs, lam = sweep_lambda(X[tr], Y[tr], w=w)
    print(f"\nLOO-optimal lambda = {lam:.4g}   (LOO MSE {errs.min():.4f})")

    s = rank_spectrum(X[tr], Y[tr], w=w, lam=lam)
    frac = np.cumsum(s ** 2) / (s ** 2).sum()
    print("operator spectrum, first 20:", s[:20] / s[0])
    print("rank for 90% of fitted energy:", int(np.searchsorted(frac, .90)) + 1)

    print("\nheld-out perturbations:")
    report(np.tile(Y[tr].mean(0), (len(te), 1)), Y[te], "context mean")
    report(WeightedRRR(lam, None).fit(X[tr], Y[tr]).predict(X[te]), Y[te],
           "ridge, unweighted")
    report(WeightedRRR(lam, None).fit(X[tr], Y[tr], w=w).predict(X[te]), Y[te],
           "ridge, row-weighted")
    for K in (5, 12, 25, 60):
        m = WeightedRRR(lam, K).fit(X[tr], Y[tr], w=w, g=g)
        report(m.predict(X[te]), Y[te], f"WRRR K={K} (+col weights)")
    m = WeightedRRR(lam, 12).fit(X[tr], Y[tr], w=w)
    report(m.predict(X[te]), Y[te], "WRRR K=12, no col weights")


if __name__ == "__main__":
    demo()
