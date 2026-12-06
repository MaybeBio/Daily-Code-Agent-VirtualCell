"""Does the control cells' covariance carry a line's response structure? A pilot.

Linear response: near a steady state, the shift caused by a small constant force
h on the network is delta = -A^-1 h; with the fluctuation-dissipation relation
(isotropic noise, detailed balance) that is proportional to C h, C the
covariance of the spontaneous cell-to-cell fluctuations. A knockdown is a force
on its target that does not depend on the line, while A (and so C) does. If
that holds even roughly, a response measured in donor line D carries over to
line X as

    delta_X = C_X (C_D + lam I)^-1 delta_D      ("fdt")

or, transporting the donor's fluctuation geometry onto X's,

    delta_X = C_X^1/2 (C_D + lam I)^-1/2 delta_D   ("sqrt")

using nothing about X but its control cells -- exactly what the challenge
gives. Both are compared with plain transfer (delta_D) and a per-gene
variance-ratio scaling ("diag"), on the essential-gene screens with
single-cell controls: K562 (Replogle), Jurkat and HepG2 (Nadig).

All in log1p(1e4 * counts / library) space on G shared, well-expressed genes;
delta_p = mean over p's cells - mean over controls. Scored per pair on the
targets both screens carry (>= MIN_CELLS cells), own target gene left out:
mean per-target Pearson r, the same after removing the mean response over
targets from both sides (the perturbation-specific part, Systema-style), and
pds (cosine rank of the true target among all shared targets).

    python -m src.stage79_covariance_transfer [G] [MIN_CELLS]
"""
import sys
import numpy as np
import anndata as ad
import scipy.sparse as sp

G_N = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
MIN_CELLS = int(sys.argv[2]) if len(sys.argv) > 2 else 25
SETS = {
    "k562": ("data/raw/replogle2022/K562_essential_raw_singlecell_01.h5ad", "gene", "non-targeting", "gene_name"),
    "jurkat": ("data/raw/scperturb/NadigOConner2024_jurkat.h5ad", "gene", "non-targeting", None),
    "hepg2": ("data/raw/scperturb/NadigOConner2024_hepg2.h5ad", "gene", "non-targeting", None),
}


def symbols(a, col):
    return np.asarray(a.var[col] if col else a.var_names).astype(str)


def ctrl_means(name):
    f, pc, ctrl, vc = SETS[name]
    a = ad.read_h5ad(f, backed="r")
    lab = a.obs[pc].astype(str).values
    idx = np.flatnonzero(lab == ctrl)[:4000]
    X = sp.csr_matrix(a[np.sort(idx)].X if False else a.X[np.sort(idx)])
    return symbols(a, vc), np.asarray(X.mean(0)).ravel()


def load(name, genes):
    f, pc, ctrl, vc = SETS[name]
    a = ad.read_h5ad(f, backed="r")
    sym = symbols(a, vc)
    pos = {g: i for i, g in enumerate(sym)}
    cols = np.array([pos[g] for g in genes])
    lab = a.obs[pc].astype(str).values
    labs, inv = np.unique(lab, return_inverse=True)
    S = np.zeros((len(labs), len(genes))); N = np.zeros(len(labs))
    ctrl_rows = []
    ci = int(np.flatnonzero(labs == ctrl)[0])
    for lo in range(0, a.n_obs, 20000):
        X = sp.csr_matrix(a.X[lo:lo + 20000])
        lib = np.asarray(X.sum(1)).ravel()
        x = np.log1p(1e4 * X[:, cols].toarray() / np.maximum(lib, 1)[:, None])
        k = inv[lo:lo + 20000]
        np.add.at(S, k, x); np.add.at(N, k, 1)
        ctrl_rows.append(x[k == ci])
    M = S / np.maximum(N, 1)[:, None]
    Xc = np.vstack(ctrl_rows)
    D = M - M[ci]
    keep = (N >= MIN_CELLS) & (np.arange(len(labs)) != ci)
    return dict(zip(labs[keep], D[keep])), Xc


def cov(Xc, shrink=0.1):
    C = np.cov(Xc, rowvar=False)
    return (1 - shrink) * C + shrink * np.diag(np.diag(C))


def mpow(C, p, lam):
    w, V = np.linalg.eigh(C)
    w = np.maximum(w, 0) + lam
    return (V * w ** p) @ V.T


def pds(P, T):
    Pn = P / np.maximum(np.linalg.norm(P, axis=1, keepdims=True), 1e-12)
    Tn = T / np.maximum(np.linalg.norm(T, axis=1, keepdims=True), 1e-12)
    Dm = 1 - Pn @ Tn.T
    d = np.diag(Dm)[:, None]
    k = (Dm < d).sum(1) + 0.5 * ((Dm == d).sum(1) - 1)
    return 1 - k / (len(Dm) - 1)


def score(P, T, own):
    r, rs = [], []
    Pc, Tc = P - P.mean(0), T - T.mean(0)
    for i in range(len(P)):
        m = np.ones(P.shape[1], bool)
        if own[i] >= 0:
            m[own[i]] = False
        r.append(np.corrcoef(P[i, m], T[i, m])[0, 1])
        rs.append(np.corrcoef(Pc[i, m], Tc[i, m])[0, 1])
    return np.nanmean(r), np.nanmean(rs), pds(Pc, Tc).mean()


if __name__ == "__main__":
    means = {n: ctrl_means(n) for n in SETS}
    common = set.intersection(*[set(s) for s, _ in means.values()])
    ok = [g for g in common if all(dict(zip(s, m)).get(g, 0) >= 0.2 for s, m in means.values())]
    mins = {g: min(dict(zip(s, m))[g] for s, m in means.values()) for g in ok}
    genes = sorted(ok, key=lambda g: -mins[g])[:G_N]
    print(f"{len(common)} shared genes, {len(ok)} at >= 0.2 UMI/cell in every line; using top {len(genes)}")
    import os, pickle
    cache = f"data/proc/stage79_cache_{G_N}_{MIN_CELLS}.pkl"
    if os.path.exists(cache):
        data = pickle.load(open(cache, "rb"))
    else:
        data = {n: load(n, genes) for n in SETS}
        pickle.dump(data, open(cache, "wb"))
    gpos = {g: i for i, g in enumerate(genes)}
    C = {n: cov(data[n][1]) for n in SETS}
    for n in SETS:
        print(f"  {n}: {len(data[n][0])} targets, {len(data[n][1])} control cells, tr(C)/G {np.trace(C[n]) / len(genes):.4f}")
    for D in SETS:
        for X in SETS:
            if D == X:
                continue
            shared = sorted(set(data[D][0]) & set(data[X][0]))
            dD = np.array([data[D][0][t] for t in shared]); dX = np.array([data[X][0][t] for t in shared])
            own = np.array([gpos.get(t, -1) for t in shared])
            sdr = np.sqrt(np.diag(C[X]) / np.maximum(np.diag(C[D]), 1e-12))
            out = {"identity": dD, "diag": dD * sdr[None, :]}
            mean_ev = np.trace(C[D]) / len(genes)
            O = [n for n in SETS if n not in (D, X)][0]
            for lam in [0.1, 1.0]:
                W = mpow(C[D], -0.5, lam * mean_ev)
                out[f"sqrtX{lam:g}"] = dD @ (mpow(C[X], 0.5, 0) @ W).T
                out[f"sqrtD{lam:g}"] = dD @ (mpow(C[D], 0.5, 0) @ W).T
                out[f"sqrtO{lam:g}"] = dD @ (mpow(C[O], 0.5, 0) @ W).T
            out["colorX"] = dD @ mpow(C[X], 0.5, 0).T
            out["colorD"] = dD @ mpow(C[D], 0.5, 0).T
            res = {k: score(v, dX, own) for k, v in out.items()}
            print(f"{D:>6s} -> {X:<6s} {len(shared)} targets (other line {O}):")
            for k, (a, b, c) in res.items():
                print(f"      {k:10s} r {a:.3f}  specific r {b:.3f}  pds {c:.3f}")
