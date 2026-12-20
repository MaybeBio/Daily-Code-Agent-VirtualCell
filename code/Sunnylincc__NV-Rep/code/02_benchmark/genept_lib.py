import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Shared helpers: GenePT ada-002 gene vectors -> NV-Rep style cell embeddings."""
import numpy as np, scipy.sparse as sp, anndata as ad
G = UPLOADS + "/NV-Rep-baseline/GenePT"
GV = np.load(f"{G}/genept_ada_subset.npy"); GN = open(f"{G}/genept_ada_subset_genes.txt").read().split("\n")
GIDX = {g: i for i, g in enumerate(GN)}
D = UPLOADS + "/NV-Rep-baseline"

def load_counts(ds):
    """Returns csr counts (cells x genes), upper-case gene names, label dict, subtype array."""
    if ds == "RGC":
        l = ad.read_h5ad(f"{D}/RGC_432836332235_lowinput_processed.h5ad")
        R = l.raw.X; R = R.tocsr() if sp.issparse(R) else sp.csr_matrix(R)
        R.data = np.expm1(R.data); R = sp.diags(l.obs["nCount_RNA"].values / 1e4) @ R; R.data = np.round(R.data)
        R = sp.csr_matrix(R, dtype=np.float32); R.eliminate_zeros()
        sub = l.obs["cell_cluster"].astype(str).values
        return R, np.array([g.upper() for g in l.raw.var_names]), {"subtype": sub, "susceptibility": l.obs["susceptibility"].astype(str).values}, sub
    a = ad.read_h5ad(WORK + "/mn_sparse.h5ad")
    pm = {"aff": "alpha_FF", "afr": "alpha_FR", "asf": "alpha_SF", "g": "gamma"}
    four = np.array([pm[b.split("_")[0]] for b in a.obs_names])
    X = sp.csr_matrix(a.X, dtype=np.float32)
    return X, np.array([g.upper() for g in a.var_names]), {"binary": np.where(four == "gamma", "gamma", "alpha"), "4class": four}, four

def lognorm(X):
    X = X.tocsr(copy=True); s = np.asarray(X.sum(1)).ravel(); s[s == 0] = 1
    X = sp.diags(1e4 / s) @ X; X.data = np.log1p(X.data); return sp.csr_matrix(X)

def topk_embed(L, genes, panel=None, k=20, exclude=None):
    """NV-Rep stage 1: per cell, top-k genes by log-normalized expression (within panel), skip genes without a
    GenePT vector (as in the original notebook), expression-weighted average of their ada-002 vectors."""
    ok = np.ones(len(genes), bool) if panel is None else panel.copy()
    if exclude is not None: ok &= ~exclude
    vec = np.array([GIDX.get(g, -1) for g in genes])
    out = np.zeros((L.shape[0], GV.shape[1]), np.float32)
    for i in range(L.shape[0]):
        s, e = L.indptr[i], L.indptr[i + 1]; c = L.indices[s:e]; v = L.data[s:e]
        m = ok[c]; c, v = c[m], v[m]
        if len(c) == 0: continue
        o = np.argsort(-v)[:k]; c, v = c[o], v[o]
        h = vec[c] >= 0; c, v = c[h], v[h]
        if len(c) and v.sum() > 0: out[i] = (GV[vec[c]] * v[:, None]).sum(0) / v.sum()
    return out

def genept_w(L, genes, panel=None):
    """GenePT-w: expression-weighted average over all expressed genes that have vectors."""
    vec = np.array([GIDX.get(g, -1) for g in genes]); ok = vec >= 0
    if panel is not None: ok &= panel
    M = L[:, np.where(ok)[0]]; W = GV[vec[ok]]
    s = np.asarray(M.sum(1)).ravel(); s[s == 0] = 1
    return np.asarray(M @ W) / s[:, None]
