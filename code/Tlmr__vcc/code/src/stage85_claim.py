"""Part 19 — the mse member's noise claim against our spread, read off an emitted file.

cell-eval2 credits min(B, claim) (Part 15.3, #348): claim = sum_p min(jk_pred_p, jk_real_p),
B the across-perturbation centred sum of squares of the submitted pseudobulks. jk_real is
unknown on a test panel; the context's own control cells (400-cell draws) stand in for it,
as in stage75. Per context this prints jk_pred (median over groups), the proxy jk_real,
B, and B / claim -- below 1 the credit is B and the scale can rise.

    python -m src.stage85_claim PRED_H5AD RAW_DIR CONTEXTS [N_GROUPS]
"""
import sys
import numpy as np, anndata as ad, scipy.sparse as sp
sys.path.insert(0, "external/cell-eval2/src")
from cell_eval2.moments import jackknife_correction

TS = 5e4
f, raw, ctxs = sys.argv[1], sys.argv[2], sys.argv[3]
ng = int(sys.argv[4]) if len(sys.argv) > 4 else 60
A = ad.read_h5ad(f, backed="r")
rng = np.random.default_rng(0)
for ctx in ctxs.split(","):
    c = ad.read_h5ad(f"{raw}/context_{ctx}.h5ad", backed="r")
    lab = c.obs["target_gene"].astype(str).values
    ci = np.flatnonzero(lab == "non-targeting")
    Xc = sp.csr_matrix(c.X[np.sort(ci)]).astype(np.float64)
    G = Xc.shape[1]
    jr = np.mean([jackknife_correction(Xc[rng.choice(Xc.shape[0], 400, replace=False)],
                                       np.zeros(400, int), 1, TS)[0] for _ in range(3)])
    rows = np.flatnonzero(A.obs["context"].astype(str).values == ctx)
    X = sp.csr_matrix(A.X[rows]).astype(np.float64)
    tg = A.obs["target_gene"].astype(str).values[rows]
    perts, code = np.unique(tg, return_inverse=True)
    # pseudobulks of every group (bulk_lognorm), B over all groups
    S = sp.csr_matrix((np.ones(len(code)), (code, np.arange(len(code)))), shape=(len(perts), len(code))) @ X
    S = np.asarray(S.todense())
    b = np.log1p(TS * S / S.sum(1, keepdims=True))
    B = ((b - b.mean(0)) ** 2).sum()
    pick = rng.choice(len(perts), min(ng, len(perts)), replace=False)
    jp = np.array([jackknife_correction(X[code == k], np.zeros((code == k).sum(), int), 1, TS)[0]
                   for k in pick])
    claim = len(perts) * np.mean(np.minimum(jp, jr))
    print(f"context {ctx}: jk_pred median {np.median(jp)/(G-1):.6f} (min with real {np.mean(np.minimum(jp, jr))/(G-1):.6f}), "
          f"jk_real proxy {jr/(G-1):.6f}; B/claim {B/claim:.3f}; B/(P*jk_real) {B/(len(perts)*jr):.3f}", flush=True)
