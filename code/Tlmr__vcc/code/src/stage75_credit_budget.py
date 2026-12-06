"""Per-context mse credit budget: where does the pseudobulk amplitude reach the cap?

cell-eval2 credits a prediction rho * min(C_hat_p, C_p) for sampling noise, with
rho = min(1, B / sum_p min(C_hat_p, C_p)/G_p) and B the across-perturbation spread
of the submitted pseudobulks (Part 15.3). Below the cap the mse numerator is linear
in the effect; the cap is where B equals the noise budget. Per context this
estimates
  * the budget: 300 x the delete-one jackknife C of a random 400-cell draw of the
    context's own control cells (C_p of a perturbed group is of the same order),
  * B(s): the spread of our exact-bulk pseudobulks at bulk scale s, computed
    analytically from the context's control mean and the --bulk-pool profile,
so the s at which B(s) crosses the budget, per context.

    python -m src.stage75_credit_budget BULK_POOL [PROFILE_SCALE]   ({ctx} in BULK_POOL -> A/B/C)
"""
import os
import sys
import numpy as np, anndata as ad, scipy.sparse as sp
sys.path.insert(0, "external/cell-eval2/src")
from cell_eval2.moments import jackknife_correction

TS = 5e4
pool = sys.argv[1]; ps = float(sys.argv[2]) if len(sys.argv) > 2 else 1.3


def load_pool(name):
    bp = np.load(f"data/proc/bulk_profiles_{name}.npz", allow_pickle=True)
    # npz members are re-read on every access: load once
    return bp["genes"].astype(str), {p: i for i, p in enumerate(bp["perts"].astype(str))}, bp["logfc"]


RAW = os.environ.get("VCC_RAW", "data/raw")          # data/raw/final -> contexts D/E/F
CTXS = os.environ.get("CTXS", "ABC")
targets = list(np.loadtxt(f"{RAW}/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
rng = np.random.default_rng(0)
for ctx in CTXS:
    a = ad.read_h5ad(f"{RAW}/context_{ctx}.h5ad")
    X = sp.csr_matrix(a.X).astype(np.float64)
    G = np.asarray(a.var_names).astype(str)
    Cs = []
    for _ in range(3):
        idx = rng.choice(X.shape[0], 400, replace=False)
        Cs.append(jackknife_correction(X[idx], np.zeros(400, int), 1, TS)[0] / (len(G) - 1))
    C = np.mean(Cs)
    cm = np.asarray(X.mean(0)).ravel(); cm = cm / cm.sum()
    bg, bpos, BL = load_pool(pool.replace("{ctx}", ctx))
    gi = {g: i for i, g in enumerate(bg)}
    Gpos = {g: i for i, g in enumerate(G)}
    col = np.array([gi.get(g, -1) for g in G]); ok = col >= 0
    L = np.zeros((len(targets), len(G)))
    for i, t in enumerate(targets):
        if t in bpos:
            L[i, ok] = np.nan_to_num(BL[bpos[t]][col[ok]])
        if t in Gpos:
            L[i, Gpos[t]] = 0
    budget = len(targets) * C
    out = []
    for s in [0.3, 0.35, 0.4, 0.45, 0.47, 0.49, 0.52, 0.55]:
        P = cm[None, :] * np.exp2(np.clip(L * ps * s, -6, 6))
        b = np.log1p(TS * P / P.sum(1, keepdims=True))
        B = ((b - b.mean(0)) ** 2).sum() / (len(G) - 1)
        out.append(f"s{s:.2f}:{B / budget:.2f}")
    print(f"context {ctx}: C/G per group {C:.6f} (draws {', '.join(f'{c:.6f}' for c in Cs)}); "
          f"B/budget  " + "  ".join(out))
