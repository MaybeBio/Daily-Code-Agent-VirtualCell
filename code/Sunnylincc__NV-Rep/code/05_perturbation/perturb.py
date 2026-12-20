"""In silico perturbation of candidate genes in NV-Rep (RGC, 575 cells, six subtypes).

For each candidate gene, the gene is set to zero in the cells of the two susceptible subtypes selected for knockdown
(C28 and C36). Because NV-Rep reads each cell's top-K expressed genes and most candidates sit below that cut-off,
the knockdown is propagated to the genes that co-vary with the candidate within subtypes (one-step linear propagation,
as in CellOracle): for every gene j with |r| >= R_MIN to the candidate on subtype-centred log expression,
delta_j = beta_j * delta_candidate, with beta_j the within-subtype regression slope. Perturbed cells are embedded with
the trained NV-Rep module (K = 200, trained on all 575 cells, five seeds) and read out against the unperturbed atlas.

Readouts per perturbation, averaged over target cells and seeds
  dP_sus   change in KNN probability of a susceptible subtype (k = 10 neighbours among the other cells)
  shift    movement along the axis from the susceptible to the resilient centroid, in units of the centroid distance
Null: the same procedure for random genes matched to each candidate by mean expression and detection in target cells.
Writes perturb_results.csv, perturb_null.csv, perturb_cells.csv.
"""
import os, sys, inspect, numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")))  # repository root, for the nvrep package
import genept_lib as G
from candidates import CFG, FOCUS   # gene names, see candidates.py
import nvrep.core as C
from sklearn.neighbors import NearestNeighbors
torch.set_num_threads(int(os.environ.get("NTHREADS", "1")))

# trained module that also returns a function to embed new cells
src = inspect.getsource(C.train_module).replace("def train_module(", "def train_module_fn(")
src = src.replace("    with torch.no_grad():\n        return m(torch.tensor(A)).numpy()",
                  "    sa = StandardScaler().fit(A0[tr])\n    def f(E):\n        with torch.no_grad():\n            return m(torch.tensor(sa.transform(E).astype(np.float32))).numpy()\n    with torch.no_grad():\n        return m(torch.tensor(A)).numpy(), f")
src = src.replace('    y = np.asarray(y)\n', '    y = np.asarray(y)\n    A0 = A.copy()\n', 1)
ns = dict(C.__dict__); exec(src, ns); train_module_fn = ns["train_module_fn"]

K, R_MIN, N_NULL, SEEDS = 200, 0.2, 100, [42, 123, 456, 789, 1024]
CAND = list(CFG["screen_candidates"])
SUS = ["28_FmidiOFF", "35_Novel", "36_Novel"]; TARGET = ["28_FmidiOFF", "36_Novel"]

X, genes, lab, sub = G.load_counts("RGC")
L = G.lognorm(X); hk = np.asarray((X > 0).mean(0)).ravel() >= 0.9
Ld = L.toarray().astype(np.float32)
gi = {g: i for i, g in enumerate(genes)}
tgt = np.where(np.isin(sub, TARGET))[0]; all_idx = np.arange(len(sub))
is_sus = np.isin(sub, SUS)

# subtype-centred expression for propagation slopes
Lc = Ld.copy()
for t in np.unique(sub):
    m = sub == t; Lc[m] -= Lc[m].mean(0)
sd = Lc.std(0); sd[sd == 0] = np.inf

def propagate(j):
    """Return (gene indices, slopes) of genes co-varying with gene j within subtypes."""
    x = Lc[:, j]
    r = (Lc * x[:, None]).mean(0) / (sd * sd[j])
    keep = np.where((np.abs(r) >= R_MIN) & (np.arange(len(r)) != j))[0]
    beta = r[keep] * sd[keep] / sd[j]
    return keep, beta

def perturbed_L(j, cells, propagate_on=True):
    P = Ld[cells].copy()
    d = -P[:, j]                       # knockout: set to zero
    P[:, j] = 0
    if propagate_on:
        keep, beta = propagate(j)
        P[:, keep] = np.clip(P[:, keep] + d[:, None] * beta[None, :], 0, None)
    return P

def embed(P):
    import scipy.sparse as sp
    S = sp.csr_matrix(P)
    return C.topk_embed(S, genes, G.GV, G.GIDX, k=K)

# models
models = []
E1, E2 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K), C.topk_embed(L, genes, G.GV, G.GIDX, k=K, exclude=hk)
for s in SEEDS:
    Z, f = train_module_fn(E1, E2, sub, all_idx, s)
    cs, cr = Z[is_sus].mean(0), Z[~is_sus].mean(0)
    nn = NearestNeighbors(n_neighbors=11, metric="cosine").fit(Z)
    models.append(dict(seed=s, Z=Z, f=f, axis=(cr - cs), nn=nn))
    print("trained", s, flush=True)

def p_sus(m, Zq, cells):
    d, idx = m["nn"].kneighbors(Zq, n_neighbors=11)
    out = []
    for row, c in zip(idx, cells):
        row = [i for i in row if i != c][:10]
        out.append(is_sus[row].mean())
    return np.array(out)

BASE = {m["seed"]: p_sus(m, m["Z"][tgt], tgt) for m in models}

def readout(P):
    Eq = embed(P); res = []
    for m in models:
        Zq = m["f"](Eq)
        dp = p_sus(m, Zq, tgt) - BASE[m["seed"]]
        ax = m["axis"]; sh = ((Zq - m["Z"][tgt]) @ ax) / (ax @ ax)
        res.append((dp, sh))
    dp = np.mean([r[0] for r in res], 0); sh = np.mean([r[1] for r in res], 0)
    seed_dp = [r[0].mean() for r in res]
    return dp, sh, seed_dp

rows, cells_rows = [], []
for g in CAND:
    j = gi[g.upper()]
    for prop in [False, True]:
        dp, sh, sdp = readout(perturbed_L(j, tgt, prop))
        rows.append(dict(gene=g, propagated=prop, n_module=len(propagate(j)[0]) if prop else 0,
                         dP_sus=dp.mean(), dP_sus_C28=dp[sub[tgt] == "28_FmidiOFF"].mean(), dP_sus_C36=dp[sub[tgt] == "36_Novel"].mean(),
                         shift=sh.mean(), shift_C28=sh[sub[tgt] == "28_FmidiOFF"].mean(), shift_C36=sh[sub[tgt] == "36_Novel"].mean(),
                         seeds_same_sign=int(np.sum(np.sign(sdp) == np.sign(np.mean(sdp)))),
                         frac_cells_flipped=float(np.mean((BASE[42] >= 0.5) & (BASE[42] + dp < 0.5)))))
        if prop:
            cells_rows += [dict(gene=g, cell=int(c), subtype=sub[c], dP_sus=a, shift=b) for c, a, b in zip(tgt, dp, sh)]
    print(rows[-1], flush=True)

# matched null: genes in the same mean-expression and detection bins in target cells
mu = Ld[tgt].mean(0); det = (Ld[tgt] > 0).mean(0)
ok = np.where(det >= 0.05)[0]
qmu = pd.qcut(mu[ok], 10, labels=False, duplicates="drop"); qdet = pd.qcut(det[ok], 5, labels=False, duplicates="drop")
rng = np.random.default_rng(0); null_rows = []
for g in CAND:
    j = gi[g.upper()]; k_ = np.where(ok == j)[0]
    if len(k_) == 0: continue
    pool = ok[(qmu == qmu[k_[0]]) & (qdet == qdet[k_[0]])]; pool = pool[pool != j]
    for jj in rng.choice(pool, min(N_NULL, len(pool)), replace=False):
        dp, sh, _ = readout(perturbed_L(jj, tgt, True))
        null_rows.append(dict(gene=g, null_gene=genes[jj], dP_sus=dp.mean(), shift=sh.mean()))
    print("null done", g, flush=True)

R = pd.DataFrame(rows); N = pd.DataFrame(null_rows)
for i, r in R[R.propagated].iterrows():
    n = N[N.gene == r.gene]
    R.loc[i, "null_pct_dP"] = (n.dP_sus <= r.dP_sus).mean()          # fraction of matched genes with an equal or larger decrease
    R.loc[i, "null_pct_shift"] = (n["shift"] >= r["shift"]).mean()
R.to_csv("perturb_results.csv", index=False); N.to_csv("perturb_null.csv", index=False)
pd.DataFrame(cells_rows).to_csv("perturb_cells.csv", index=False)
print(R.round(3).to_string())
