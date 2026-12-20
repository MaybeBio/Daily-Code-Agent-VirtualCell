"""Virtual knockout of the candidate transcription factors through a fitted gene regulatory network,
read out on the NV-Rep susceptible-to-resilient axis.

The network is the one CellOracle fitted on these RGCs (grn_links_filtered.csv, signed regression
coefficients of transcription factor on target). A knockout sets the factor's expression to zero in the
susceptible cells and the change propagates through the coefficient matrix for N_STEPS rounds, as in
CellOracle's simulation. The perturbed profiles are embedded with the five trained NV-Rep models and the
readout is the same shift toward the resilient centroid used in the other screens.

Null: the same procedure for every other transcription factor of the network that is expressed in these
cells, which gives each candidate a z score and an empirical percentile.
Usage: python oracle_ko.py [promoter|collectri]
Writes oracle_ko_<grn>.csv, oracle_ko_<grn>_null.csv"""
import os, sys, numpy as np, pandas as pd, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
GRN = sys.argv[1] if len(sys.argv) > 1 else "promoter"
sys.argv = [sys.argv[0]]; sys.path.insert(0, HERE)
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])

PATH = {"promoter": os.path.join(os.environ.get("NVREP_TF", os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "04_tf_analysis")), "results/09_celloracle_ko/grn_links_filtered.csv"),
        "collectri": os.path.join(os.environ.get("NVREP_TF", os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "04_tf_analysis")), "results/09_celloracle_ko_collectri/grn_links_filtered.csv")}[GRN]
N_STEPS = 3
CANDIDATES = [g.upper() for g in CFG["network_candidates"]]
SUSC = np.where(is_sus)[0]

L_ = pd.read_csv(PATH)
L_["s"] = L_.source.str.upper(); L_["t"] = L_.target.str.upper()
gi_ = {g: i for i, g in enumerate(genes)}
L_ = L_[L_.s.isin(gi_) & L_.t.isin(gi_)]
si = L_.s.map(gi_).values; ti = L_.t.map(gi_).values
C_ = sp.csr_matrix((L_.coef_mean.values.astype(np.float32), (si, ti)), shape=(len(genes), len(genes)))
print(GRN, "links", C_.nnz, "factors", L_.s.nunique())

E1 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K); E2 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K, exclude=hk)
models = []
for s in SEEDS:
    Z, f = train_module_fn(E1, E2, sub, all_idx, s)
    models.append(dict(Z=Z, f=f, axis=Z[~is_sus].mean(0) - Z[is_sus].mean(0)))

def shift(P):
    Eq = C.topk_embed(sp.csr_matrix(P), genes, G.GV, G.GIDX, k=K); out = []
    for m in models:
        Zq = m["f"](Eq); ax = m["axis"]; out.append(((Zq - m["Z"][SUSC]) @ ax) / (ax @ ax))
    return np.mean(out, 0).mean(), np.array([o.mean() for o in out])

X0 = Ld[SUSC]
def knockout(j):
    """CellOracle-style propagation: the initial change is the loss of the factor, then N_STEPS rounds
    through the signed coefficient matrix."""
    d = np.zeros_like(X0); d[:, j] = -X0[:, j]
    tot = d.copy()
    for _ in range(N_STEPS):
        d = d @ C_
        tot += np.asarray(d)
    return np.clip(X0 + tot, 0, None)

expressed = set(np.where((Ld[SUSC] > 0).mean(0) >= 0.05)[0])
tfs = sorted({gi_[g] for g in L_.s.unique() if gi_[g] in expressed})
print("transcription factors tested", len(tfs))
rows = []
for n_, j in enumerate(tfs):
    if not np.any(X0[:, j]):
        continue
    sh, ss = shift(knockout(j))
    rows.append(dict(gene=genes[j], shift=float(sh), seeds_pos=int((ss > 0).sum()),
                     n_targets=int((C_[j].toarray() != 0).sum())))
    if n_ % 25 == 0: print(n_, len(tfs), genes[j], round(sh, 4), flush=True)
R = pd.DataFrame(rows)
mu, sd_ = R["shift"].mean(), R["shift"].std()
R["z"] = (R["shift"] - mu) / (sd_ + 1e-12)
R["pct"] = R["shift"].rank(pct=True)
R["candidate"] = R.gene.isin(CANDIDATES)
R.sort_values("shift", ascending=False).to_csv(os.path.join(HERE, f"oracle_ko_{GRN}_null.csv"), index=False)
R[R.candidate].sort_values("shift", ascending=False).to_csv(os.path.join(HERE, f"oracle_ko_{GRN}.csv"), index=False)
print(R[R.candidate].sort_values("shift", ascending=False).round(4).to_string(index=False))
