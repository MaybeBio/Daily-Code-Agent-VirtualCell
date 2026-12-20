"""Order RGC types of the independent crush atlas along the perturbation axis and relate the ordering to survival.
Axis score per type = mean z-scored expression of resilience-linked genes minus that of vulnerability-linked genes,
with gene classes defined in the NV-Rep atlas. Writes tran_axis.csv, tran_axis_stats.txt."""
import os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.stats import spearmanr
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py
HERE = os.path.dirname(os.path.abspath(__file__)); DD = os.path.join(os.environ.get("NVREP_TF", os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "04_tf_analysis")), "data/processed")
TRAIN = ["22_M5", "28_FmidiOFF", "33_M1", "35_Novel", "36_Novel", "43_AlphaONS"]
a = ad.read_h5ad(os.path.join(DD, "control_all_types_counts.h5ad"))
X = sp.csr_matrix(a.X); X = sp.diags(1e4 / np.asarray(X.sum(1)).ravel()) @ X; X.data = np.log1p(X.data); X = X.tocsc()
up = pd.Index([g.upper() for g in a.var_names])
S = pd.read_csv(os.path.join(DD, "type_survival_estimate.csv")).set_index("type")
types = [t for t in S.index if t in set(a.obs["type"]) and t not in ("Unassigned", "46")]
typ = a.obs["type"].astype(str).values; masks = {t: typ == t for t in types}
mu = np.asarray(X.mean(0)).ravel(); sq = np.asarray(X.multiply(X).mean(0)).ravel()
sdv = np.sqrt(np.maximum(sq - mu ** 2, 1e-12))
D = pd.read_csv(os.path.join(HERE, "atlas_genes.csv"), index_col=0)
def cols(gs): return np.array([np.where(up == g)[0][0] for g in gs if g in set(up)])
VUL = cols(D.index[D["class"] == "vulnerability driver"]); RES = cols(D.index[D["class"] == "resilience driver"])
def score(c):
    Z = (X[:, c].toarray() - mu[c]) / sdv[c]; v = Z.mean(1)
    return np.array([v[masks[t]].mean() for t in types])
def gene(g):
    j = np.where(up == g)[0][0]; v = np.asarray(X[:, j].todense()).ravel()
    return np.array([v[masks[t]].mean() for t in types])
sv, sr = score(VUL), score(RES)
T = pd.DataFrame(dict(type=types, surv=S.loc[types, "rel_2w"].values, vul=sv, res=sr, axis=sr - sv,
                      training=[t in TRAIN for t in types], n_cells=[int(masks[t].sum()) for t in types]))
for g in [g.upper() for g in CFG["survival_axis_genes"]]:
    if g in set(up): T[g] = gene(g)
T = T.sort_values("axis").reset_index(drop=True)
T.to_csv(os.path.join(HERE, "tran_axis.csv"), index=False)
L = [f"genes used: vulnerability {len(VUL)}, resilience {len(RES)}"]
h = ~T.training.values
for nm, m in [("all types", np.ones(len(T), bool)), ("held-out types", h)]:
    for c in ["axis", "vul", "res"]:
        r, p = spearmanr(T[c][m], T.surv[m]); L.append(f"{c} vs survival, {nm} (n={m.sum()}): rho={r:.3f} P={p:.4g}")
open(os.path.join(HERE, "tran_axis_stats.txt"), "w").write("\n".join(L)); print("\n".join(L))
