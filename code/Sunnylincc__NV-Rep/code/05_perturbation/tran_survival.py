"""Does the co-expression program of the focus gene (candidate_genes.json) learned in the NV-Rep atlas predict RGC type survival after optic nerve crush
in an independent atlas (Tran et al. 2019, control retina, 45 types)?
  program  genes co-varying positively with the focus gene within subtypes (|r| >= 0.2) in the NV-Rep atlas (attrib.csv)
  score    per cell, mean z-scored log expression of the program genes; per type, the mean over its cells
  outcome  fraction of each type remaining 2 weeks after crush (type_survival_estimate.csv, rel_2w)
  null     1,000 random gene sets of the same size, each gene matched to a program gene by mean-expression bin
Writes tran_type_scores.csv, tran_survival_stats.csv, tran_null.csv."""
import os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.stats import spearmanr
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(os.environ.get("NVREP_TF", os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "04_tf_analysis")), "data/processed")
TRAIN = ["22_M5", "28_FmidiOFF", "33_M1", "35_Novel", "36_Novel", "43_AlphaONS"]

a = ad.read_h5ad(os.path.join(D, "control_all_types_counts.h5ad"))
X = sp.csr_matrix(a.X); X = sp.diags(1e4 / np.asarray(X.sum(1)).ravel()) @ X; X.data = np.log1p(X.data); X = X.tocsc()
up = pd.Index([g.upper() for g in a.var_names])
S = pd.read_csv(os.path.join(D, "type_survival_estimate.csv")).set_index("type")
types = [t for t in S.index if t in set(a.obs["type"]) and t not in ("Unassigned", "46")]
typ = a.obs["type"].astype(str).values

A = pd.read_csv(os.path.join(HERE, "attrib.csv"))
prog = [g for g in A[(A.gene != FOCUS) & (A.r > 0)].gene if g in up]
idx = np.array([up.get_loc(g) if isinstance(up.get_loc(g), (int, np.integer)) else np.where(up == g)[0][0] for g in prog])
mu = np.asarray(X.mean(0)).ravel(); sq = np.asarray(X.multiply(X).mean(0)).ravel(); sdv = np.sqrt(np.maximum(sq - mu ** 2, 1e-12))
expressed = np.where(mu > 0)[0]
bins = pd.qcut(mu[expressed], 20, labels=False, duplicates="drop"); binof = dict(zip(expressed, bins))
members = {b: expressed[bins == b] for b in np.unique(bins)}
masks = {t: typ == t for t in types}

def type_scores(cols):
    Z = (X[:, cols].toarray() - mu[cols]) / sdv[cols]
    cs = Z.mean(1)
    return np.array([cs[masks[t]].mean() for t in types])

surv = S.loc[types, "rel_2w"].values
held = np.array([t not in TRAIN for t in types])
sc = type_scores(idx)
focus_expr = np.array([np.asarray(X[masks[t]][:, np.where(up == FOCUS)[0][0]].mean()).ravel()[0] for t in types])
rows = []
for name, v in [("program", sc), (f"{FOCUS.capitalize()} alone", focus_expr)]:
    for sub_, m in [("all types", np.ones(len(types), bool)), ("held-out types", held)]:
        r, p = spearmanr(v[m], surv[m]); rows.append(dict(score=name, types=sub_, n=int(m.sum()), rho=r, p=p))

rng = np.random.default_rng(0); null = []
for b in range(1000):
    cols = np.array([rng.choice(members[binof[j]]) for j in idx])
    v = type_scores(cols)
    null.append(dict(rep=b, rho_all=spearmanr(v, surv)[0], rho_held=spearmanr(v[held], surv[held])[0]))
N = pd.DataFrame(null)
for r in rows:
    if r["score"] == "program":
        col = "rho_all" if r["types"] == "all types" else "rho_held"
        r["null_pct"] = float((N[col] <= r["rho"]).mean()); r["null_median"] = float(N[col].median())
pd.DataFrame({"type": types, "survival_2w": surv, "program_score": sc, FOCUS.lower(): focus_expr, "training_type": ~held,
              "n_cells": [int(masks[t].sum()) for t in types]}).to_csv(os.path.join(HERE, "tran_type_scores.csv"), index=False)
pd.DataFrame(rows).to_csv(os.path.join(HERE, "tran_survival_stats.csv"), index=False); N.to_csv(os.path.join(HERE, "tran_null.csv"), index=False)
print(len(prog), "program genes in atlas;", len(types), "types"); print(pd.DataFrame(rows).round(4).to_string())
