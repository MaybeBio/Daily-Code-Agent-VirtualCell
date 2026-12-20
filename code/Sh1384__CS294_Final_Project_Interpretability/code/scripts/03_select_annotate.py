"""Stage 3 (CPU): score, annotate and select features of every dictionary -- TRAIN cells only.

For each dictionary at <layer,level>:
  per-cell feature activity  (token level: mean over the cell's sampled tokens of the token encoding)
  association with the state label:  AUROC (train; val reported but never used for selection), Cohen's d
  program links:  Spearman of activity with per-cell gene-set scores of measured expression
                  (overall and within-condition = partial out the label)
  gene loadings:  Pearson r(activity, log-expression) over train cells -> top genes ->
                  hypergeometric enrichment against Hallmark + curated programs (BH-FDR)
Writes  <dictdir>/<name>.features.parquet  and  <dictdir>/selection.json
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scipy import stats

from scsteer import data as D
from scsteer.common import load_dataset
from scsteer.dictionaries import Dictionary
from scsteer.metrics import auroc_features, score_genesets

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--dataset", required=True)
p.add_argument("--layer", type=int, required=True)
p.add_argument("--level", default="token")
p.add_argument("--n_top", type=int, default=10)
p.add_argument("--n_rand", type=int, default=10)
p.add_argument("--top_genes", type=int, default=100)
p.add_argument("--root", default="results")
p.add_argument("--dict_run", default=None,
               help="score dictionaries stored under results/dicts/<dict_run> (e.g. fit on another dataset) on the "
                    "activations of --run; outputs are written next to those dictionaries. Default: --run")
a = p.parse_args()
torch.set_num_threads(16)

src = f"{a.root}/acts/{a.run}"
ddir = f"{a.root}/dicts/{a.dict_run or a.run}/L{a.layer}_{a.level}"
meta = pd.read_parquet(f"{src}/meta.parquet")
N = len(meta)
tr = (meta["split"] == "train").values
va = (meta["split"] == "val").values
y = meta["y"].values

# ---- measured expression of the extracted cells
ad = load_dataset(a.dataset)
X = ad.X[meta["adata_idx"].values].tocsr().astype(np.float32)
lib = np.asarray(X.sum(1)).ravel()
X = sp.diags(1e4 / np.maximum(lib, 1)) @ X
X.data = np.log1p(X.data)
genes = np.array(ad.var_names)
det = np.asarray((X[tr] > 0).mean(0)).ravel()
gk = det >= 0.01
Xd = X[:, gk].toarray()
gsel = genes[gk]
print("expr", Xd.shape, flush=True)
programs = D.load_programs()
hallmark = D.load_hallmark()
sets = {**programs, **{k: v for k, v in hallmark.items() if k.replace("HALLMARK_", "") not in programs}}
pscore = score_genesets(X.tocsc(), list(genes), programs)
P = np.stack([pscore[k] for k in pscore], 1)
pnames = list(pscore)
# within-condition residual (remove label and split means)
Pres = P.copy()
for c in (0, 1):
    Pres[y == c] -= Pres[(y == c) & tr].mean(0)
Xz = (Xd[tr] - Xd[tr].mean(0)) / (Xd[tr].std(0) + 1e-6)
gi = {g: i for i, g in enumerate(gsel)}
set_idx = {k: np.array([gi[g] for g in v if g in gi]) for k, v in sets.items()}
set_idx = {k: v for k, v in set_idx.items() if len(v) >= 5}
G = len(gsel)

if a.level == "token":
    T = np.load(f"{src}/tok_L{a.layer}.npy", mmap_mode="r")
    tc = np.load(f"{src}/tok_cell.npy")
    cnt = np.bincount(tc, minlength=N).astype(np.float32)
    M = sp.csr_matrix((1.0 / cnt[tc], (tc, np.arange(len(tc)))), shape=(N, len(tc)))
    Xall = None
else:
    C = np.load(f"{src}/cell_L{a.layer}.npy")


def cell_activity(d: Dictionary) -> np.ndarray:
    if a.level == "cell":
        return d.encode(C)
    out = np.zeros((N, d.n_features), np.float32)
    ch = 100000
    for i in range(0, T.shape[0], ch):
        F = d.encode(np.asarray(T[i:i + ch], dtype=np.float32))
        out += M[:, i:i + ch] @ F
    return out


def spearman_cols(A, B):
    """Spearman correlation matrix between columns of A [n, K] and B [n, P]."""
    Ar = stats.rankdata(A, axis=0)
    Br = stats.rankdata(B, axis=0)
    Ar = (Ar - Ar.mean(0)) / (Ar.std(0) + 1e-9)
    Br = (Br - Br.mean(0)) / (Br.std(0) + 1e-9)
    return (Ar.T @ Br) / len(A)


selection = {}
rng = np.random.default_rng(0)
for f in sorted(glob.glob(f"{ddir}/*.pt")):
    d = Dictionary.from_state(torch.load(f, weights_only=False))
    name = os.path.basename(f)[:-3]
    A = cell_activity(d)
    has = cnt > 0 if a.level == "token" else np.ones(N, bool)
    t, v = tr & has, va & has
    au_tr = auroc_features(A[t], y[t])
    au_va = auroc_features(A[v], y[v]) if v.sum() and len(np.unique(y[v])) == 2 else np.full(A.shape[1], np.nan)
    m1, m0 = A[t & (y == 1)].mean(0), A[t & (y == 0)].mean(0)
    sd = np.sqrt((A[t & (y == 1)].var(0) + A[t & (y == 0)].var(0)) / 2) + 1e-9
    alive = (A[t] != 0).mean(0) > 1e-3
    df = pd.DataFrame(dict(feature=np.arange(A.shape[1]), auroc_train=au_tr, auroc_val=au_va, delta=m1 - m0,
                           cohen_d=(m1 - m0) / sd, frac_active=(A[t] != 0).mean(0), alive=alive))
    df["sign"] = np.where(df["auroc_train"] >= 0.5, 1, -1)
    df["auroc_eff"] = np.maximum(df["auroc_train"], 1 - df["auroc_train"])
    if A.shape[1] > 1 or True:
        # program links
        R = spearman_cols(A[t], P[t])
        Rw = spearman_cols(A[t], Pres[t])
        for j, pn in enumerate(pnames):
            df[f"rho_{pn}"] = R[:, j]
            df[f"rhoW_{pn}"] = Rw[:, j]
        bw = np.nanargmax(np.abs(Rw), 1)
        df["best_prog_within"] = [pnames[j] for j in bw]
        df["best_rho_within"] = Rw[np.arange(len(bw)), bw]
        # gene loadings + enrichment
        Az = (A[t] - A[t].mean(0)) / (A[t].std(0) + 1e-9)
        L = (Az.T @ Xz) / t.sum()  # [K, G]
        L = L * df["sign"].values[:, None]  # orient towards the target state
        top = np.argsort(-L, 1)[:, : a.top_genes]
        df["top_genes"] = [",".join(gsel[r[:15]]) for r in top]
        hit = np.zeros((A.shape[1], G), bool)
        np.put_along_axis(hit, top, True, 1)
        best_p = np.ones(A.shape[1])
        best_s = np.array([""] * A.shape[1], dtype=object)
        allp = []
        for sname, si in set_idx.items():
            k = hit[:, si].sum(1)
            pv = stats.hypergeom.sf(k - 1, G, len(si), a.top_genes)
            allp.append(pv)
            better = pv < best_p
            best_p[better] = pv[better]
            best_s[better] = sname
        allp = np.stack(allp, 1)
        df["best_set"] = best_s
        df["best_set_p"] = best_p
        df["best_set_q"] = np.minimum(best_p * allp.shape[1] * alive.sum(), 1.0)  # Bonferroni over sets x features
        df["n_sets_sig"] = (allp < 0.05 / (allp.shape[1] * max(alive.sum(), 1))).sum(1)
        df["mlog10p_enrich"] = -np.log10(np.maximum(best_p, 1e-300))
    df.to_parquet(f"{ddir}/{name}.features.parquet")
    np.save(f"{ddir}/{name}.cellact.npy", A.astype(np.float16)) if A.shape[1] <= 256 else None
    ok = df[df["alive"]].sort_values("auroc_eff", ascending=False)
    topf = ok.head(a.n_top)
    rest = ok.iloc[a.n_top:]
    randf = rest.sample(min(a.n_rand, len(rest)), random_state=0) if len(rest) else rest
    # program-linked features: best within-condition correlation with each program score
    prog = {}
    for pn in pnames:
        col = df.loc[df["alive"], f"rhoW_{pn}"]
        j = int(col.abs().idxmax())
        prog[pn] = dict(feature=j, sign=int(np.sign(col[j])), rho_within=float(col[j]), rho=float(df.loc[j, f"rho_{pn}"]))
    selection[name] = dict(
        top=[dict(feature=int(r.feature), sign=int(r.sign), auroc_train=float(r.auroc_train), delta=float(r.delta))
             for r in topf.itertuples()],
        random=[dict(feature=int(r.feature), sign=int(r.sign), auroc_train=float(r.auroc_train), delta=float(r.delta))
                for r in randf.itertuples()],
        programs=prog,
        n_alive=int(alive.sum()),
        frac_interpretable=float((df.loc[alive, "n_sets_sig"] > 0).mean()),
    )
    print(f"{name}: K={A.shape[1]} alive={alive.sum()} best AUROC train={ok['auroc_eff'].iloc[0]:.3f} "
          f"(val {ok['auroc_val'].iloc[0]:.3f}) frac enriched={selection[name]['frac_interpretable']:.2f} "
          f"top feature set={ok['best_set'].iloc[0]} genes={ok['top_genes'].iloc[0][:80]}", flush=True)

json.dump(selection, open(f"{ddir}/selection.json", "w"), indent=1)
np.save(f"{ddir}/program_names.npy", np.array(pnames))
print("DONE", flush=True)
