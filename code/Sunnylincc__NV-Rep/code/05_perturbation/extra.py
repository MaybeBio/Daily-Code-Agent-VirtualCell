"""Follow-up analyses of the in silico perturbation, with the data, propagation and readout of perturb.py.
Usage: python extra.py <dose|robust|attrib|linear>
  dose    expression of the focus gene (candidate_genes.json) reduced by 25, 50, 75 and 100% on the linear scale, each against 100 matched random genes -> dose.csv, dose_null.csv
  robust  the focus gene against 100 matched genes for K in (100, 500), |r| cut-off in (0.1, 0.3) and no propagation -> robust.csv, robust_null.csv
  attrib  contribution of each co-varying gene to the knockout shift of the focus gene (leave-one-gene-out) -> attrib.csv
  linear  genome-wide knockout read out by a logistic-regression classifier of susceptible vs resilient subtypes -> linear_screen.csv
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
MODE = sys.argv[1]; sys.argv = [sys.argv[0]]
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])
import numpy as np, pandas as pd, scipy.sparse as sp

mu = Ld[tgt].mean(0); det = (Ld[tgt] > 0).mean(0)
ok = np.where(det >= 0.05)[0]
qmu = pd.Series(pd.qcut(mu[ok], 10, labels=False, duplicates="drop"), index=ok)
qdet = pd.Series(pd.qcut(det[ok], 5, labels=False, duplicates="drop"), index=ok)
def pool_for(j):
    p = ok[(qmu.values == qmu[j]) & (qdet.values == qdet[j])]; return p[p != j]
J = gi[FOCUS]
rng = np.random.default_rng(3)
NULLG = rng.choice(pool_for(J), 100, replace=False)

def train(k):
    E1 = C.topk_embed(L, genes, G.GV, G.GIDX, k=k); E2 = C.topk_embed(L, genes, G.GV, G.GIDX, k=k, exclude=hk)
    ms = []
    for s in SEEDS:
        Z, f = train_module_fn(E1, E2, sub, all_idx, s)
        ms.append(dict(Z=Z, f=f, axis=Z[~is_sus].mean(0) - Z[is_sus].mean(0)))
    return ms

def shift(P, ms, k):
    Eq = C.topk_embed(sp.csr_matrix(P), genes, G.GV, G.GIDX, k=k); out = []
    for m in ms:
        Zq = m["f"](Eq); ax = m["axis"]; out.append(((Zq - m["Z"][tgt]) @ ax) / (ax @ ax))
    return np.mean(out, 0), [float(o.mean()) for o in out]

def ko(j, frac=1.0, r_min=0.2, prop=True):
    # the knockdown fraction applies to expression, so it is taken on the linear scale and log-transformed again
    P = Ld[tgt].copy()
    d = np.log1p((1.0 - frac) * np.expm1(P[:, j])) - P[:, j]
    P[:, j] += d
    if prop:
        x = Lc[:, j]; r = (Lc * x[:, None]).mean(0) / (sd * sd[j])
        keep = np.where((np.abs(r) >= r_min) & (np.arange(len(r)) != j))[0]; beta = r[keep] * sd[keep] / sd[j]
        P[:, keep] = np.clip(P[:, keep] + d[:, None] * beta[None, :], 0, None)
    return P

if MODE == "dose":
    ms = train(K); rows, nulls = [], []
    for frac in [0.25, 0.5, 0.75, 1.0]:
        s, ss = shift(ko(J, frac), ms, K)
        ns = [float(shift(ko(int(j), frac), ms, K)[0].mean()) for j in NULLG]
        nulls += [dict(frac=frac, null_gene=genes[j], shift=v) for j, v in zip(NULLG, ns)]
        rows.append(dict(frac=frac, shift=float(s.mean()), shift_C28=float(s[sub[tgt] == "28_FmidiOFF"].mean()),
                         shift_C36=float(s[sub[tgt] == "36_Novel"].mean()), seeds_pos=int(np.sum(np.array(ss) > 0)),
                         seed_sd=float(np.std(ss)), null_pct=float(np.mean(np.array(ns) >= s.mean()))))
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv("dose.csv", index=False); pd.DataFrame(nulls).to_csv("dose_null.csv", index=False)

elif MODE == "robust":
    rows, nulls = [], []
    configs = [("K = 100", 100, 0.2, True), ("K = 200", 200, 0.2, True), ("K = 500", 500, 0.2, True),
               ("|r| ≥ 0.1", 200, 0.1, True), ("|r| ≥ 0.3", 200, 0.3, True), ("Direct only", 200, 0.2, False)]
    cache = {}
    for name, k, r_min, prop in configs:
        if k not in cache: cache[k] = train(k)
        ms = cache[k]
        s, ss = shift(ko(J, 1.0, r_min, prop), ms, k)
        ns = [float(shift(ko(int(j), 1.0, r_min, prop), ms, k)[0].mean()) for j in NULLG]
        nulls += [dict(config=name, null_gene=genes[j], shift=v) for j, v in zip(NULLG, ns)]
        rows.append(dict(config=name, K=k, r_min=r_min, propagated=prop, shift=float(s.mean()),
                         seeds_pos=int(np.sum(np.array(ss) > 0)), null_pct=float(np.mean(np.array(ns) >= s.mean())),
                         null_median=float(np.median(ns))))
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv("robust.csv", index=False); pd.DataFrame(nulls).to_csv("robust_null.csv", index=False)

elif MODE == "attrib":
    ms = train(K)
    x = Lc[:, J]; r = (Lc * x[:, None]).mean(0) / (sd * sd[J])
    keep = np.where((np.abs(r) >= R_MIN) & (np.arange(len(r)) != J))[0]
    full = shift(ko(J), ms, K)[0].mean()
    P0 = Ld[tgt]; Pf = ko(J)
    rows = []
    for g in [J] + list(keep):           # revert one gene's change and measure the loss of shift
        P = Pf.copy(); P[:, g] = P0[:, g]
        rows.append(dict(gene=genes[g], r=float(r[g]) if g != J else 1.0, mean_change=float((Pf[:, g] - P0[:, g]).mean()),
                         contribution=float(full - shift(P, ms, K)[0].mean())))
    A = pd.DataFrame(rows); A["full_shift"] = full
    A.sort_values("contribution", ascending=False).to_csv("attrib.csv", index=False)
    print(len(keep), full); print(A.sort_values("contribution", ascending=False).head(20).round(4).to_string())

elif MODE == "linear":
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import cross_val_score, StratifiedKFold
    from sklearn.preprocessing import StandardScaler
    Xf = Ld[:, ok]; y = (~is_sus).astype(int)
    sc = StandardScaler().fit(Xf); Xs = sc.transform(Xf)
    clf = LogisticRegression(C=0.01, max_iter=5000)
    auc = cross_val_score(clf, Xs, y, cv=StratifiedKFold(5, shuffle=True, random_state=0), scoring="roc_auc")
    clf.fit(Xs, y); w = clf.coef_[0] / sc.scale_            # weight per unit of log expression
    wfull = np.zeros(Ld.shape[1]); wfull[ok] = w
    base = Ld[tgt] @ wfull
    rows = []
    for n_, j in enumerate(ok):
        P = ko(int(j)); rows.append(dict(gene=genes[j], dlogit=float((P @ wfull - base).mean()), weight=float(wfull[j])))
        if n_ % 2000 == 0: print(n_, flush=True)
    D = pd.DataFrame(rows); D.to_csv("linear_screen.csv", index=False)
    print("CV AUC", auc.mean().round(3), auc.round(3))
    print(D.sort_values("dlogit", ascending=False).head(15).round(4).to_string())
