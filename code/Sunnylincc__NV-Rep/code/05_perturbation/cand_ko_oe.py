"""Knockout and overexpression of the six candidate genes in the susceptible target cells, each against
100 random genes matched by mean expression and detection. Same propagation and readout as the screens.
Writes cand_ko_oe.csv, cand_ko_oe_null.csv"""
import os, sys, numpy as np, pandas as pd, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]; sys.path.insert(0, HERE)
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])
CANDS = [g.upper() for g in CFG["candidates"]]
N_NULL_G = 100
RESC = np.where(~is_sus)[0]
q90_res = np.quantile(Ld[RESC], 0.9, axis=0)

E1 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K); E2 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K, exclude=hk)
models = []
for s in SEEDS:
    Z, f = train_module_fn(E1, E2, sub, all_idx, s)
    models.append(dict(Z=Z, f=f, axis=Z[~is_sus].mean(0) - Z[is_sus].mean(0)))

def shift(P):
    Eq = C.topk_embed(sp.csr_matrix(P), genes, G.GV, G.GIDX, k=K); out = []
    for m in models:
        Zq = m["f"](Eq); ax = m["axis"]; out.append(((Zq - m["Z"][tgt]) @ ax) / (ax @ ax))
    return float(np.mean(out, 0).mean()), np.array([o.mean() for o in out])

def perturb(j, target_value=None):
    P = Ld[tgt].copy()
    d = (-P[:, j]) if target_value is None else np.clip(target_value - P[:, j], 0, None)
    if not np.any(d): return None
    P[:, j] += d
    keep, beta = propagate(j)
    P[:, keep] = np.clip(P[:, keep] + d[:, None] * beta[None, :], 0, None)
    return P

mu = Ld[tgt].mean(0); det = (Ld[tgt] > 0).mean(0)
dec = pd.qcut(pd.Series(mu).rank(method="first"), 10, labels=False).values
qui = pd.qcut(pd.Series(det).rank(method="first"), 5, labels=False).values
rng = np.random.default_rng(7)
def pool(j):
    p = np.where((dec == dec[j]) & (qui == qui[j]) & (np.arange(len(mu)) != j))[0]
    if len(p) < N_NULL_G:
        allg = np.arange(len(mu)); allg = allg[allg != j]
        p = allg[np.argsort(np.abs(mu[allg] - mu[j]))[:200]]
    return p

rows, nulls = [], []
for g in CANDS:
    j = gi[g]
    for mode, tv in [("KO", None), ("OE", q90_res[j])]:
        P = perturb(j, tv)
        if P is None:
            rows.append(dict(gene=g, mode=mode, shift=0.0, seeds_pos=0, null_pct=np.nan)); continue
        sh, ss = shift(P)
        ns = []
        for jj in rng.choice(pool(j), N_NULL_G, replace=False):
            Pn = perturb(int(jj), q90_res[int(jj)] if mode == "OE" else None)
            if Pn is None: continue
            ns.append(shift(Pn)[0])
        ns = np.array(ns)
        nulls += [dict(gene=g, mode=mode, shift=float(v)) for v in ns]
        rows.append(dict(gene=g, mode=mode, shift=sh, seeds_pos=int((ss > 0).sum()),
                         seed_sd=float(np.std(ss)), null_pct=float((ns >= sh).mean()), n_null=len(ns)))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(os.path.join(HERE, "cand_ko_oe.csv"), index=False)
pd.DataFrame(nulls).to_csv(os.path.join(HERE, "cand_ko_oe_null.csv"), index=False)
