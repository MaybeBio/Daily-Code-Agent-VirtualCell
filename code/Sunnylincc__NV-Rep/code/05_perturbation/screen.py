"""Genome-wide in silico knockout screen, positive controls and overexpression, with the model and propagation of
perturb.py. Usage: python screen.py <screen|controls|oe>   (screen accepts optional START STOP for chunking)
  screen    knockout of every gene detected in at least 5% of C28 and C36 cells -> screen_<start>.csv
  controls  knockout of genes whose knockout protects RGCs after optic nerve crush -> controls.csv (+ matched null)
  oe        overexpression of resilience-associated candidates to their 90th percentile in resilient subtypes -> oe.csv
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
MODE = sys.argv[1]; ARGS = sys.argv[2:]
sys.argv = [sys.argv[0]]
src = open(os.path.join(HERE, "perturb.py")).read().split("rows, cells_rows = [], []")[0]
exec(src)
import numpy as np, pandas as pd

def shift_only(P):
    Eq = embed(P); out = []
    for m in models:
        Zq = m["f"](Eq); ax = m["axis"]
        out.append(((Zq - m["Z"][tgt]) @ ax) / (ax @ ax))
    return np.mean(out, 0), [float(o.mean()) for o in out]

def perturbed_oe(j, cells, value):
    P = Ld[cells].copy(); d = np.clip(value - P[:, j], 0, None)
    P[:, j] = P[:, j] + d
    keep, beta = propagate(j)
    P[:, keep] = np.clip(P[:, keep] + d[:, None] * beta[None, :], 0, None)
    return P

mu = Ld[tgt].mean(0); det = (Ld[tgt] > 0).mean(0)
ok = np.where(det >= 0.05)[0]
qmu = pd.Series(pd.qcut(mu[ok], 10, labels=False, duplicates="drop"), index=ok)
qdet = pd.Series(pd.qcut(det[ok], 5, labels=False, duplicates="drop"), index=ok)
def pool_for(j):
    if j not in qmu.index:   # gene below the detection cut-off: match on mean expression among all genes
        allg = np.where(det > 0)[0]; q = np.abs(mu[allg] - mu[j]); return allg[np.argsort(q)[1:201]]
    p = ok[(qmu.values == qmu[j]) & (qdet.values == qdet[j])]; return p[p != j]

if MODE == "screen":
    a, b = (int(ARGS[0]), int(ARGS[1])) if ARGS else (0, len(ok))
    rows, t0 = [], time.time()
    for n_, j in enumerate(ok[a:b]):
        sh, sseed = shift_only(perturbed_L(j, tgt, True))
        rows.append(dict(gene=genes[j], mean_expr=float(mu[j]), detection=float(det[j]), shift=float(sh.mean()),
                         shift_C28=float(sh[sub[tgt] == "28_FmidiOFF"].mean()), shift_C36=float(sh[sub[tgt] == "36_Novel"].mean()),
                         frac_cells_pos=float((sh > 0).mean()), seeds_pos=int(np.sum(np.array(sseed) > 0))))
        if n_ % 200 == 0: print(a + n_, len(ok), round(time.time() - t0), "s", flush=True)
    pd.DataFrame(rows).to_csv(f"screen_{a}.csv", index=False)

elif MODE in ("controls", "oe"):
    rng = np.random.default_rng(2)
    if MODE == "controls":
        GENESET = ["Atf3", "Atf4", "Cebpg", "Ddit3", "Map3k12", "Sarm1"]
        def run(j): return shift_only(perturbed_L(j, tgt, True))
    else:
        GENESET = list(CFG["overexpression_set"])
        res_cells = ~is_sus
        def run(j, v=None):
            v = np.quantile(Ld[res_cells, j], 0.9) if v is None else v
            return shift_only(perturbed_oe(j, tgt, v))
    rows, nulls = [], []
    for g in GENESET:
        if g.upper() not in gi: print(g, "not in data"); continue
        j = gi[g.upper()]
        sh, sseed = run(j)
        r = dict(gene=g, mean_expr=float(mu[j]), detection=float(det[j]), shift=float(sh.mean()),
                 shift_C28=float(sh[sub[tgt] == "28_FmidiOFF"].mean()), shift_C36=float(sh[sub[tgt] == "36_Novel"].mean()),
                 frac_cells_pos=float((sh > 0).mean()), seeds_pos=int(np.sum(np.array(sseed) > 0)), n_module=len(propagate(j)[0]))
        ns = []
        pl = pool_for(j)
        if len(pl) < 100:   # small matched bin: widen to the 200 genes nearest in mean expression
            allg = ok[ok != j]; pl = allg[np.argsort(np.abs(mu[allg] - mu[j]))[:200]]
        for jj in rng.choice(pl, 100, replace=False):
            s_, _ = run(int(jj)); ns.append(float(s_.mean()))
            nulls.append(dict(gene=g, null_gene=genes[jj], shift=ns[-1]))
        r["null_pct_shift"] = float(np.mean(np.array(ns) >= r["shift"]))
        rows.append(r); print(r, flush=True)
    pd.DataFrame(rows).to_csv(f"{MODE}.csv", index=False); pd.DataFrame(nulls).to_csv(f"{MODE}_null.csv", index=False)
