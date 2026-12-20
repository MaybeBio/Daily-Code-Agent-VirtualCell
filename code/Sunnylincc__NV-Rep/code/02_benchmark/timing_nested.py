import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Wall-clock cost of NV-Rep with K chosen by nested cross-validation (same CPU, 2 threads, seed 42 split).
Two numbers per dataset: the final representation at the chosen K (stage 1 + stage 2 on all training cells), and the full
procedure including the choice of K (stage 1 for six K values, and stage 2 for 6 K x 5 inner folds, as in nested_k.py).
Writes res_timing_nested.csv. Usage: python timing_nested.py"""
import sys, os, time, warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
W = os.path.dirname(os.path.abspath(__file__)); rows = []
for ds, task in [("RGC", "subtype"), ("MN", "4class")]:
    sys.argv = ["x", ds, "42"]
    exec(open(os.path.join(W, "fm_plus_nvrep.py")).read().split("\nseed = (")[0])
    from sklearn.model_selection import StratifiedKFold
    y = lab[task]; tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=42)
    NK = pd.read_csv(f"{W}/nested_metrics_{ds}.csv"); K = int(NK[(NK.task == task) & (NK.seed == 42) & (NK.variant == "+ NV-Rep")].K_selected.iloc[0])
    KS = [5, 10, 20, 50, 100, 200]
    t0 = time.time()
    EMB = {k: (topk_embed(L, genes, k=k), topk_embed(L, genes, k=k, exclude=HK)) for k in KS}
    for k in KS:
        for itr, iva in StratifiedKFold(5, shuffle=True, random_state=42).split(tr, y[tr]):
            knn(nvrep_module(*EMB[k], y, tr[itr], 42), y, tr[itr], tr[iva])
    Z = nvrep_module(*EMB[K], y, tr, 42); t_all = time.time() - t0
    t0 = time.time(); E1, E2 = topk_embed(L, genes, k=K), topk_embed(L, genes, k=K, exclude=HK); Z = nvrep_module(E1, E2, y, tr, 42); t_final = time.time() - t0
    rows += [dict(dataset=ds, n_cells=n, K=K, method="NV-Rep, final model at chosen K", seconds=round(t_final, 2)),
             dict(dataset=ds, n_cells=n, K=K, method="NV-Rep, including nested choice of K", seconds=round(t_all, 2))]
    print(rows[-2:], flush=True)
pd.DataFrame(rows).to_csv(f"{W}/res_timing_nested.csv", index=False)
