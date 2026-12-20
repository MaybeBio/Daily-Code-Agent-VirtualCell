import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Ablation of NV-Rep's gene number K (top-K expressed genes per cell in stage 1). Same splits, module and KNN as the
main benchmark. Usage: python ablate_k.py <MN|RGC>  writes ablate_k_{ds}.csv"""
import sys, os
ds = sys.argv[1]; sys.argv = ["x", ds, "42"]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fm_plus_nvrep.py")).read().split("\nseed = (")[0])
rows = []
for K in [5, 10, 20, 50, 100, 200]:
    E1, E2 = topk_embed(L, genes, k=K), topk_embed(L, genes, k=K, exclude=HK)
    for task, y in lab.items():
        if task == "susceptibility": continue
        for s in [42, 123, 456, 789, 1024]:
            tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=s)
            p, P, cls = knn(nvrep_module(E1, E2, y, tr, s), y, tr, te)
            rows.append(dict(dataset=ds, task=task, K=K, seed=s, **met(y[te], p), **auc_metrics(y[te], P, cls)))
    print(K, flush=True)
D = pd.DataFrame(rows); D.to_csv(f"ablate_k_{ds}.csv", index=False); print(D.groupby(["task", "K"]).Accuracy.mean().round(3))
