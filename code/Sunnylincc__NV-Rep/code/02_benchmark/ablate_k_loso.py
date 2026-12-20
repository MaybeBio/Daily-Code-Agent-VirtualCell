import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Gene-number ablation on the RGC held-out-subtype vulnerability task (same pooling as fm_plus_nvrep.py).
Usage: python ablate_k_loso.py   writes ablate_k_RGC_LOSO.csv"""
import sys, os
sys.argv = ["x", "RGC", "LOSO_42"]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fm_plus_nvrep.py")).read().split("\nseed = (")[0])
y = lab["susceptibility"]; rows = []
for K in [5, 10, 20, 50, 100, 200]:
    E1, E2 = topk_embed(L, genes, k=K), topk_embed(L, genes, k=K, exclude=HK)
    for s in [42, 123, 456, 789, 1024]:
        yt, pp, ps = [], [], []
        for held in sorted(np.unique(sub)):
            te = np.where(sub == held)[0]; tr = np.where(sub != held)[0]
            p, P, cls = knn(nvrep_module(E1, E2, y, tr, s), y, tr, te)
            yt.append(y[te]); pp.append(p); ps.append(P[:, list(cls).index("Susceptible")])
        yt, pp, ps = map(np.concatenate, (yt, pp, ps))
        rows.append(dict(K=K, seed=s, **met(yt, pp), AUROC=roc_auc_score(yt == "Susceptible", ps)))
    print(K, flush=True)
D = pd.DataFrame(rows); D.to_csv("ablate_k_RGC_LOSO.csv", index=False); print(D.groupby("K")[["Accuracy", "AUROC"]].agg(["mean", "std"]).round(3))
