import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Nested selection of NV-Rep's gene number K (top-K expressed genes per cell, stage 1). The test cells are never used.
Subtype tasks: for each outer split (same seeds and stratified 80/20 splits as the main benchmark), a stratified
5-fold cross-validation inside the training cells scores every K (NV-Rep module trained on the inner training folds,
KNN accuracy on the inner validation fold); the K with the highest mean inner accuracy (ties to the smaller K) is
then used to train on all training cells and predict the test cells.
Vulnerability (held-out subtype): for each held-out subtype, K is chosen by leave-one-subtype-out within the five
training subtypes (pooled inner accuracy), then the model is trained on all five and predicts the held-out subtype.
Each outer split is checkpointed in nested_ckpt/, so an interrupted run resumes.
Usage: python nested_k.py <MN|RGC|LOSO>
Writes nested_metrics_{mode}.csv (rows in the format of res_fm_plus_nvrep_allmetrics.csv, base 'NV-Rep input',
variants 'alone' = stage 1 at the chosen K and '+ NV-Rep' = full NV-Rep), nested_inner_{mode}.csv (inner scores)
and nested_pred_{mode}.csv (test-cell predictions of full NV-Rep)."""
import sys, os
mode = sys.argv[1]; ds = "RGC" if mode == "LOSO" else mode
sys.argv = ["x", ds, "42"]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fm_plus_nvrep.py")).read().split("\nseed = (")[0])
from sklearn.model_selection import StratifiedKFold
KS = [5, 10, 20, 50, 100, 200]; SEEDS = [42, 123, 456, 789, 1024]
EMB = {K: (topk_embed(L, genes, k=K), topk_embed(L, genes, k=K, exclude=HK)) for K in KS}   # label-free, per cell
def fit_predict(K, y, tr, te, seed):
    E1, E2 = EMB[K]; return knn(nvrep_module(E1, E2, y, tr, seed), y, tr, te)
def pick(scores):  # highest mean inner accuracy, ties to the smaller K
    best = max(scores.values()); return min(k for k, v in scores.items() if v >= best - 1e-12)
import pickle
CK = "nested_ckpt"; os.makedirs(CK, exist_ok=True)   # one file per outer split, so an interrupted run resumes
def ck_load(tag):
    f = f"{CK}/{mode}_{tag}.pkl"; return pickle.load(open(f, "rb")) if os.path.exists(f) else None
def ck_save(tag, obj): pickle.dump(obj, open(f"{CK}/{mode}_{tag}.pkl", "wb"))
rows, inner, preds = [], [], []
if mode != "LOSO":
    for task, y in lab.items():
        if task == "susceptibility": continue
        for s in SEEDS:
            got = ck_load(f"{task}_{s}")
            if got is not None: r_, i_, p_ = got; rows += r_; inner += i_; preds += p_; continue
            r0, i0, p0 = len(rows), len(inner), len(preds)
            tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=s)
            sc = {}
            for K in KS:
                acc = []
                for itr, iva in StratifiedKFold(5, shuffle=True, random_state=s).split(tr, y[tr]):
                    p, _, _ = fit_predict(K, y, tr[itr], tr[iva], s); acc.append((p == y[tr[iva]]).mean())
                sc[K] = float(np.mean(acc)); inner.append(dict(dataset=ds, task=task, seed=s, K=K, inner_accuracy=sc[K]))
            K = pick(sc)
            p, P, cls = fit_predict(K, y, tr, te, s)
            rows.append(dict(dataset=ds, task=task, base="NV-Rep input", kind="NV-Rep", variant="+ NV-Rep", seed=s, K_selected=K, **met(y[te], p), **auc_metrics(y[te], P, cls)))
            p1, P1, c1 = knn(EMB[K][0], y, tr, te)
            rows.append(dict(dataset=ds, task=task, base="NV-Rep input", kind="NV-Rep", variant="alone", seed=s, K_selected=K, **met(y[te], p1), **auc_metrics(y[te], P1, c1)))
            preds += [dict(dataset=ds, task=task, seed=s, cell=int(i), method="NV-Rep", y_true=t, y_pred=q) for i, t, q in zip(te, y[te], p)]
            print(ds, task, s, "K =", K, round(float((p == y[te]).mean()), 3), flush=True)
            ck_save(f"{task}_{s}", (rows[r0:], inner[i0:], preds[p0:]))
else:
    y = lab["susceptibility"]
    for s in SEEDS:
        pool = {"+ NV-Rep": [], "alone": []}
        for held in sorted(np.unique(sub)):
            got = ck_load(f"{s}_{held}")
            if got is not None:
                r_, i_, p_, pl = got; rows += r_; inner += i_; preds += p_
                for v in pool: pool[v].append(pl[v])
                continue
            r0, i0, p0 = len(rows), len(inner), len(preds)
            te = np.where(sub == held)[0]; tr = np.where(sub != held)[0]
            sc = {}
            for K in KS:
                yt, pp = [], []
                for ih in sorted(np.unique(sub[tr])):
                    iva = tr[sub[tr] == ih]; itr = tr[sub[tr] != ih]
                    p, _, _ = fit_predict(K, y, itr, iva, s); yt.append(y[iva]); pp.append(p)
                sc[K] = float((np.concatenate(yt) == np.concatenate(pp)).mean())
                inner.append(dict(dataset=ds, task="susceptibility_LOSO", seed=s, held_out=held, K=K, inner_accuracy=sc[K]))
            K = pick(sc)
            p, P, cls = fit_predict(K, y, tr, te, s)
            pool["+ NV-Rep"].append((y[te], p, P[:, list(cls).index("Susceptible")]))
            p1, P1, c1 = knn(EMB[K][0], y, tr, te); pool["alone"].append((y[te], p1, P1[:, list(c1).index("Susceptible")]))
            rows.append(dict(dataset=ds, task="susceptibility_LOSO_split", base="NV-Rep input", kind="NV-Rep", variant="+ NV-Rep", seed=s, split=held,
                             true_label=y[te][0], K_selected=K, Accuracy=accuracy_score(y[te], p), n_test=len(te)))
            ps_ = P[:, list(cls).index("Susceptible")]
            preds += [dict(dataset=ds, task="susceptibility_LOSO", seed=s, split=held, cell=int(i), method="NV-Rep", y_true=t, y_pred=q, p_susceptible=float(r)) for i, t, q, r in zip(te, y[te], p, ps_)]
            print(s, held, "K =", K, round(float((p == y[te]).mean()), 3), flush=True)
            ck_save(f"{s}_{held}", (rows[r0:], inner[i0:], preds[p0:], {v: pool[v][-1] for v in pool}))
        for v, Lp in pool.items():
            yt = np.concatenate([a for a, _, _ in Lp]); p = np.concatenate([b for _, b, _ in Lp]); ps = np.concatenate([c for _, _, c in Lp])
            pos = (yt == "Susceptible").astype(int)
            rows.append(dict(dataset=ds, task="susceptibility_LOSO", base="NV-Rep input", kind="NV-Rep", variant=v, seed=s, **met(yt, p),
                             AUROC=roc_auc_score(pos, ps), AUPRC=average_precision_score(pos, ps)))
pd.DataFrame(rows).to_csv(f"nested_metrics_{mode}.csv", index=False)
pd.DataFrame(inner).to_csv(f"nested_inner_{mode}.csv", index=False)
pd.DataFrame(preds).to_csv(f"nested_pred_{mode}.csv", index=False)
R = pd.DataFrame(rows); print(R[R.task.isin(["binary", "4class", "subtype", "susceptibility_LOSO"])].groupby(["task", "variant"])[["Accuracy", "AUROC"]].mean().round(3))
