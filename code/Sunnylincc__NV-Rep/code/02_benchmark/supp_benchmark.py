import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Supplementary benchmark: per-cell predictions for the five main methods (supervised references only with SUPP_REFS=1).
Main methods (identical settings to fm_plus_nvrep.py): scVI, scGPT, scFoundation, GenePT (each alone, KNN) and
NV-Rep (stage 1 top-20 GenePT input + supervised contrastive module, KNN).
Supervised references, trained on training-cell labels only: scANVI (initialised from the same scVI model, test labels
hidden) and CellTypist (logistic regression on all log-normalised genes).
Writes supp/{ds}_{arg}_metrics.csv and supp/{ds}_{arg}_pred.csv (one row per test cell and method).
Usage: python supp_benchmark.py <MN|RGC> <seed|LOSO_seed>"""
import sys, os, time
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fm_plus_nvrep.py")).read().split("\nseed = (")[0]
exec(src)  # data loading, NV-Rep module, KNN and metric helpers from the main benchmark
import celltypist
from sklearn.linear_model import LogisticRegressionCV, LogisticRegression as _LR
from sklearn.pipeline import make_pipeline
_ctt = sys.modules["celltypist.train"]
def _LRcompat(*a, **k):
    k.pop("multi_class", None); return _LR(*a, **k)   # newer scikit-learn removed multi_class; CellTypist otherwise unchanged
_ctt.LogisticRegression = _LRcompat

seed = (int(arg.split("_")[1]) if "_" in arg else 42) if arg.startswith("LOSO") else int(arg)
WORKDIR = os.path.dirname(os.path.abspath(__file__))
OD = os.path.join(WORKDIR, "supp"); os.makedirs(OD, exist_ok=True)

def scvi_model(seed):
    c = X[:, HVG].copy(); c.data = np.round(np.clip(c.data, 0, None))
    scvi.settings.seed = seed; b = ad.AnnData(sp.csr_matrix(c)); scvi.model.SCVI.setup_anndata(b)
    vi = scvi.model.SCVI(b, n_hidden=128, n_latent=128, n_layers=1, dropout_rate=0.1, gene_likelihood="zinb")
    vi.train(max_epochs=400, early_stopping=True, early_stopping_patience=20, accelerator="cpu", enable_progress_bar=False)
    return vi, b

def scanvi(vi, b, y, tr, te, seed):
    scvi.settings.seed = seed
    a = b.copy(); lbl = y.astype(object).copy(); lbl[te] = "Unknown"; a.obs["label"] = pd.Categorical(lbl)
    m = scvi.model.SCANVI.from_scvi_model(vi, labels_key="label", unlabeled_category="Unknown", adata=a)
    m.train(max_epochs=200, early_stopping=True, early_stopping_patience=10, accelerator="cpu", enable_progress_bar=False)
    P = m.predict(a[te], soft=True); cls = np.array(P.columns).astype(str)
    return cls[np.argmax(P.values, 1)], P.values, cls

def ctypist(y, tr, te):
    a = ad.AnnData(L[tr]); a.var_names = pd.Index(genes).astype(str); a.var_names_make_unique(); a.obs["y"] = y[tr]
    m = celltypist.train(a, labels="y", n_jobs=2, max_iter=500, check_expression=False)
    bb = ad.AnnData(L[te]); bb.var_names = a.var_names
    r = celltypist.annotate(bb, model=m, majority_voting=False); P = r.probability_matrix; cls = np.array(P.columns).astype(str)
    return np.asarray(r.predicted_labels["predicted_labels"]).astype(str), P.values, cls

E1, E2 = topk_embed(L, genes), topk_embed(L, genes, exclude=HK)
GP = genept_w(L, genes)
SG = np.load(os.path.join(WORKDIR, f"scgpt_{ds}_seed{seed}.npy"))
SF = np.load(os.path.join(WORKDIR, f"scfoundation_{ds}.npy"))
t0 = time.time(); vi, vb = scvi_model(seed); ZV = vi.get_latent_representation(); print(f"scVI {time.time() - t0:.0f}s", flush=True)

def predict_all(y, tr, te):
    out = []
    for name, Z in [("scVI", ZV), ("scGPT", SG), ("scFoundation", SF), ("GenePT", GP)]:
        p, P, c = knn(Z, y, tr, te); out.append((name, "Main", p, P, c))
    p, P, c = knn(nvrep_module(E1, E2, y, tr, seed), y, tr, te); out.append(("NV-Rep", "Main", p, P, c))
    if os.environ.get("SUPP_REFS") == "1":  # optional supervised references, not used in the current supplement
        out.append(("scANVI", "Supervised reference", *scanvi(vi, vb, y, tr, te, seed)))
        out.append(("CellTypist", "Supervised reference", *ctypist(y, tr, te)))
    return out

mrows, prow = [], []
if arg.startswith("LOSO"):
    y = lab["susceptibility"]; pool = {}
    for held in sorted(np.unique(sub)):
        te = np.where(sub == held)[0]; tr = np.where(sub != held)[0]
        for name, grp, p, P, c in predict_all(y, tr, te):
            ps = P[:, list(c).index("Susceptible")]
            pool.setdefault((name, grp), []).append((y[te], p, ps))
            prow += [dict(dataset=ds, task="susceptibility_LOSO", seed=seed, split=held, cell=int(i), method=name, y_true=t, y_pred=q, p_susceptible=float(s))
                     for i, t, q, s in zip(te, y[te], p, ps)]
        print(held, flush=True)
    for (name, grp), Lp in pool.items():
        yt = np.concatenate([a for a, _, _ in Lp]); p = np.concatenate([b for _, b, _ in Lp]); ps = np.concatenate([c for _, _, c in Lp])
        pos = (yt == "Susceptible").astype(int)
        mrows.append(dict(dataset=ds, task="susceptibility_LOSO", method=name, group=grp, seed=seed, **met(yt, p),
                          AUROC=roc_auc_score(pos, ps), AUPRC=average_precision_score(pos, ps)))
else:
    for task, y in lab.items():
        if task == "susceptibility": continue
        tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=seed)
        for name, grp, p, P, c in predict_all(y, tr, te):
            Pc = np.zeros((len(te), len(np.unique(y)))); cls = np.unique(y)
            for j, k in enumerate(c):
                if k in cls: Pc[:, list(cls).index(k)] = P[:, j]
            mrows.append(dict(dataset=ds, task=task, method=name, group=grp, seed=seed, **met(y[te], p), **auc_metrics(y[te], Pc, cls)))
            prow += [dict(dataset=ds, task=task, seed=seed, cell=int(i), method=name, y_true=t, y_pred=q) for i, t, q in zip(te, y[te], p)]
        print(task, flush=True)
pd.DataFrame(mrows).to_csv(f"{OD}/{ds}_{arg}_metrics.csv", index=False)
pd.DataFrame(prow).to_csv(f"{OD}/{ds}_{arg}_pred.csv", index=False)
print(pd.DataFrame(mrows).groupby(["task", "method"])[["Accuracy", "Macro_F1", "AUROC"]].mean().round(3), flush=True)
