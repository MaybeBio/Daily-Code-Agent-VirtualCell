"""Step 7a: supervised heads on frozen representations with internal and external validation.

Design (no hyper-parameter tuning, so there is no selection leakage):
  * Development set D = studies S1-S4.  External test set E = S5 (never used for fitting anything supervised).
  * Internal validation: 5-fold donor-grouped, label-stratified CV inside D.
  * External validation: fit on all of D, test on E.  PCA is fitted on D only and E is projected (inductive).
    Harmony and scVI embeddings were computed on all cells without labels (transductive) - flagged in output.
  * Learning curve: external macro-F1 vs number of training donors (answers 'is the cohort big enough?').
Usage: python -m src.s7_heads [max_len=512]
"""
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, f1_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from threadpoolctl import threadpool_limits

from .common import H5AD, OUT

EXTERNAL = "S5"
rng = np.random.default_rng(0)


threadpool_limits(limits=4)  # many tiny BLAS calls: 18 threads oversubscribe and run ~10x slower


def lr():
    return make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=200, tol=1e-3, class_weight="balanced"))


def score(y, p):
    return dict(macro_f1=f1_score(y, p, average="macro"), bal_acc=balanced_accuracy_score(y, p), n=len(y))


def pca_fit_project(a: ad.AnnData, tr, te, n=50):
    b = a[tr].copy()
    sc.pp.highly_variable_genes(b, n_top_genes=3000, batch_key="study", flavor="seurat")
    hv = b.var.highly_variable.values
    b = b[:, hv].copy()
    sc.pp.scale(b, max_value=10)
    sc.pp.pca(b, n_comps=n, random_state=0)
    t = a[te][:, hv].copy()
    X = t.X.toarray() if hasattr(t.X, "toarray") else np.asarray(t.X)
    X = np.clip((X - b.var["mean"].values) / b.var["std"].values, None, 10)
    return b.obsm["X_pca"], X @ b.varm["PCs"]


def main(max_len: int = 512) -> None:
    a = ad.read_h5ad(H5AD / "combined.h5ad")
    z = np.load(OUT / "embeddings_all.npz")
    emb = {k.replace("_", " "): z[k] for k in z.files}
    n = z[z.files[0]].shape[0]
    a = a[:n].copy()
    obs = a.obs
    ok = (obs.lineage != "ambiguous").values
    D = ok & (obs.study != EXTERNAL).values
    E = ok & (obs.study == EXTERNAL).values
    y = obs.lineage.values
    donors = obs.donor.values
    print("dev cells", D.sum(), "donors", len(set(donors[D])), "| external cells", E.sum(), "donors", len(set(donors[E])), flush=True)

    reps = {k: v for k, v in emb.items() if not k.startswith("PCA")}
    cv_rows, ext_rows = [], []
    # ---- internal CV (representation computed once; PCA here is the precomputed all-cell PCA) ----
    skf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=0)
    idxD = np.flatnonzero(D)
    for name, X in {**{"PCA (HVG)": emb.get("PCA (HVG)")}, **reps}.items():
        if X is None:
            continue
        for f, (tr, te) in enumerate(skf.split(idxD, y[idxD], donors[idxD])):
            clf = lr().fit(X[idxD[tr]], y[idxD[tr]])
            r = score(y[idxD[te]], clf.predict(X[idxD[te]]))
            cv_rows.append(dict(method=name, fold=f, **r))
        print("CV done", name, flush=True)
    cv = pd.DataFrame(cv_rows)
    cv.to_csv(OUT / "supervised_internal_cv.csv", index=False)

    # ---- external ----
    for name, X in reps.items():
        clf = lr().fit(X[D], y[D])
        ext_rows.append(dict(method=name, protocol="transductive" if "Harmony" in name or "scVI" in name else "inductive",
                             **score(y[E], clf.predict(X[E]))))
    Xtr, Xte = pca_fit_project(a, D, E)
    clf = lr().fit(Xtr, y[D])
    ext_rows.append(dict(method="PCA (HVG, fit on D only)", protocol="inductive", **score(y[E], clf.predict(Xte))))
    ext = pd.DataFrame(ext_rows)
    ext.to_csv(OUT / "supervised_external_heads.csv", index=False)

    # ---- learning curve over number of training donors (external macro-F1) ----
    dev_donors = np.array(sorted(set(donors[D])))
    rows = []
    for k in (4, 8, 16, 24, len(dev_donors)):
        k = min(k, len(dev_donors))
        for rep in range(5 if k < len(dev_donors) else 1):
            pick = rng.choice(dev_donors, size=k, replace=False)
            m = D & np.isin(donors, pick)
            if len(set(y[m])) < 3:
                continue
            for name in ("Geneformer-10M zero-shot (L%d)" % max_len, "Harmony (PCA)"):
                if name not in emb:
                    continue
                clf = lr().fit(emb[name][m], y[m])
                yt = y[E]
                keep = np.isin(yt, clf.classes_)
                rows.append(dict(method=name, n_donors=k, rep=rep, **score(yt[keep], clf.predict(emb[name][E][keep]))))
    lc = pd.DataFrame(rows)
    lc.to_csv(OUT / "learning_curve_donors.csv", index=False)

    print("\nInternal 5-fold donor-grouped CV (macro-F1 mean±sd):")
    print(cv.groupby("method").macro_f1.agg(["mean", "std"]).round(3).to_string())
    print("\nExternal (S5):")
    print(ext.round(3).to_string(index=False))
    print("\nLearning curve:")
    print(lc.groupby(["method", "n_donors"]).macro_f1.agg(["mean", "std"]).round(3).to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 512)
