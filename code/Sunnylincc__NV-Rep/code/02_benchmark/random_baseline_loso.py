import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Random-embedding baseline for the RGC held-out-subtype vulnerability task.
100 Gaussian embeddings (50 dimensions), same KNN (k = 10, cosine) and the same leave-one-subtype-out pooling
as fm_plus_nvrep.py. Writes random_baseline_LOSO.csv."""
import numpy as np, pandas as pd, anndata as ad
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import accuracy_score, cohen_kappa_score, f1_score, balanced_accuracy_score, roc_auc_score
l = ad.read_h5ad(f"{UPLOADS}/NV-Rep-baseline/RGC_432836332235_lowinput_processed.h5ad", backed="r")
sub = l.obs.cell_cluster.astype(str).values; y = l.obs.susceptibility.astype(str).values
R = []
for s in range(100):
    Z = np.random.default_rng(s).normal(size=(len(y), 50)); P = np.empty(len(y), object); ps = np.zeros(len(y))
    for h in np.unique(sub):
        te = sub == h; k = KNeighborsClassifier(10, metric="cosine").fit(Z[~te], y[~te])
        P[te] = k.predict(Z[te]); ps[te] = k.predict_proba(Z[te])[:, list(k.classes_).index("Susceptible")]
    R.append(dict(rep=s, Accuracy=accuracy_score(y, P), Balanced_acc=balanced_accuracy_score(y, P), Macro_F1=f1_score(y, P, average="macro"),
                  Weighted_F1=f1_score(y, P, average="weighted"), Kappa=cohen_kappa_score(y, P), AUROC=roc_auc_score(y == "Susceptible", ps)))
R = pd.DataFrame(R); R.to_csv(f"{WORK}/random_baseline_LOSO.csv", index=False)
print(R.drop(columns="rep").agg(["mean", "std"]).round(3))
