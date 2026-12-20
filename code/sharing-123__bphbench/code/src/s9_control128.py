"""Step 9: like-for-like control - frozen Geneformer embeddings at the SAME 128-token length used for fine-tuning.

Same protocol as s7 (5-fold donor-grouped CV inside S1-S4, external test on S5, logistic-regression head).
Usage: python -m src.s9_control128
"""
import anndata as ad
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

from .common import H5AD, OUT
from .s7_heads import EXTERNAL, lr, score


def main() -> None:
    a = ad.read_h5ad(H5AD / "combined.h5ad", backed="r")
    X = np.load(OUT / "gf_emb_L128.npy")
    obs = a.obs.iloc[: len(X)]
    y, donors = obs.lineage.values, obs.donor.values
    ok = (y != "ambiguous")
    D = np.flatnonzero(ok & (obs.study != EXTERNAL).values)
    E = np.flatnonzero(ok & (obs.study == EXTERNAL).values)
    rows = []
    for f, (tr, te) in enumerate(StratifiedGroupKFold(5, shuffle=True, random_state=0).split(D, y[D], donors[D])):
        clf = lr().fit(X[D[tr]], y[D[tr]])
        rows.append(dict(method="Geneformer frozen (L128) + LR", fold=f, **score(y[D[te]], clf.predict(X[D[te]]))))
    cv = pd.DataFrame(rows)
    cv.to_csv(OUT / "control128_internal_cv.csv", index=False)
    clf = lr().fit(X[D], y[D])
    ext = pd.DataFrame([dict(method="Geneformer frozen (L128) + LR", **score(y[E], clf.predict(X[E])))])
    ext.to_csv(OUT / "control128_external.csv", index=False)
    print("internal 5-fold macro-F1: %.3f +- %.3f" % (cv.macro_f1.mean(), cv.macro_f1.std()))
    print(ext.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
