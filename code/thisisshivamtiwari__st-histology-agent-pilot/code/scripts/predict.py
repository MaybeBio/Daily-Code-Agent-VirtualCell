"""Predict the top-50 highly variable genes from frozen histology embeddings (ridge), per-gene Pearson r.
Spatially blocked CV: tissue cut into a 6x6 grid, 5 folds over grid blocks (whole blocks held out).
Random 5-fold CV reported alongside to show how much neighbour leakage inflates r."""
import json, os
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scanpy as sc
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold, KFold
from sklearn.decomposition import PCA
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get("ST_OUT", ROOT / "results"))  # v2 gate writes elsewhere
a = ad.read_h5ad(ROOT / "_raw" / "visium_hne_adata.h5ad")
X = np.load(ROOT / "cache" / "dinov2_emb.npy")
b = a.copy()
if "counts" in b.layers:
    b.X = b.layers["counts"].copy(); sc.pp.normalize_total(b); sc.pp.log1p(b)
sc.pp.highly_variable_genes(b, n_top_genes=50, flavor="seurat")
genes = b.var_names[b.var.highly_variable].tolist()
Y = b[:, genes].X
Y = Y.toarray() if hasattr(Y, "toarray") else np.asarray(Y)
xy = np.asarray(a.obsm["spatial"])
gx = np.digitize(xy[:, 0], np.quantile(xy[:, 0], np.linspace(0, 1, 7)[1:-1]))
gy = np.digitize(xy[:, 1], np.quantile(xy[:, 1], np.linspace(0, 1, 7)[1:-1]))
groups = gx * 6 + gy


def cv(splitter, **kw):
    P = np.zeros_like(Y)
    for tr, te in splitter.split(X, Y, **kw):
        m = make_pipeline(StandardScaler(), PCA(128, random_state=0), RidgeCV(alphas=np.logspace(-1, 4, 12)))
        m.fit(X[tr], Y[tr]); P[te] = m.predict(X[te])
    r = np.array([np.corrcoef(P[:, j], Y[:, j])[0, 1] for j in range(Y.shape[1])])
    return P, r


Pb, rb = cv(GroupKFold(5), groups=groups)
Pr, rr = cv(KFold(5, shuffle=True, random_state=0))
df = pd.DataFrame(dict(gene=genes, r_blocked=rb.round(4), r_random=rr.round(4))).sort_values("r_blocked", ascending=False)
df.to_csv(OUT / "per_gene_r.csv", index=False)
np.save(ROOT / "cache" / "pred_blocked.npy", Pb)
json.dump(dict(spots=int(len(Y)), genes=genes, blocked=dict(median_r=round(float(np.median(rb)), 3), n_r_gt_0_3=int((rb > 0.3).sum()),
                                                            n_r_gt_0_5=int((rb > 0.5).sum())),
               random=dict(median_r=round(float(np.median(rr)), 3), n_r_gt_0_3=int((rr > 0.3).sum()), n_r_gt_0_5=int((rr > 0.5).sum()))),
          open(OUT / "predict_summary.json", "w"), indent=1)
print(df.head(10).to_string(index=False)); print(open(OUT / "predict_summary.json").read()[-400:])
