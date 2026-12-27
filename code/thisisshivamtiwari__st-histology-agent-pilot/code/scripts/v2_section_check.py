"""Post-hoc check on Part A (26 Dec, after seeing the result; the pre-set failure lines stand as scored).
The coronal AnnData from squidpy had genes seen in fewer than 5 spots removed; v2_section.py did not do that for the
sagittal section. Here the same filter is applied before choosing the top-50 HVGs, everything else unchanged.
Needs cache/dinov2_emb_sagittal.npy from v2_section.py. Writes results/v2/section2_check.json."""
import json
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc
from sklearn.decomposition import PCA
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def ridge():
    return make_pipeline(StandardScaler(), PCA(128, random_state=0), RidgeCV(alphas=np.logspace(-1, 4, 12)))


def dense(m):
    return m.toarray() if hasattr(m, "toarray") else np.asarray(m)


def summary(r):
    r = np.asarray(r, float)
    return dict(genes=int(np.isfinite(r).sum()), median_r=round(float(np.nanmedian(r)), 3), n_r_gt_0_3=int((r > 0.3).sum()),
                n_r_gt_0_5=int((r > 0.5).sum()))

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "v2"
s = sc.read_visium(ROOT / "_raw" / "sagittal_posterior")
s.var_names_make_unique()
sc.pp.filter_genes(s, min_cells=5)
sc.pp.normalize_total(s); sc.pp.log1p(s)
Xs = np.load(ROOT / "cache" / "dinov2_emb_sagittal.npy")
xy = np.asarray(s.obsm["spatial"], float)
b = s.copy()
sc.pp.highly_variable_genes(b, n_top_genes=50, flavor="seurat")
genes = b.var_names[b.var.highly_variable].tolist()
Y = dense(b[:, genes].X)
gx = np.digitize(xy[:, 0], np.quantile(xy[:, 0], np.linspace(0, 1, 7)[1:-1]))
gy = np.digitize(xy[:, 1], np.quantile(xy[:, 1], np.linspace(0, 1, 7)[1:-1]))
P = np.zeros_like(Y)
for tr, te in GroupKFold(5).split(Xs, Y, groups=gx * 6 + gy):
    P[te] = ridge().fit(Xs[tr], Y[tr]).predict(Xs[te])
r = [np.corrcoef(P[:, j], Y[:, j])[0, 1] for j in range(Y.shape[1])]
top = sorted(zip(genes, np.round(r, 3)), key=lambda t: -t[1])[:5]
res = dict(note="post hoc: min_cells=5 gene filter as in the coronal object, then top-50 HVGs, 6x6 blocked CV",
           genes_kept=int(s.n_vars), within_blocked=summary(r), top5=[[g, float(v)] for g, v in top],
           overlap_with_unfiltered_hvgs=len(set(genes) & set(pd.read_csv(OUT / "section2_within_per_gene_r.csv").gene)))
json.dump(res, open(OUT / "section2_check.json", "w"), indent=1)
print(json.dumps(res, indent=1))
