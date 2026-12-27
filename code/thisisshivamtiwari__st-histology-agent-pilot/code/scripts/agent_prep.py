"""Prepare the agent's world: Leiden clusters (unnamed integers, from measured expression), PanglaoDB mouse brain markers,
and two expression tables for the marker genes: measured, and predicted from histology (ridge on DINOv2 embeddings,
spatially blocked 5-fold CV, so every spot's prediction comes from a model that never saw its block)."""
import json, gzip, os
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scanpy as sc
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold
from sklearn.decomposition import PCA
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get("ST_OUT", ROOT / "results"))  # v2 gate writes elsewhere
TYPES = ["Interneurons", "Neurons", "Oligodendrocytes", "Cajal-Retzius cells", "Microglia", "Astrocytes", "Ependymal cells",
         "Neural stem/precursor cells", "Neuroblasts", "Immature neurons", "Pyramidal cells", "Oligodendrocyte progenitor cells",
         "Tanycytes", "Neuroendocrine cells", "Choroid plexus cells", "Dopaminergic neurons", "Meningeal cells",
         "GABAergic neurons", "Radial glia cells", "Glutaminergic neurons"]

a = ad.read_h5ad(ROOT / "_raw" / "visium_hne_adata.h5ad")
b = a.copy()
if "counts" in b.layers:
    b.X = b.layers["counts"].copy(); sc.pp.normalize_total(b); sc.pp.log1p(b)
sc.pp.highly_variable_genes(b, n_top_genes=2000, flavor="seurat")
c = b[:, b.var.highly_variable].copy()
sc.pp.scale(c, max_value=10); sc.tl.pca(c, n_comps=30, random_state=0)
sc.pp.neighbors(c, random_state=0); sc.tl.leiden(c, resolution=0.5, random_state=0, flavor="igraph", n_iterations=2)
clusters = c.obs["leiden"].astype(int).values

pg = pd.read_csv(ROOT / "_raw" / "PanglaoDB_markers_27_Mar_2020.tsv.gz", sep="\t")
pg = pg[pg.species.str.contains("Mm") & (pg.organ == "Brain") & pg["cell type"].isin(TYPES)].copy()
upper = {g.upper(): g for g in b.var_names}
pg["gene"] = pg["official gene symbol"].str.upper().map(upper)
pg = pg.dropna(subset=["gene"]).sort_values(["cell type", "canonical marker", "sensitivity_mouse"], ascending=[True, False, False])
markers = {t: pg[pg["cell type"] == t].gene.drop_duplicates().tolist() for t in TYPES}
genes = sorted({g for v in markers.values() for g in v})
E = b[:, genes].X; E = E.toarray() if hasattr(E, "toarray") else np.asarray(E)

X = np.load(ROOT / "cache" / "dinov2_emb.npy")
xy = np.asarray(a.obsm["spatial"])
gx = np.digitize(xy[:, 0], np.quantile(xy[:, 0], np.linspace(0, 1, 7)[1:-1]))
gy = np.digitize(xy[:, 1], np.quantile(xy[:, 1], np.linspace(0, 1, 7)[1:-1]))
P = np.zeros_like(E)
for tr, te in GroupKFold(5).split(X, E, groups=gx * 6 + gy):
    m = make_pipeline(StandardScaler(), PCA(128, random_state=0), RidgeCV(alphas=np.logspace(-1, 4, 12))).fit(X[tr], E[tr])
    P[te] = m.predict(X[te])

# Ground truth: per cluster, mean of z-scored measured expression over the type's markers (all markers in the data).
Z = (E - E.mean(0)) / (E.std(0) + 1e-9)
gt = {}
for t in TYPES:
    idx = [genes.index(g) for g in markers[t]]
    s = pd.Series(Z[:, idx].mean(1)).groupby(clusters).mean().sort_values(ascending=False)
    gt[t] = dict(n_markers=len(idx), ranking=[int(k) for k in s.index], scores=[round(float(v), 3) for v in s.values])
(ROOT / "cache").mkdir(exist_ok=True)
np.savez_compressed(ROOT / "cache" / "agent_world.npz", E=E, P=P, clusters=clusters, xy=xy, genes=np.array(genes))
json.dump(dict(markers=markers, gt=gt, n_clusters=int(clusters.max() + 1),
               region_annotation_by_cluster=pd.crosstab(clusters, a.obs["cluster"]).idxmax(axis=1).to_dict() if "cluster" in a.obs else {}),
          open(OUT / "agent_world.json", "w"), indent=1, default=str)
r = [np.corrcoef(P[:, j], E[:, j])[0, 1] for j in range(len(genes))]
print(len(genes), "marker genes; clusters", clusters.max() + 1, "; median r of predicted marker genes", round(float(np.nanmedian(r)), 3))
print({t: (gt[t]["n_markers"], gt[t]["ranking"][:3]) for t in TYPES})
