"""Second dataset: NeurIPS 2021 Open Problems bone-marrow CITE-seq (Luecken et al. 2021, GEO GSE194122).

90k BMMCs, 134 surface proteins, 9 donors measured at 4 sites. The split holds out a whole site:
  train / val / test_id   30,000 cells from sites 1-3 (80 / 10 / 10)
  test_ood                10,000 cells from site 4 (unseen site; its donors 8 and 9 are unseen, donor 1 is shared)
The file uses the same schema as data/pbmc50k.h5ad so that every script runs unchanged:
  celltype.l2 = the authors' 45 cell types (celltype.l1 / .l3 are copies), donor = the 12 site-donor batches,
  time = cell-cycle phase, obsm['protein'] = CLR-normalised ADT.
Only the 13,953 genes kept by the authors are available (the Hao PBMC file has all 20,729).
Output: data/bmmc/bmmc40k.h5ad
"""
import anndata
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

rng = np.random.default_rng(0)
raw = sc.read_h5ad("data/bmmc/GSE194122_cite.h5ad")
site4 = (raw.obs["Site"] == "site4").values
idx = np.sort(np.concatenate([rng.choice(np.where(site4)[0], 10000, replace=False), rng.choice(np.where(~site4)[0], 30000, replace=False)]))
raw = raw[idx]
C = sp.csr_matrix(raw.layers["counts"]).astype(np.float32)
gex, adt = (raw.var["feature_types"] == "GEX").values, (raw.var["feature_types"] == "ADT").values
ad = anndata.AnnData(X=C[:, gex].tocsr(), obs=raw.obs.copy(), var=raw.var[gex].copy())
ad.var_names_make_unique()

ood = (ad.obs["Site"] == "site4").values
u = rng.random(ad.n_obs)
split = np.where(ood, "test_ood", np.where(u < 0.8, "train", np.where(u < 0.9, "val", "test_id")))
P = np.log1p(C[:, adt].toarray())
ad.obsm["protein"] = (P - P.mean(1, keepdims=True)).astype(np.float32)
ad.uns["protein_names"] = list(raw.var_names[adt])
obs = pd.DataFrame(index=ad.obs_names)
obs["donor"] = ad.obs["batch"].astype(str).values
obs["site"] = ad.obs["Site"].astype(str).values
obs["time"] = ad.obs["GEX_phase"].astype(str).values
for c in ["celltype.l1", "celltype.l2", "celltype.l3"]:
    obs[c] = ad.obs["cell_type"].astype(str).values
obs["split"] = split
obs["log_ncounts"] = np.log(np.asarray(ad.X.sum(1)).ravel())
obs["log_ngenes"] = np.log(np.asarray((ad.X > 0).sum(1)).ravel())
for c in ["donor", "site", "time", "celltype.l1", "celltype.l2", "celltype.l3", "split"]:
    obs[c] = obs[c].astype("category")
ad = anndata.AnnData(X=ad.X, obs=obs, var=ad.var[["gene_id"]], obsm={"protein": ad.obsm["protein"]}, uns={"protein_names": ad.uns["protein_names"]})
print(ad); print(obs["split"].value_counts()); print(obs.groupby("split", observed=True)["donor"].value_counts().to_string())
print("median genes/cell:", np.exp(obs["log_ngenes"]).median(), "median counts:", np.exp(obs["log_ncounts"]).median(),
      "cell types in train:", obs["celltype.l2"][obs.split == "train"].nunique(), "integer counts:", bool(np.allclose(ad.X.data[:1000], np.round(ad.X.data[:1000]))))
ad.write_h5ad("data/bmmc/bmmc40k.h5ad")
