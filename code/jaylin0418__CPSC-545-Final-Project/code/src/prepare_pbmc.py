"""Subsample the Hao et al. 2021 PBMC CITE-seq data, build donor-held-out splits and probe targets.

Output: data/pbmc50k.h5ad
  X                 raw RNA UMI counts (all genes)
  obs['split']      train / val / test_id (donors P1-P6) / test_ood (donors P7, P8)
  obsm['protein']   CLR-normalised ADT (isotype controls removed)
  uns['protein_names']
"""
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

SEED = 0
N_PER_DONOR = 6250
OOD_DONORS = ["P7", "P8"]

rng = np.random.default_rng(SEED)
ad = sc.read_h5ad("data/pbmc_seurat_v4.h5ad")

idx = []
for d in sorted(ad.obs["donor"].unique()):
    cells = np.where(ad.obs["donor"].values == d)[0]
    idx.append(rng.choice(cells, N_PER_DONOR, replace=False))
idx = np.sort(np.concatenate(idx))
ad = ad[idx].copy()
ad.X = sp.csr_matrix(ad.X).astype(np.float32)

# splits: cells of in-distribution donors go 80/10/10, OOD donors are test only
split = np.empty(ad.n_obs, dtype=object)
ood = ad.obs["donor"].isin(OOD_DONORS).values
split[ood] = "test_ood"
u = rng.random(ad.n_obs)
split[~ood & (u < 0.8)] = "train"
split[~ood & (u >= 0.8) & (u < 0.9)] = "val"
split[~ood & (u >= 0.9)] = "test_id"
ad.obs["split"] = pd.Categorical(split)

# protein targets: drop isotype controls, centred log-ratio per cell
prot = ad.obsm["protein_counts"]
keep = [c for c in prot.columns if "IgG" not in c and "Isotype" not in c.title()]
P = np.log1p(prot[keep].values.astype(np.float32))
P = P - P.mean(1, keepdims=True)
ad.obsm["protein"] = P
ad.uns["protein_names"] = keep
del ad.obsm["protein_counts"]

ad.obs["log_ncounts"] = np.log(np.asarray(ad.X.sum(1)).ravel())
ad.obs["log_ngenes"] = np.log(np.asarray((ad.X > 0).sum(1)).ravel())
ad.obs = ad.obs[["donor", "time", "lane", "Phase", "celltype.l1", "celltype.l2", "celltype.l3",
                 "split", "log_ncounts", "log_ngenes"]]
for c in ["donor", "time", "lane", "Phase", "celltype.l1", "celltype.l2", "celltype.l3"]:
    ad.obs[c] = ad.obs[c].astype(str).astype("category")

print(ad)
print(ad.obs["split"].value_counts())
print("proteins kept:", len(keep), "dropped:", sorted(set(prot.columns) - set(keep)))
print("median genes/cell:", np.exp(ad.obs["log_ngenes"]).median(), "median counts:", np.exp(ad.obs["log_ncounts"]).median())
print(ad.obs["celltype.l2"].value_counts())
ad.write_h5ad("data/pbmc50k.h5ad")
