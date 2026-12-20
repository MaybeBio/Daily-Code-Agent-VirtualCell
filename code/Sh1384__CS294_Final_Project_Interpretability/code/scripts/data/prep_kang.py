"""Kang et al. 2018 (GSE96583) IFN-beta stimulated vs control PBMCs -> data/processed/pbmc_diverse.h5ad
Source file: pertpy/scverse figshare copy https://ndownloader.figshare.com/files/34464122 (kang.h5ad)."""
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd
from scsteer.data import prep

ROOT = Path(__file__).resolve().parents[2]
a = ad.read_h5ad(ROOT / "data/raw/kang_2018/kang.h5ad")
print("raw", a.shape)
X = prep.to_int_csr(a.X)
obs = pd.DataFrame(index=a.obs_names.astype(str))
obs["condition"] = a.obs["label"].map({"ctrl": "control", "stim": "stimulated"}).astype(str).values
obs["condition_detail"] = a.obs["label"].map({"ctrl": "control (untreated, 6h)", "stim": "IFN-beta 6h"}).astype(str).values
obs["cell_type"] = a.obs["cell_type"].astype(str).values
obs["donor"] = a.obs["replicate"].astype(str).values
obs["orig_cluster"] = a.obs["seurat_clusters"].astype(str).values
b = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=a.var_names.astype(str)))
b.obs_names_make_unique()
prep.make_symbols_unique(b)
b = prep.qc_filter(b, min_genes=200, max_pct_mito=20.0, min_cells=3)
b.obs["split"] = prep.assign_donor_split(b.obs, seed=0)
b.obsm["X_umap_orig"] = a[b.obs_names].obsm["X_umap"] if a.obs_names.is_unique else None
if b.obsm["X_umap_orig"] is None: del b.obsm["X_umap_orig"]
b.uns["source"] = "Kang et al. 2018 Nat Biotechnol, GEO GSE96583; h5ad from https://ndownloader.figshare.com/files/34464122"
b = prep.finalize(b)
out = ROOT / "data/processed/pbmc_diverse.h5ad"
b.write_h5ad(out, compression="gzip")
prep.verify(out, pos="stimulated", neg="control", genes=["ISG15", "IFI6", "IFIT1", "MX1", "CXCL10"])
