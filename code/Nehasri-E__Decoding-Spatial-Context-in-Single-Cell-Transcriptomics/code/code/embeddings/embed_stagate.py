"""
STAGATE (STAGATE_pyG) embedding extraction with default settings, run per section.
Inputs:  .h5ad files with obsm['spatial'] and obs['section'] in DATA_DIR.
Outputs: STAGATE_<dataset>.npy and STAGATE_<dataset>_obs.npy in OUT_DIR.
"""

import gc
import os
import sys
import time
import types

# Shim unused torch_sparse import in STAGATE_pyG/gat_conv.py when using Tensor edge_index
if "torch_sparse" not in sys.modules:
    _ts = types.ModuleType("torch_sparse")
    _ts.SparseTensor = type("SparseTensor", (), {})
    _ts.set_diag = lambda *a, **kw: None
    sys.modules["torch_sparse"] = _ts

sys.path.insert(0, "/content/STAGATE_pyG")

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import scanpy as sc  # noqa: E402
import STAGATE_pyG as STAGATE  # noqa: E402
import torch  # noqa: E402

DATA_DIR = os.environ.get("DATA_DIR", "/content/drive/MyDrive/geneformer_project/data")
OUT_DIR = os.environ.get("OUT_DIR", "/content/drive/MyDrive/geneformer_project/outputs")
os.makedirs(OUT_DIR, exist_ok=True)
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

DATASETS = [
    ("CosMx_Lung9Rep1", f"{DATA_DIR}/CosMx_Lung9Rep1_counts.h5ad"),
    ("Xenium_BreastCancer_Rep1", f"{DATA_DIR}/Xenium_BreastCancer_Rep1_counts.h5ad"),
    ("merfish_Zhuang-ABCA-4", f"{DATA_DIR}/merfish_Zhuang-ABCA-4.h5ad"),
]

for name, path in DATASETS:
    t0 = time.time()
    adata_full = ad.read_h5ad(path)
    embs_list, obs_list = [], []

    for sec in adata_full.obs["section"].unique():
        ad_sec = adata_full[adata_full.obs["section"] == sec].copy()
        ad_sec.var_names_make_unique()

        sc.pp.highly_variable_genes(ad_sec, flavor="seurat_v3", n_top_genes=min(3000, ad_sec.n_vars))
        sc.pp.normalize_total(ad_sec, target_sum=1e4)
        sc.pp.log1p(ad_sec)

        STAGATE.Cal_Spatial_Net(ad_sec, k_cutoff=6, model="KNN")
        ad_sec = STAGATE.train_STAGATE(ad_sec, device=device)

        embs_list.append(ad_sec.obsm["STAGATE"].astype(np.float32))
        obs_list.append(ad_sec.obs_names.to_numpy(dtype=str))

        del ad_sec
        torch.cuda.empty_cache()
        gc.collect()

    emb_mat = np.vstack(embs_list)
    obs_ids = np.concatenate(obs_list)
    assert len(obs_ids) == len(emb_mat) and np.isfinite(emb_mat).all()

    np.save(f"{OUT_DIR}/STAGATE_{name}.npy", emb_mat)
    np.save(f"{OUT_DIR}/STAGATE_{name}_obs.npy", obs_ids)
    print(f"Saved STAGATE_{name}: emb={emb_mat.shape}, time={time.time() - t0:.1f}s")