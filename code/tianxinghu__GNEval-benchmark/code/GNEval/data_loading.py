"""Raw-count loading for the control-cell co-expression pipelines."""
import os
import re
import glob

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from scipy.sparse import issparse, csr_matrix

from .paths import DATA_DIR, ensure_sceptre_on_path

ensure_sceptre_on_path()
import adapters   # sceptre_de/adapters.py (REGISTRY, NON_TARGETING)


_AD_LAU_DIR = os.path.join(DATA_DIR, "AD_Lau", "GSM477")
_COVID_WILK_H5AD = os.path.join(
    DATA_DIR, "covid_wilk",
    "Single_cell_atlas_of_peripheral_immune_response_to_SARS_CoV_2_infection.h5ad")


def load_ad_lau(controls_only=True):
    """Lau et al. AD snRNA-seq (GSE157827)."""
    bc_paths = sorted(glob.glob(os.path.join(_AD_LAU_DIR, "*_barcodes.tsv.gz")))
    blocks = []
    for bc in bc_paths:
        tag = re.search(r"GSM\d+_([A-Za-z0-9]+)_barcodes", os.path.basename(bc)).group(1)
        if controls_only and not tag.startswith("NC"):
            continue
        prefix = bc[: -len("barcodes.tsv.gz")]
        m = sc.read_mtx(prefix + "matrix.mtx.gz").T          # cells x genes
        feats = pd.read_csv(prefix + "features.tsv.gz", sep="\t", header=None)
        m.var_names = feats[1].astype(str).to_numpy()        # gene symbols
        m.var_names_make_unique()
        bcs = pd.read_csv(bc, header=None)[0].astype(str)
        m.obs_names = [f"{tag}:{b}" for b in bcs]
        blocks.append(m)
        print(f"    {tag}: {m.n_obs} cells")
    if not blocks:
        raise ValueError("AD_Lau: no samples matched (controls_only=%s)" % controls_only)
    return ad.concat(blocks, join="inner")


def load_covid_wilk(controls_only=True):
    """Wilk et al. SARS-CoV-2 PBMC atlas (raw UMI counts)."""
    a = ad.read_h5ad(_COVID_WILK_H5AD)
    adata = ad.AnnData(X=a.layers["matrix"], obs=a.obs.copy(),
                       var=pd.DataFrame(index=a.var_names.astype(str)))
    if controls_only:
        adata = adata[adata.obs["Status"] == "Healthy"].copy()
    return adata


CONDITION_LOADERS = {
    "AD_Lau": load_ad_lau,
    "covid_wilk": load_covid_wilk,
}


def control_cell_mask(ao):
    """True for control cells carrying only non-targeting guides (and >=1 guide)."""
    grna_target = np.asarray(ao.grna_target)
    is_targeting = grna_target != adapters.NON_TARGETING
    gc_ = ao.grna_counts
    if not issparse(gc_):
        gc_ = csr_matrix(gc_)
    gc_ = (gc_ > 0).astype(np.int8)
    total_guides = np.asarray(gc_.sum(axis=1)).ravel()
    if is_targeting.any():
        targeting_load = np.asarray(gc_[:, is_targeting].sum(axis=1)).ravel()
    else:
        targeting_load = np.zeros_like(total_guides)
    return (total_guides > 0) & (targeting_load == 0)


def load_counts_adata(dataset: str, controls_only: bool = True):
    """Full-transcriptome raw UMI counts (cells x genes) AnnData for `dataset`."""
    if dataset in CONDITION_LOADERS:
        adata = CONDITION_LOADERS[dataset](controls_only=controls_only)
        if not issparse(adata.X):
            adata.X = csr_matrix(adata.X)
        adata.X = adata.X.astype(np.float32)
        adata.var_names = pd.Index(adata.var_names).astype(str)
        adata.var["gene_name"] = adata.var_names
        print(f"  control-only={controls_only}: {adata.n_obs} cells x {adata.n_vars} genes")
        return adata

    ao = adapters.REGISTRY[dataset]()
    counts = ao.response_counts
    if not issparse(counts):
        counts = csr_matrix(counts)
    cell_ids = np.asarray(ao.cell_ids, dtype=str)
    if controls_only:
        mask = control_cell_mask(ao)
        n_ctrl, n_tot = int(mask.sum()), len(mask)
        print(f"  control cells: {n_ctrl}/{n_tot} ({100 * n_ctrl / n_tot:.1f}%) "
              f"carry only non-targeting guides")
        if n_ctrl == 0:
            raise ValueError(f"{dataset}: no control (non-targeting-only) cells found")
        counts = counts[mask]
        cell_ids = cell_ids[mask]
    adata = ad.AnnData(X=counts.astype(np.float32))
    adata.var_names = pd.Index(ao.gene_symbols).astype(str)
    adata.obs_names = pd.Index(cell_ids).astype(str)
    adata.var["gene_name"] = adata.var_names
    return adata
