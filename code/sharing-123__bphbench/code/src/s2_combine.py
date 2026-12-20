"""Step 2: combine available series, subsample per library, normalise, add marker-gated silver labels.

Labels are derived ONLY from canonical marker expression (not from any embedding), so they are
independent of PCA/Harmony/Geneformer. Cells with ambiguous marker signal are labelled 'ambiguous'
and excluded from scoring.

Usage: python -m src.s2_combine [cells_per_library=500]
"""
import sys

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import anndata as ad

from .common import H5AD, MARKERS

SEED = 0
EPI_SUB = {
    "Basal": ["KRT5", "KRT15", "TP63", "KRT17"],
    "Luminal": ["KLK3", "KLK2", "ACPP", "MSMB", "NKX3-1", "AR", "TMPRSS2"],
    "ClubHillock": ["SCGB1A1", "PIGR", "LTF", "OLFM4", "KRT4", "KRT13", "SCGB3A1"],
}


def _argmax_label(scores: pd.DataFrame, min_top: float, min_margin: float) -> pd.Series:
    v = scores.values
    order = np.argsort(-v, axis=1)
    top, second = v[np.arange(len(v)), order[:, 0]], v[np.arange(len(v)), order[:, 1]]
    lab = np.array(scores.columns)[order[:, 0]].astype(object)
    lab[(top < min_top) | (top - second < min_margin)] = "ambiguous"
    return pd.Series(lab, index=scores.index)


def add_labels(a: ad.AnnData) -> None:
    sc_ = {}
    for k, genes in MARKERS.items():
        g = [x for x in genes if x in a.var_names]
        sc.tl.score_genes(a, g, score_name=f"sc_{k}", ctrl_size=50, random_state=SEED)
        sc_[k] = a.obs[f"sc_{k}"]
    a.obs["lineage"] = _argmax_label(pd.DataFrame(sc_), 0.25, 0.15)
    sub = {}
    for k, genes in EPI_SUB.items():
        g = [x for x in genes if x in a.var_names]
        sc.tl.score_genes(a, g, score_name=f"sc_{k}", ctrl_size=50, random_state=SEED)
        sub[k] = a.obs[f"sc_{k}"]
    epi = _argmax_label(pd.DataFrame(sub), 0.2, 0.1)
    a.obs["epi_subtype"] = np.where(a.obs.lineage == "Epithelial", epi, "NA")


def main(n_per_lib: int = 500) -> None:
    rng = np.random.default_rng(SEED)
    parts = []
    for f in sorted(H5AD.glob("GSE*.h5ad")):
        a = ad.read_h5ad(f)
        keep = []
        for _, idx in a.obs.groupby("library", observed=True).indices.items():
            keep.extend(rng.choice(idx, size=min(n_per_lib, len(idx)), replace=False))
        parts.append(a[np.sort(keep)].copy())
        print(f.name, "->", parts[-1].n_obs, "cells", flush=True)
    a = ad.concat(parts, join="outer", fill_value=0)
    a.X = sp.csr_matrix(a.X)
    a.obs_names_make_unique()
    sc.pp.filter_genes(a, min_cells=20)
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    add_labels(a)
    print(a.obs.groupby("study", observed=True).lineage.value_counts().unstack(fill_value=0))
    a.write_h5ad(H5AD / "combined.h5ad", compression="gzip")
    print("wrote combined", a.shape)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 500)
