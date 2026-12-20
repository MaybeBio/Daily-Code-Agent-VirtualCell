"""A3: pseudobulk raw counts by cell-type group x sample.

Writes
  ref/celltype_groups.csv         fine label -> one of 12 groups
  data/pseudobulk_logcpm.parquet  rows = group|sample, cols = Ensembl IDs, ln(CPM + 1)
  data/pseudobulk_meta.csv
  data/pct_expressing.parquet     rows = group, cols = Ensembl IDs (all cells of that group)
"""
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

PATH = "data/IBDverse_TI_atlas_300k_cells.h5ad"
MIN_CELLS = 10
COLS = {
    "donor": "individual_id",
    "sample": "sanger_sample_id",
    "state": "condition",
    "label": "label",
    "category": "category",
    "ensembl": "gene_ids",  # in adata.var
}
STATE_ORDER = {"Healthy": 0, "CD_uninflamed": 1, "CD_inflamed": 2}
FOCUS_LABELS = {
    "fibroblast": ["Fibroblasts"],
    "macrophage": ["Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+",
                   "Macrophages CCL3/4+ CXCL9/10+"],
    "monocyte": ["Monocytes S100A8/9+", "Monocytes SOD2+"],
}
# Everything outside the focus types: split these out of their category, else use the category.
OTHER_LABELS = {
    "other_myeloid": ["cDC1", "pDCs/cDC2", "Mast cells"],
    "pericyte": ["Pericyte cells"],
    "endothelial": ["Endothelial cells"],
}
CATEGORY_GROUPS = {"T cell": "t_cell", "B cell": "b_cell", "Plasma B cell": "plasma_cell",
                   "Enterocyte": "enterocyte", "Secretory": "secretory", "Stem cell": "stem_cell"}


def assign_groups(obs: pd.DataFrame) -> pd.Series:
    by_label = {lab: g for g, labs in {**FOCUS_LABELS, **OTHER_LABELS}.items() for lab in labs}
    label = obs[COLS["label"]].astype(str)
    group = label.map(by_label).fillna(obs[COLS["category"]].astype(str).map(CATEGORY_GROUPS))
    assert group.notna().all(), f"unmapped labels: {sorted(label[group.isna()].unique())}"
    assert group.nunique() == 12, f"expected 12 groups, got {sorted(group.unique())}"
    return group


def main() -> None:
    adata = ad.read_h5ad(PATH)
    obs = adata.obs.copy()
    obs["group"] = assign_groups(obs)
    genes = adata.var[COLS["ensembl"]].astype(str).values
    (obs.groupby(["group", COLS["category"], COLS["label"]], observed=True).size()
        .rename("n_cells").reset_index()
        .to_csv("ref/celltype_groups.csv", index=False))

    X = adata.X.tocsr()
    key = obs["group"] + "|" + obs[COLS["sample"]].astype(str)
    codes, ids = pd.factorize(key, sort=True)
    member = sparse.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))),
                               shape=(len(ids), len(codes)))
    counts = (member @ X.astype(np.float64)).toarray()
    assert np.isclose(counts.sum(), X.sum(dtype=np.float64)), "counts lost in aggregation"

    first = obs.assign(pb_id=key).groupby("pb_id").first()
    meta = pd.DataFrame({
        "pb_id": ids,
        "cell_type": first.loc[ids, "group"].values,
        "sample": first.loc[ids, COLS["sample"]].astype(str).values,
        "donor": first.loc[ids, COLS["donor"]].astype(str).values,
        "condition": first.loc[ids, COLS["state"]].astype(str).values,
        "n_cells": np.bincount(codes),
        "total_counts": counts.sum(axis=1),
    })
    meta["state"] = meta["condition"].map(STATE_ORDER)
    keep = (meta.n_cells >= MIN_CELLS).values
    meta, counts = meta[keep].reset_index(drop=True), counts[keep]
    logcpm = np.log1p(counts / meta.total_counts.values[:, None] * 1e6).astype(np.float32)
    pd.DataFrame(logcpm, index=meta.pb_id, columns=genes).to_parquet("data/pseudobulk_logcpm.parquet")
    meta.to_csv("data/pseudobulk_meta.csv", index=False)

    binary = X.copy()
    binary.data = (binary.data > 0).astype(np.float64)
    pct = {g: np.asarray(binary[(obs.group == g).values].mean(axis=0)).ravel()
           for g in sorted(obs.group.unique())}
    pd.DataFrame(pct, index=genes).T.to_parquet("data/pct_expressing.parquet")

    print(f"{len(ids)} group x sample pseudobulks, {len(meta)} kept (>= {MIN_CELLS} cells)")
    print(pd.crosstab(meta.cell_type, meta.condition)[list(STATE_ORDER)].to_string())


if __name__ == "__main__":
    main()
