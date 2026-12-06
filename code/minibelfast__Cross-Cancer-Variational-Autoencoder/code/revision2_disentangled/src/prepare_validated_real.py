"""Build a ZINB-valid real benchmark; exclude CRC samples lacking raw counts."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
OLD = BASE / "revision1_final" / "real50k"
OUT = BASE / "revision2_disentangled" / "real"
SOURCE = BASE / "results_new_cross_cancer_ccvae" / "integrated_adata_annotated_ccvae.h5ad"
REFERENCE_COLUMNS = ["Reference_CellType", "Reference_BestZ", "Reference_Margin",
                     "Reference_HighConfidence", "Reference_CyclingState"]


def noninteger_count(matrix):
    data = matrix.data if hasattr(matrix, "data") else np.asarray(matrix).ravel()
    return int(np.count_nonzero(np.abs(data - np.round(data)) > 1e-5))


def main():
    out = OUT / "validation"
    out.mkdir(parents=True, exist_ok=True)
    old = ad.read_h5ad(OLD / "validation" / "validation_50k.h5ad", backed="r")
    keep = old.obs["Cancer_Type"].astype(str) != "CRC"
    ids = old.obs_names[keep]
    excluded = old.obs.loc[~keep, "Batch"].value_counts().to_dict()
    excluded = {k: int(v) for k, v in excluded.items() if v > 0}
    source = ad.read_h5ad(SOURCE, backed="r")
    missing = ids.difference(source.obs_names)
    if len(missing):
        raise ValueError(f"Missing source cells: {len(missing)}")
    positions = source.obs_names.get_indexer(ids)
    a = source[positions].to_memory()
    for col in REFERENCE_COLUMNS:
        a.obs[col] = old.obs.loc[ids, col].values
    if noninteger_count(a.layers["counts"]):
        raise ValueError("Non-CRC source counts are not integer-valued")
    a.X = a.layers["counts"].copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="cell_ranger", layer="counts")
    a = a[:, a.var["highly_variable"]].copy()
    a.obs_names_make_unique()
    path = out / "validation_zinb_valid.h5ad"
    a.write_h5ad(path, compression="gzip")
    a.obs.to_csv(out / "evaluation_meta.csv")
    discovery = ad.read_h5ad(OLD / "discovery" / "discovery_50k.h5ad", backed="r")
    discovery_bad = noninteger_count(discovery.layers["counts"][:])
    summary = {
        "validation_cells": int(a.n_obs), "validation_genes": int(a.n_vars),
        "validation_samples": int(a.obs["Batch"].nunique()),
        "validation_cancers": a.obs["Cancer_Type"].value_counts().to_dict(),
        "excluded_crc_samples": excluded,
        "exclusion_reason": "GEO provides only continuous after_QC matrices; raw UMI counts are unavailable",
        "validation_noninteger_counts": noninteger_count(a.layers["counts"]),
        "discovery_noninteger_counts": discovery_bad,
        "hvg_overlap_with_previous_validation": int(len(set(a.var_names) & set(old.var_names))),
        "source": str(SOURCE), "output": str(path),
        "discovery_input": str(OLD / "discovery" / "discovery_50k.h5ad"),
    }
    if discovery_bad:
        raise ValueError("Discovery counts failed integer validation")
    (OUT / "count_integrity.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
