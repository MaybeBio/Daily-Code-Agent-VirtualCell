"""Optional KPMP / CZ CELLxGENE human kidney pseudobulk loader.

Supports two paths:
1. Local `.h5ad` file downloaded directly from atlas.kpmp.org or CZ CELLxGENE Discover.
2. Live programmatic query via `cellxgene-census` (install optional extra `.[singlecell]`).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from cisprotect.prompts.cellgemma_prompt import normalize_pseudobulk


def pseudobulk_from_local_h5ad(
    h5ad_path: Path,
    output_json: Path,
    cell_type_col: str = "subclass.l1",
    disease_col: str = "disease",
    donor_col: str = "donor_id",
    target_cell_types: list[str] | None = None,
    min_cells_per_group: int = 30,
    max_donors_per_group: int = 5,
) -> list[dict[str, Any]]:
    """Pseudobulk a local KPMP/CELLxGENE `.h5ad` file into CellGemma-ready kidney profiles."""
    import anndata as ad  # type: ignore[import-not-found]
    import scipy.sparse as sp

    adata = ad.read_h5ad(str(h5ad_path), backed="r")
    obs = adata.obs.copy()

    # Resolve gene symbols
    if "feature_name" in adata.var.columns:
        genes = [str(g).upper() for g in adata.var["feature_name"].tolist()]
    else:
        genes = [str(g).upper() for g in adata.var_names.tolist()]

    # Filter to requested cell types if specified
    if target_cell_types and cell_type_col in obs.columns:
        lower_targets = {t.lower() for t in target_cell_types}
        mask = obs[cell_type_col].astype(str).str.lower().isin(lower_targets)
        obs = obs.loc[mask]

    profiles: list[dict[str, Any]] = []
    group_cols = [c for c in (cell_type_col, disease_col, donor_col) if c in obs.columns]
    if not group_cols:
        raise ValueError(f"None of {cell_type_col}, {disease_col}, {donor_col} found in adata.obs")

    per_ct_counts: dict[tuple[str, str], int] = {}
    for keys, grp in obs.groupby(group_cols, observed=True):
        if len(grp) < min_cells_per_group:
            continue
        if not isinstance(keys, tuple):
            keys = (keys,)
        key_map = dict(zip(group_cols, [str(k) for k in keys]))
        ct_disease = (key_map.get(cell_type_col, "unknown"), key_map.get(disease_col, "unknown"))
        if per_ct_counts.get(ct_disease, 0) >= max_donors_per_group:
            continue

        row_idx = adata.obs_names.get_indexer(grp.index)
        sub_x = adata.X[row_idx]
        if sp.issparse(sub_x):
            summed = np.asarray(sub_x.sum(axis=0)).ravel().astype(np.float32)
        else:
            summed = np.asarray(sub_x.sum(axis=0), dtype=np.float32).ravel()

        expr_log1p = normalize_pseudobulk(summed)
        per_ct_counts[ct_disease] = per_ct_counts.get(ct_disease, 0) + 1
        profiles.append(
            {
                "profile_id": f"kpmp_{ct_disease[0]}_{ct_disease[1]}_{key_map.get(donor_col, 'donor')}".replace(" ", "_"),
                "compartment": "kidney_pt" if "proximal" in ct_disease[0].lower() or ct_disease[0].upper() in {"PT", "APT"} else "kidney_bystander",
                "cell_type": ct_disease[0],
                "disease": ct_disease[1],
                "donor_id": key_map.get(donor_col, "unknown"),
                "n_cells": int(len(grp)),
                "genes": genes,
                "expression": expr_log1p.tolist(),
            }
        )

    output_json = Path(output_json)
    output_json.parent.mkdir(parents=True, exist_ok=True)
    with output_json.open("w", encoding="utf-8") as fh:
        json.dump(profiles, fh)
    return profiles
