"""Prepare leakage-resistant real-data benchmarks from the two existing atlases.

Reference labels are derived only from raw log-normalized expression and pre-specified
marker sets, not from any integration embedding. The same stratified cells and HVGs
are supplied to every integration method.
"""
import os
import sys
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

warnings.filterwarnings("ignore")
BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
OUT = BASE / "revision1_final"
SOURCES = {
    "validation": BASE / "results_new_cross_cancer_ccvae/integrated_adata_annotated_ccvae.h5ad",
    "discovery": BASE / "results_real_cross_cancer/integrated_adata_annotated.h5ad",
}
N_SUBSET = 50_000
N_HVG = 2_000
SEED = 0

MARKERS = {
    "T cells": ["CD3D", "CD3E", "TRAC", "TRBC1", "IL7R"],
    "B cells": ["MS4A1", "CD79A", "CD79B", "BANK1", "CD19", "CD22", "CD37"],
    "Plasma cells": ["JCHAIN", "MZB1", "DERL3", "XBP1", "SDC1"],
    "Myeloid": ["LYZ", "CD68", "CD14", "C1QA", "C1QB", "FCER1G", "TYROBP"],
    "Fibroblasts": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"],
    "Endothelial": ["PECAM1", "VWF", "KDR", "CLDN5", "RGS5"],
    "Cycling cells": ["MKI67", "TOP2A", "STMN1", "CENPF", "UBE2C"],
    "Mast cells": ["TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2"],
    "Erythrocytes": ["HBA1", "HBA2", "HBB", "HBD", "ALAS2"],
    "Oligodendrocytes": ["PLP1", "PTGDS", "MBP", "MOG", "MAG"],
    "Dendritic cells": ["LAMP3", "CCR7", "CLEC9A", "FCER1A", "CD1C"],
    "Plasmacytoid DCs": ["IL3RA", "CLEC4C", "LILRA4", "TCF4", "IRF7"],
}
EPITHELIAL = ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT17", "MUC1"]
GLIAL_TUMOR = ["GFAP", "S100B", "EGFR", "PTPRZ1", "SOX4", "OLIG2"]
CANCER_MAP = {"Colon": "CRC", "Bladder": "BLCA", "Breast": "BRCA"}
EVALUATION_LABELS = [
    "T cells", "B cells", "Plasma cells", "Myeloid", "Fibroblasts",
    "Endothelial", "Tumor",
]
ORIGINAL_MAP = {
    "Macrophages": "Myeloid", "Myeloid": "Myeloid", "T cells": "T cells",
    "B cells": "B cells", "Plasma cells": "Plasma cells",
    "Fibroblasts": "Fibroblasts", "Endothelial": "Endothelial",
    "Cycling cells": "Cycling cells", "Mast cells": "Mast cells",
    "Erythrocytes": "Erythrocytes", "Oligodendrocytes": "Oligodendrocytes",
    "Dendritic cells": "Dendritic cells", "Plasmacytoid DCs": "Plasmacytoid DCs",
    "Epithelial/Cancer": "Tumor",
}


def module_scores(adata):
    """Expression-only marker scores, including cancer-appropriate tumor markers."""
    score_frames = []
    for label, genes in MARKERS.items():
        valid = [g for g in genes if g in adata.var_names]
        if len(valid) < 2:
            print(f"Skipping unsupported reference module {label}: {valid}", flush=True)
            continue
        sc.tl.score_genes(adata, valid, score_name=f"ref_{label}", ctrl_size=50,
                          random_state=SEED, copy=False)
        score_frames.append(adata.obs[f"ref_{label}"].rename(label))

    cancer = adata.obs["Cancer_Type"].astype(str)
    tumor_score = pd.Series(np.nan, index=adata.obs_names, dtype=float)
    for ct in cancer.unique():
        mask = (cancer == ct).values
        genes = GLIAL_TUMOR if ct == "GBM" else EPITHELIAL
        valid = [g for g in genes if g in adata.var_names]
        if len(valid) < 2:
            raise ValueError(f"Too few tumor markers for {ct}: {valid}")
        tmp = adata[mask].copy()
        sc.tl.score_genes(tmp, valid, score_name="tumor_score", ctrl_size=50,
                          random_state=SEED, copy=False)
        tumor_score.loc[tmp.obs_names] = tmp.obs["tumor_score"].values
        del tmp
    score_frames.append(tumor_score.rename("Tumor"))
    scores = pd.concat(score_frames, axis=1)
    return scores


def assign_reference(scores):
    """Assign lineage independently of embeddings; treat cycling as a state, not a lineage."""
    z = (scores - scores.mean(axis=0)) / scores.std(axis=0).replace(0, np.nan)
    z = z.fillna(0.0)
    ordered = np.sort(z.values, axis=1)
    best_all = z.columns[np.argmax(z.values, axis=1)]
    margin_all = ordered[:, -1] - ordered[:, -2]

    lineage_columns = [c for c in EVALUATION_LABELS if c in z.columns]
    lineage = z[lineage_columns]
    lineage_sorted = np.sort(lineage.values, axis=1)
    best_lineage = lineage.columns[np.argmax(lineage.values, axis=1)]
    lineage_margin = lineage_sorted[:, -1] - lineage_sorted[:, -2]
    cycling = best_all == "Cycling cells"
    labels = pd.Series(best_all, index=scores.index, name="Reference_CellType")
    labels.loc[cycling] = best_lineage[cycling]
    best = np.where(cycling, lineage_sorted[:, -1], ordered[:, -1])
    margin = np.where(cycling, lineage_margin, margin_all)
    # Rare DC/pDC and other difficult compartments are excluded. Cycling cells are
    # assigned by their underlying lineage scores rather than treated as a cell type.
    high_conf = (best > 0) & (margin >= 0.20) & np.isin(labels, lineage_columns)
    labels.loc[~high_conf] = "Ambiguous"
    diagnostics = pd.DataFrame({
        "Reference_CellType": labels,
        "Reference_BestZ": best,
        "Reference_Margin": margin,
        "Reference_HighConfidence": high_conf,
        "Reference_CyclingState": cycling,
    }, index=scores.index)
    return diagnostics, z


def stratified_sample(meta, n, seed, min_per_batch=50):
    """Proportional allocation with a minimum batch size for integration stability."""
    rng = np.random.default_rng(seed)
    strata = meta[["Cancer_Type", "Reference_CellType", "Batch"]].astype(str).agg("|".join, axis=1)
    groups = []
    for key, idx in strata.groupby(strata).groups.items():
        groups.append((key, np.asarray(idx)))
    total = sum(len(idx) for _, idx in groups)
    quotas = {key: max(1, int(np.floor(len(idx) / total * n))) for key, idx in groups}
    # Reduce quotas until the total fits, then distribute remaining slots by capacity.
    while sum(quotas.values()) > n:
        candidates = [k for k in quotas if quotas[k] > 1]
        if not candidates:
            break
        k = max(candidates, key=lambda x: quotas[x])
        quotas[k] -= 1
    while sum(quotas.values()) < n:
        candidates = [k for k, idx in groups if quotas[k] < len(idx)]
        if not candidates:
            break
        k = max(candidates, key=lambda x: len(dict(groups)[x]) - quotas[x])
        quotas[k] += 1
    picked = []
    for key, idx in groups:
        q = min(quotas[key], len(idx))
        picked.extend(rng.choice(idx, size=q, replace=False).tolist())
    picked = set(picked)
    batches = meta["Batch"].astype(str)
    counts = batches.loc[list(picked)].value_counts()
    # Add cells to small batches before trimming overrepresented batches. This is
    # required for methods such as Seurat RPCA that build within-batch neighbor graphs.
    for batch in batches.unique():
        deficit = min_per_batch - int(counts.get(batch, 0))
        if deficit <= 0:
            continue
        candidates = batches.index[(batches == batch) & ~batches.index.isin(picked)].to_numpy()
        add = min(deficit, len(candidates))
        if add:
            picked.update(rng.choice(candidates, size=add, replace=False).tolist())
        counts = batches.loc[list(picked)].value_counts()
    while len(picked) > n:
        counts = batches.loc[list(picked)].value_counts()
        eligible = counts[counts > min_per_batch]
        if eligible.empty:
            break
        batch = eligible.idxmax()
        candidates = np.asarray([i for i in picked if batches.loc[i] == batch])
        picked.remove(rng.choice(candidates))
    if len(picked) < n:
        candidates = batches.index[~batches.index.isin(picked)].to_numpy()
        if candidates.size:
            picked.update(rng.choice(candidates, size=min(n - len(picked), len(candidates)),
                                     replace=False).tolist())
    if len(picked) != n:
        raise ValueError(f"Could not allocate {n} cells with batch constraints: {len(picked)}")
    return meta.loc[list(picked)].index.to_numpy()


def export_seurat(adata, path):
    path.mkdir(parents=True, exist_ok=True)
    from scipy.io import mmwrite
    counts = adata.layers["counts"]
    counts = counts.tocsr() if sp.issparse(counts) else sp.csr_matrix(counts)
    mmwrite(path / "matrix.mtx", counts.T)
    (path / "features.tsv").write_text("\n".join(adata.var_names) + "\n")
    (path / "barcodes.tsv").write_text("\n".join(adata.obs_names) + "\n")
    adata.obs[["Batch", "Cancer_Type", "Reference_CellType", "CellType_Broad"]].to_csv(path / "meta.csv")


def main(cohort):
    cohort_out = OUT / "real50k" / cohort
    cohort_out.mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(SOURCES[cohort])
    adata.obs["Cancer_Type"] = adata.obs["Cancer_Type"].astype(str).replace(CANCER_MAP)
    adata.obs["Batch"] = adata.obs["Batch"].astype(str)
    adata.obs["CellType_Broad"] = adata.obs["CellType_Broad"].astype(str)
    if "counts" not in adata.layers:
        raise ValueError("Raw counts layer is required")
    # Source X is log-normalized; use it exclusively for reference annotation.
    scores = module_scores(adata)
    diagnostics, zscores = assign_reference(scores)
    adata.obs = pd.concat([adata.obs, diagnostics], axis=1)
    scores.to_csv(cohort_out / "reference_module_scores.csv")
    zscores.to_csv(cohort_out / "reference_module_zscores.csv")

    mapped_original = adata.obs["CellType_Broad"].map(ORIGINAL_MAP)
    available_labels = [x for x in EVALUATION_LABELS if x in scores.columns]
    comparable = (mapped_original.isin(available_labels)
                  & (adata.obs["Reference_CellType"] != "Ambiguous"))
    agreement = float((mapped_original[comparable] == adata.obs.loc[comparable, "Reference_CellType"]).mean())
    confusion = pd.crosstab(mapped_original[comparable], adata.obs.loc[comparable, "Reference_CellType"])
    confusion.to_csv(cohort_out / "reference_vs_curated_confusion.csv")

    high = adata.obs["Reference_CellType"] != "Ambiguous"
    subset_ids = stratified_sample(adata.obs.loc[high], min(N_SUBSET, int(high.sum())), SEED)
    sub = adata[subset_ids].copy()
    sub.X = sub.layers["counts"].copy()
    sc.pp.normalize_total(sub, target_sum=1e4)
    sc.pp.log1p(sub)
    sc.pp.highly_variable_genes(sub, n_top_genes=N_HVG, flavor="cell_ranger", layer="counts")
    sub = sub[:, sub.var["highly_variable"]].copy()
    sub.obs_names_make_unique()
    sub.write_h5ad(cohort_out / f"{cohort}_50k.h5ad", compression="gzip")
    sub.obs.to_csv(cohort_out / "evaluation_meta.csv")
    export_seurat(sub, cohort_out / "seurat_input")

    summary = {
        "cohort": cohort,
        "source_cells": int(adata.n_obs),
        "high_confidence_cells": int(high.sum()),
        "high_confidence_fraction": float(high.mean()),
        "curated_marker_agreement": agreement,
        "subset_cells": int(sub.n_obs),
        "subset_genes": int(sub.n_vars),
        "samples": int(sub.obs["Batch"].nunique()),
        "min_cells_per_batch": int(sub.obs["Batch"].value_counts().min()),
        "max_cells_per_batch": int(sub.obs["Batch"].value_counts().max()),
        "cancer_types": sub.obs["Cancer_Type"].value_counts().to_dict(),
        "reference_labels": sub.obs["Reference_CellType"].value_counts().to_dict(),
        "seed": SEED,
        "margin_threshold": 0.20,
        "evaluation_labels": available_labels,
        "source_path": str(SOURCES[cohort]),
    }
    (cohort_out / "prepare_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2), flush=True)
    del adata, sub


if __name__ == "__main__":
    for name in sys.argv[1:] or ["validation", "discovery"]:
        main(name)
