"""Marker-based reference labels for datasets without author labels.

These labels are made by this project, not by the authors of the data. Cells
are clustered and every cluster gets the coarse class whose marker genes it
expresses most. Clusters with no clear winner stay unlabelled and are left
out of scoring. scanpy is imported inside the functions so the rest of the
package works without it (install the ``annotate`` extra to use this).

The same six coarse classes as the rest of the benchmark are used, so a
"correct" answer here only means the right broad lineage.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import labels

UNASSIGNED = "unassigned"
NOT_SCORED = "not scored"  # red blood cells and platelets: outside the six classes

# Each class has one or more signatures; the class score of a cluster is its
# best signature. Genes are standard lineage markers.
SIGNATURES: dict[str, dict[str, list[str]]] = {
    labels.T_NK: {
        "T cell": ["CD3D", "CD3E", "CD2", "TRAC"],
        "NK cell": ["NKG7", "GNLY", "KLRD1", "KLRF1"],
    },
    labels.B_CELL: {
        "B cell": ["CD79A", "MS4A1", "CD79B", "CD19"],
        "plasma cell": ["MZB1", "JCHAIN", "SDC1", "DERL3"],
    },
    labels.MYELOID: {
        "monocyte/macrophage": ["LYZ", "CD68", "CD14", "CSF1R", "C1QA"],
        "neutrophil": ["S100A8", "S100A9", "FCGR3B", "CSF3R"],
        "dendritic cell": ["CLEC10A", "CD1C", "CLEC9A", "LILRA4"],
        "mast cell": ["TPSAB1", "CPA3", "KIT"],
    },
    labels.STROMAL: {
        "fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
        "mural cell": ["ACTA2", "RGS5", "TAGLN", "MYH11"],
    },
    labels.ENDOTHELIAL: {"endothelial cell": ["PECAM1", "VWF", "CDH5", "CLDN5"]},
    labels.EPITHELIAL: {"epithelial cell": ["EPCAM", "KRT8", "KRT18", "KRT19"]},
    NOT_SCORED: {
        "red blood cell": ["HBB", "HBA1", "HBA2"],
        "platelet": ["PPBP", "PF4", "GP9"],
    },
}


def quality_filter(adata, min_genes: int = 200, max_mito_fraction: float = 0.2):
    """Drop cells with few detected genes or a high mitochondrial share."""
    counts = adata.X
    genes_per_cell = np.asarray((counts > 0).sum(axis=1)).ravel()
    total = np.asarray(counts.sum(axis=1)).ravel()
    is_mito = adata.var["symbol"].astype(str).str.upper().str.startswith("MT-").to_numpy()
    mito = np.asarray(counts[:, is_mito].sum(axis=1)).ravel()
    fraction = np.divide(mito, total, out=np.zeros_like(mito, dtype=float), where=total > 0)
    keep = (genes_per_cell >= min_genes) & (fraction <= max_mito_fraction)
    return adata[keep].copy()


def cluster_scores(adata, resolution: float = 1.0, seed: int = 0) -> tuple[pd.Series, pd.DataFrame]:
    """Cluster the cells and score every cluster against every signature.

    Returns (cluster of each cell, table with one row per cluster and one
    column per signature holding the mean log-normalised expression of the
    signature genes, minus that signature's mean over all cells).
    """
    import scanpy as sc

    work = adata.copy()
    work.var_names = pd.Index(work.var["symbol"].astype(str))
    work.var_names_make_unique()
    sc.pp.normalize_total(work, target_sum=1e4)
    sc.pp.log1p(work)
    sc.pp.highly_variable_genes(work, n_top_genes=2000)
    sc.pp.pca(work, n_comps=30, mask_var="highly_variable", random_state=seed)
    sc.pp.neighbors(work, n_neighbors=15, random_state=seed)
    sc.tl.leiden(work, resolution=resolution, random_state=seed, flavor="igraph", n_iterations=2)
    clusters = work.obs["leiden"].astype(str)

    columns = {}
    for signatures in SIGNATURES.values():
        for name, genes in signatures.items():
            present = [gene for gene in genes if gene in work.var_names]
            if not present:
                columns[name] = np.zeros(work.n_obs)
                continue
            values = np.asarray(work[:, present].X.mean(axis=1)).ravel()
            columns[name] = values - values.mean()
    per_cell = pd.DataFrame(columns, index=work.obs_names)
    table = per_cell.groupby(clusters.to_numpy()).mean()
    table.insert(0, "cells", clusters.value_counts().reindex(table.index))
    return clusters, table


def assign_clusters(table: pd.DataFrame, min_score: float = 0.3, min_margin: float = 0.3) -> pd.DataFrame:
    """Give every cluster a class, or UNASSIGNED when no class clearly wins.

    A class wins when its best signature scores at least ``min_score`` and
    beats the best signature of every other class by ``min_margin``.
    """
    rows = []
    for cluster, row in table.iterrows():
        class_scores = {
            klass: max(row[name] for name in signatures)
            for klass, signatures in SIGNATURES.items()
        }
        ranked = sorted(class_scores.items(), key=lambda item: item[1], reverse=True)
        (best, best_score), (_, second_score) = ranked[0], ranked[1]
        clear = best_score >= min_score and best_score - second_score >= min_margin
        best_signature = max(SIGNATURES[best], key=lambda name: row[name])
        rows.append(
            {
                "cluster": cluster,
                "cells": int(row["cells"]),
                "label": best if clear else UNASSIGNED,
                "best_signature": best_signature,
                "best_score": round(float(best_score), 3),
                "margin": round(float(best_score - second_score), 3),
            }
        )
    return pd.DataFrame(rows).set_index("cluster")


def add_reference_labels(adata, resolution: float = 1.0, seed: int = 0):
    """Filter, cluster and label. Returns (labelled AnnData, cluster table).

    ``obs["cell_type"]`` holds the coarse class, UNASSIGNED or NOT_SCORED.
    """
    filtered = quality_filter(adata)
    clusters, table = cluster_scores(filtered, resolution=resolution, seed=seed)
    assigned = assign_clusters(table)
    filtered.obs["cluster"] = clusters.to_numpy()
    filtered.obs["cell_type"] = clusters.map(assigned["label"]).to_numpy()
    filtered.obs["label_source"] = "marker-based reference (this project)"
    return filtered, assigned.join(table.drop(columns="cells"))
