
import json
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


# Tool 1: Dataset inspection
def inspect_data(adata):

    result = {
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "matrix_type": type(adata.X).__name__,
        "obs_columns": list(adata.obs.columns),
        "var_columns": list(adata.var.columns),
        "has_pca": "X_pca" in adata.obsm,
        "has_umap": "X_umap" in adata.obsm,
        "has_clusters": "leiden" in adata.obs,
        "has_counts_layer": "counts" in adata.layers
    }

    return adata, result


# Tool 2: Quality control
def quality_control(
    adata,
    min_genes=200,
    max_genes=2500,
    max_mt=5.0,
    min_cells=3
):
    if not 0 <= min_genes < max_genes:
        raise ValueError("Invalid gene thresholds.")

    if not 0 <= max_mt <= 100 or min_cells < 1:
        raise ValueError("Invalid QC parameters.")

    if "log1p" in adata.uns:
        raise ValueError("QC requires raw counts.")

    values = (
        adata.X.data
        if sparse.issparse(adata.X)
        else np.asarray(adata.X)
    )

    if (
        not np.isfinite(values).all()
        or np.any(values < 0)
        or not np.allclose(values, np.round(values))
    ):
        raise ValueError("Expected a raw count matrix.")

    adata = adata.copy()

    cells_before = adata.n_obs
    genes_before = adata.n_vars

    adata.var["mt"] = (
        adata.var_names.str.upper().str.startswith("MT-")
    )

    if not adata.var["mt"].any():
        raise ValueError("No mitochondrial genes identified.")

    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        inplace=True
    )

    mask = (
        (adata.obs["n_genes_by_counts"] >= min_genes)
        & (adata.obs["n_genes_by_counts"] < max_genes)
        & (adata.obs["pct_counts_mt"] < max_mt)
    )

    adata = adata[mask].copy()

    if adata.n_obs == 0:
        raise ValueError("QC removed all cells.")

    sc.pp.filter_genes(adata, min_cells=min_cells)

    if adata.n_vars == 0:
        raise ValueError("QC removed all genes.")

    result = {
        "cells_before": int(cells_before),
        "cells_after": int(adata.n_obs),
        "genes_before": int(genes_before),
        "genes_after": int(adata.n_vars),
        "retention_rate": float(adata.n_obs / cells_before),
        "parameters": {
            "min_genes": min_genes,
            "max_genes": max_genes,
            "max_mt": max_mt,
            "min_cells": min_cells
        }
    }

    return adata, result


# Tool 3: Normalization, HVG and PCA
def preprocess(
    adata,
    target_sum=10000,
    n_top_genes=2000,
    n_pcs=30
):
    if "pct_counts_mt" not in adata.obs:
        raise ValueError("Run quality control first.")

    if "log1p" in adata.uns or "counts" in adata.layers:
        raise ValueError("Data has already been preprocessed.")

    if target_sum <= 0 or n_top_genes < 1 or n_pcs < 1:
        raise ValueError("Invalid preprocessing parameters.")

    adata = adata.copy()

    adata.layers["counts"] = adata.X.copy()

    sc.pp.normalize_total(
        adata,
        target_sum=target_sum
    )

    sc.pp.log1p(adata)

    # Preserve all log-normalized genes
    adata.raw = adata.copy()

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=n_top_genes,
        flavor="seurat"
    )

    n_hvg = int(adata.var["highly_variable"].sum())

    if n_pcs >= min(adata.n_obs, n_hvg):
        raise ValueError("Too many PCA components.")

    sc.tl.pca(
        adata,
        n_comps=n_pcs,
        mask_var="highly_variable",
        random_state=42
    )

    result = {
        "n_cells": int(adata.n_obs),
        "n_hvg": n_hvg,
        "n_pcs": int(n_pcs),
        "pca_shape": list(adata.obsm["X_pca"].shape)
    }

    return adata, result


# Tool 4: Leiden clustering and UMAP
def cluster_cells(
    adata,
    resolution=0.5,
    n_neighbors=15
):
    if "X_pca" not in adata.obsm:
        raise ValueError("Run preprocessing and PCA first.")

    if resolution <= 0:
        raise ValueError("Resolution must be positive.")

    if not 2 <= n_neighbors < adata.n_obs:
        raise ValueError("Invalid number of neighbors.")

    adata = adata.copy()

    sc.pp.neighbors(
        adata,
        n_neighbors=n_neighbors,
        n_pcs=adata.obsm["X_pca"].shape[1],
        use_rep="X_pca",
        random_state=42
    )

    sc.tl.leiden(
        adata,
        resolution=resolution,
        flavor="igraph",
        n_iterations=2,
        random_state=42
    )

    sc.tl.umap(
        adata,
        random_state=42
    )

    # Invalidate old marker results after reclustering
    adata.uns.pop("scbioagent_markers", None)

    sizes = adata.obs["leiden"].value_counts()

    result = {
        "n_cells": int(adata.n_obs),
        "n_clusters": int(len(sizes)),
        "cluster_sizes": {
            str(k): int(v)
            for k, v in sizes.items()
        },
        "resolution": float(resolution),
        "n_neighbors": int(n_neighbors)
    }

    return adata, result


# Tool 5: Marker gene analysis
def find_markers(
    adata,
    cluster_id,
    top_n=10
):
    if "leiden" not in adata.obs:
        raise ValueError("Run clustering first.")

    if adata.raw is None:
        raise ValueError("Log-normalized expression is missing.")

    cluster_id = str(cluster_id)

    clusters = set(adata.obs["leiden"].astype(str))

    if cluster_id not in clusters:
        raise ValueError(f"Unknown cluster: {cluster_id}")

    if len(clusters) < 2:
        raise ValueError("Marker analysis needs multiple clusters.")

    if not 1 <= top_n <= 50:
        raise ValueError("top_n must be between 1 and 50.")

    adata = adata.copy()

    if "scbioagent_markers" not in adata.uns:

        sc.tl.rank_genes_groups(
            adata,
            groupby="leiden",
            method="wilcoxon",
            use_raw=True,
            key_added="scbioagent_markers"
        )

    markers = sc.get.rank_genes_groups_df(
        adata,
        group=cluster_id,
        key="scbioagent_markers"
    ).head(top_n)

    result = {
        "cluster_id": cluster_id,
        "top_n": int(top_n),
        "markers": json.loads(
            markers.to_json(orient="records")
        )
    }

    return adata, result


# PBMC marker reference
PBMC_MARKERS = {
    "T cell": ["CD3D", "CD3E", "TRAC"],
    "CD4 T cell": ["IL7R", "CCR7", "CD3D"],
    "B cell": ["MS4A1", "CD79A", "CD74"],
    "NK cell": ["NKG7", "GNLY", "KLRD1"],
    "CD14 Monocyte": ["CD14", "LYZ", "S100A8"],
    "FCGR3A Monocyte": ["FCGR3A", "MS4A7", "LST1"],
    "Dendritic cell": ["FCER1A", "CD1C"],
    "Platelet": ["PPBP", "PF4"]
}


# Tool 6: Evidence-based candidate annotation
def annotate_cells(adata, cluster_id=None):

    if "leiden" not in adata.obs:
        raise ValueError("Run clustering first.")

    if adata.raw is None:
        raise ValueError("Log-normalized expression is missing.")

    labels = adata.obs["leiden"].astype(str).to_numpy()
    clusters = sorted(set(labels))

    if len(clusters) < 2:
        raise ValueError("Annotation requires multiple clusters.")

    if cluster_id is not None:
        cluster_id = str(cluster_id)

        if cluster_id not in clusters:
            raise ValueError(f"Unknown cluster: {cluster_id}")

        clusters = [cluster_id]

    annotations = []

    for cid in clusters:

        in_cluster = labels == cid
        candidates = []

        for cell_type, marker_genes in PBMC_MARKERS.items():

            genes = [
                gene for gene in marker_genes
                if gene in adata.raw.var_names
            ]

            if len(genes) < 2:
                continue

            x = adata.raw[:, genes].X

            mean_in = np.asarray(
                x[in_cluster].mean(axis=0)
            ).ravel()

            mean_out = np.asarray(
                x[~in_cluster].mean(axis=0)
            ).ravel()

            frac_in = np.asarray(
                (x[in_cluster] > 0).mean(axis=0)
            ).ravel()

            evidence = []

            for i, gene in enumerate(genes):

                if (
                    frac_in[i] >= 0.10
                    and mean_in[i] > mean_out[i]
                ):
                    evidence.append({
                        "gene": gene,
                        "mean_expression": round(
                            float(mean_in[i]), 4
                        ),
                        "mean_outside_cluster": round(
                            float(mean_out[i]), 4
                        ),
                        "fraction_positive": round(
                            float(frac_in[i]), 4
                        )
                    })

            score = float(
                np.mean(
                    np.maximum(mean_in - mean_out, 0)
                    * frac_in
                )
            )

            if len(evidence) >= 2:

                candidates.append({
                    "cell_type": cell_type,
                    "score": round(score, 4),
                    "supporting_markers": evidence
                })

        candidates.sort(
            key=lambda x: x["score"],
            reverse=True
        )

        annotations.append({
            "cluster_id": cid,
            "n_cells": int(in_cluster.sum()),
            "candidate_type": (
                candidates[0]["cell_type"]
                if candidates else "Unknown"
            ),
            "candidates": candidates[:2]
        })

    result = {
        "method": "PBMC marker expression heuristic",
        "annotations": annotations,
        "note": (
            "Candidate annotations require biological validation. "
            "Scores are not calibrated probabilities."
        )
    }

    return adata, result
