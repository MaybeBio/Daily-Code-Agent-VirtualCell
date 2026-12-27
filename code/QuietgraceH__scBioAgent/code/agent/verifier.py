
import numpy as np


class ScientificValidationError(ValueError):
    pass


def verify_tool_result(
    tool_name,
    source,
    adata,
    params,
    result
):

    errors = []
    warnings = []

    def check(condition, message):
        if not condition:
            errors.append(message)

    # General validation
    check(adata.n_obs > 0, "Empty cell matrix.")
    check(adata.n_vars > 0, "Empty gene matrix.")

    # 1. Dataset inspection
    if tool_name == "inspect_data":

        check(
            result["n_cells"] == adata.n_obs,
            "Incorrect cell count."
        )

        check(
            result["n_genes"] == adata.n_vars,
            "Incorrect gene count."
        )

    # 2. Quality control
    elif tool_name == "quality_control":

        check(
            0 < adata.n_obs <= source.n_obs,
            "Invalid cell count after QC."
        )

        check(
            0 < adata.n_vars <= source.n_vars,
            "Invalid gene count after QC."
        )

        check(
            result["cells_after"] == adata.n_obs,
            "Reported cell count is inconsistent."
        )

        check(
            result["genes_after"] == adata.n_vars,
            "Reported gene count is inconsistent."
        )

        # Independently calculate expected filtering
        x = source.X

        detected = np.asarray(
            (x > 0).sum(axis=1)
        ).ravel()

        total_counts = np.asarray(
            x.sum(axis=1)
        ).ravel()

        mt = source.var_names.str.upper().str.startswith(
            "MT-"
        )

        mt_counts = np.asarray(
            x[:, mt].sum(axis=1)
        ).ravel()

        pct_mt = np.divide(
            100.0 * mt_counts,
            total_counts,
            out=np.full(total_counts.shape, np.nan),
            where=total_counts > 0
        )

        expected_mask = (
            (detected >= params["min_genes"])
            & (detected < params["max_genes"])
            & (pct_mt < params["max_mt"])
        )

        expected_names = source.obs_names[expected_mask]

        check(
            np.array_equal(
                expected_names,
                adata.obs_names
            ),
            "Filtered cells violate requested QC thresholds."
        )

        expected_gene_mask = np.asarray(
            (x[expected_mask] > 0).sum(axis=0)
        ).ravel() >= params["min_cells"]

        check(
            np.array_equal(
                source.var_names[expected_gene_mask],
                adata.var_names
            ),
            "Gene filtering is inconsistent."
        )

        retention = adata.n_obs / source.n_obs

        check(
            np.isclose(
                result["retention_rate"],
                retention
            ),
            "Incorrect retention rate."
        )

        if retention < 0.5:

            warnings.append(
                "Less than 50% of cells were retained. "
                "Review QC distributions and requested "
                "thresholds before further analysis."
            )

    # 3. Preprocessing
    elif tool_name == "preprocess":

        check(
            adata.shape == source.shape,
            "Unexpected change in matrix dimensions."
        )

        check(
            "counts" in adata.layers,
            "Original counts layer is missing."
        )

        check(
            adata.raw is not None,
            "Log-normalized expression is missing."
        )

        check(
            "X_pca" in adata.obsm,
            "PCA result is missing."
        )

        if "X_pca" in adata.obsm:

            pca = adata.obsm["X_pca"]

            check(
                pca.shape == (
                    adata.n_obs,
                    params["n_pcs"]
                ),
                "Incorrect PCA dimensions."
            )

            check(
                np.isfinite(pca).all(),
                "PCA contains invalid values."
            )

        if "highly_variable" in adata.var:

            check(
                int(adata.var["highly_variable"].sum())
                == result["n_hvg"],
                "Incorrect HVG count."
            )

    # 4. Clustering
    elif tool_name == "cluster_cells":

        check(
            adata.n_obs == source.n_obs,
            "Clustering unexpectedly changed cell count."
        )

        check(
            "leiden" in adata.obs,
            "Leiden labels are missing."
        )

        if "leiden" in adata.obs:

            labels = adata.obs["leiden"]

            check(
                not labels.isna().any(),
                "Missing cluster labels."
            )

            sizes = labels.value_counts()

            actual_sizes = {
                str(k): int(v)
                for k, v in sizes.items()
            }

            check(
                result["cluster_sizes"] == actual_sizes,
                "Reported cluster sizes are incorrect."
            )

            check(
                result["n_clusters"] == len(sizes),
                "Incorrect number of clusters."
            )

            check(
                sum(actual_sizes.values()) == adata.n_obs,
                "Cluster sizes do not sum to total cells."
            )

            small_clusters = [
                k for k, v in actual_sizes.items()
                if v < 20
            ]

            if small_clusters:

                warnings.append(
                    f"Small clusters detected: {small_clusters}. "
                    "Interpret annotations cautiously."
                )

        check(
            "X_umap" in adata.obsm,
            "UMAP is missing."
        )

        if "X_umap" in adata.obsm:

            check(
                adata.obsm["X_umap"].shape == (
                    adata.n_obs, 2
                ),
                "Invalid UMAP dimensions."
            )

            check(
                np.isfinite(adata.obsm["X_umap"]).all(),
                "UMAP contains invalid values."
            )

    # 5. Marker analysis
    elif tool_name == "find_markers":

        valid_genes = set(adata.raw.var_names)

        check(
            result["cluster_id"] == params["cluster_id"],
            "Incorrect cluster identifier."
        )

        check(
            0 < len(result["markers"]) <= params["top_n"],
            "Invalid number of returned markers."
        )

        for marker in result["markers"]:

            check(
                marker["names"] in valid_genes,
                "Marker gene does not exist in the dataset."
            )

            p = marker.get("pvals_adj")

            check(
                p is not None and 0 <= p <= 1,
                "Invalid adjusted p-value."
            )

    # 6. Cell-type annotation
    elif tool_name == "annotate_cells":

        labels = adata.obs["leiden"].astype(str).to_numpy()

        actual_clusters = set(labels)

        expected_clusters = (
            actual_clusters
            if params["cluster_id"] is None
            else {params["cluster_id"]}
        )

        reported_clusters = {
            item["cluster_id"]
            for item in result["annotations"]
        }

        check(
            reported_clusters == expected_clusters,
            "Annotation cluster IDs are incomplete or incorrect."
        )

        for item in result["annotations"]:

            cid = item["cluster_id"]
            candidates = item["candidates"]

            mask = labels == cid

            check(
                item["n_cells"] == int(mask.sum()),
                f"Incorrect cell count for cluster {cid}."
            )

            if item["candidate_type"] != "Unknown":

                check(
                    len(candidates) > 0,
                    f"Missing annotation evidence for {cid}."
                )

                if candidates:

                    check(
                        item["candidate_type"]
                        == candidates[0]["cell_type"],
                        "Candidate type and evidence disagree."
                    )

            for candidate in candidates:

                evidence = candidate["supporting_markers"]

                check(
                    len(evidence) >= 2,
                    f"Insufficient marker evidence for {cid}."
                )

                for marker in evidence:

                    gene = marker["gene"]

                    check(
                        gene in adata.raw.var_names,
                        f"Unsupported gene: {gene}."
                    )

                    if (
                        gene not in adata.raw.var_names
                        or not mask.any()
                    ):
                        continue

                    expr = adata.raw[:, [gene]].X

                    actual_fraction = float(
                        np.asarray(
                            (expr[mask] > 0).mean()
                        ).item()
                    )

                    check(
                        np.isclose(
                            actual_fraction,
                            marker["fraction_positive"],
                            atol=0.0001
                        ),
                        f"Inconsistent expression evidence: {gene}."
                    )

            # Detect potentially ambiguous T/NK annotations
            if item["candidate_type"] == "NK cell":

                t_genes = [
                    g for g in ["CD3D", "CD3E"]
                    if g in adata.raw.var_names
                ]

                if len(t_genes) == 2 and mask.any():

                    x = adata.raw[:, t_genes].X

                    fractions = np.asarray(
                        (x[mask] > 0).mean(axis=0)
                    ).ravel()

                    if np.all(fractions >= 0.2):

                        warnings.append(
                            f"Cluster {cid}: NK candidate with "
                            "substantial T-cell marker expression. "
                            "Consider cytotoxic T cells and review "
                            "marker evidence before final annotation."
                        )

            if item["candidate_type"] == "Unknown":

                warnings.append(
                    f"Cluster {cid}: insufficient annotation evidence."
                )

    if errors:

        raise ScientificValidationError(
            "; ".join(errors)
        )

    return {
        "passed": True,
        "warnings": warnings
    }
