#!/usr/bin/env python3
"""
Infer one global CellOracle GRN from a QCed, HVG-filtered raw-count matrix.

Expected inputs
---------------
- Matrix Market (.mtx): raw counts, either cells x genes or genes x cells
- Gene-name text file: one gene symbol per line
- Cell-ID text file: one cell ID per line

The script:
1. validates/orients the matrix as cells x genes;
2. normalizes counts per cell;
3. assigns every cell to one GRN group ("all_cells");
4. creates a 2D PCA embedding required by CellOracle;
5. imports the species-specific promoter base GRN;
6. runs CellOracle PCA + KNN imputation;
7. infers one global GRN with get_links();
8. saves native CellOracle objects, the GRN edge table, and run metadata.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime
from pathlib import Path

import anndata as ad
import celloracle as co
import pandas as pd
import scanpy as sc
from scipy.io import mmread


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Infer one global CellOracle GRN from QCed/HVG-filtered raw counts."
    )
    parser.add_argument("--matrix", required=True, type=Path, help="Raw-count .mtx file.")
    parser.add_argument("--genes", required=True, type=Path, help="Gene names, one per line.")
    parser.add_argument("--cells", required=True, type=Path, help="Cell IDs, one per line.")
    parser.add_argument("--output-dir", required=True, type=Path, help="Output directory.")
    parser.add_argument("--dataset", required=True, help="Dataset name used in output filenames.")
    parser.add_argument(
        "--species",
        required=True,
        choices=["human", "mouse"],
        help="Species used to select the CellOracle promoter base GRN.",
    )

    parser.add_argument("--target-sum", type=float, default=1e4)
    parser.add_argument("--n-pca", type=int, default=50)
    parser.add_argument("--knn-fraction", type=float, default=0.025)
    parser.add_argument(
        "--knn-k",
        type=int,
        default=None,
        help="Optional fixed KNN size. If omitted, use int(knn_fraction * n_cells).",
    )
    parser.add_argument("--alpha", type=float, default=10.0)
    parser.add_argument("--bagging-number", type=int, default=20)
    parser.add_argument(
        "--model-method",
        choices=["bagging_ridge", "bayesian_ridge"],
        default="bagging_ridge",
    )
    parser.add_argument("--n-jobs", type=int, default=8)
    parser.add_argument("--verbose-level", type=int, default=1)
    return parser.parse_args()


def read_lines(path: Path) -> list[str]:
    with path.open() as f:
        return [line.strip() for line in f if line.strip()]


def load_base_grn(species: str):
    """Load the CellOracle promoter base GRN for the requested species."""
    if species == "human":
        return co.data.load_human_promoter_base_GRN()
    if species == "mouse":
        return co.data.load_mouse_promoter_base_GRN()

    raise ValueError(f"Unsupported species: {species}")


def get_base_grn_gene_sets(base_grn) -> tuple[set[str], set[str]]:
    """
    Return target genes and candidate regulatory TFs directly from a
    CellOracle TF-info/base-GRN DataFrame.

    CellOracle expects:
      - "peak_id" as a non-TF metadata column
      - "gene_short_name" as the target-gene column
      - all remaining columns as candidate TFs
    """
    required = {"peak_id", "gene_short_name"}
    missing = required - set(base_grn.columns)

    if missing:
        raise ValueError(
            "Unexpected CellOracle base-GRN format. "
            f"Missing required column(s): {sorted(missing)}. "
            f"First columns found: {list(base_grn.columns[:10])}"
        )

    targets = set(
        base_grn["gene_short_name"]
        .dropna()
        .astype(str)
    )

    regulators = set(base_grn.columns) - {"peak_id", "gene_short_name"}

    return targets, regulators


def canonicalize_mouse_gene_symbols(
    gene_names: list[str],
    base_grn,
) -> list[str]:
    """
    Map mouse symbols to the exact capitalization used by CellOracle.

    Exact matches are preserved. Otherwise, case-insensitive matching is
    applied only when the mapping is unambiguous within the mouse base GRN.
    """
    targets, regulators = get_base_grn_gene_sets(base_grn)
    base_genes = targets | regulators

    upper_to_mouse: dict[str, str] = {}
    ambiguous: set[str] = set()

    for gene in base_genes:
        key = gene.upper()
        if key in upper_to_mouse and upper_to_mouse[key] != gene:
            ambiguous.add(key)
        else:
            upper_to_mouse[key] = gene

    for key in ambiguous:
        upper_to_mouse.pop(key, None)

    mapped = []
    examples = []
    n_changed = 0

    for gene in gene_names:
        if gene in base_genes:
            mapped_gene = gene
        else:
            mapped_gene = upper_to_mouse.get(gene.upper(), gene)

        mapped.append(mapped_gene)

        if mapped_gene != gene:
            n_changed += 1
            if len(examples) < 10:
                examples.append((gene, mapped_gene))

    print(
        f"Mouse gene-symbol mapping: {n_changed}/{len(gene_names)} "
        "gene names changed to CellOracle canonical capitalization."
    )

    if examples:
        print("Example mouse gene-symbol mappings:")
        for old, new in examples:
            print(f"  {old} -> {new}")

    return mapped


def load_and_validate(
    matrix_path: Path,
    gene_path: Path,
    cell_path: Path,
    species: str,
    base_grn,
) -> ad.AnnData:
    X = mmread(matrix_path).tocsr()
    gene_names = read_lines(gene_path)
    cell_ids = read_lines(cell_path)

    # Apply mouse-specific symbol capitalization mapping only for mouse data.
    if species == "mouse":
        gene_names = canonicalize_mouse_gene_symbols(
            gene_names=gene_names,
            base_grn=base_grn,
        )

    cells_by_genes = (len(cell_ids), len(gene_names))
    genes_by_cells = (len(gene_names), len(cell_ids))

    if X.shape == cells_by_genes:
        pass
    elif X.shape == genes_by_cells:
        X = X.T.tocsr()
    else:
        raise ValueError(
            f"Matrix shape {X.shape} does not match "
            f"{len(cell_ids)} cells and {len(gene_names)} genes."
        )

    if pd.Index(gene_names).has_duplicates:
        duplicated = pd.Index(gene_names)[pd.Index(gene_names).duplicated()].unique().tolist()
        raise ValueError(f"Duplicated gene names found, e.g. {duplicated[:10]}")

    if pd.Index(cell_ids).has_duplicates:
        duplicated = pd.Index(cell_ids)[pd.Index(cell_ids).duplicated()].unique().tolist()
        raise ValueError(f"Duplicated cell IDs found, e.g. {duplicated[:10]}")

    if X.nnz and X.data.min() < 0:
        raise ValueError("The input matrix contains negative values; raw counts are expected.")

    adata = ad.AnnData(X=X)
    adata.obs_names = cell_ids
    adata.var_names = gene_names
    return adata


def prepare_anndata(
    adata: ad.AnnData,
    target_sum: float,
    n_pca: int,
) -> tuple[ad.AnnData, int]:
    # Input is already QCed and HVG-filtered, so no additional filtering is done.
    sc.pp.normalize_total(adata, target_sum=target_sum)
    adata.layers["celloracle_input"] = adata.X.copy()

    # One group -> one GRN.
    adata.obs["GRN_group"] = pd.Categorical(["all_cells"] * adata.n_obs)
    adata.uns["GRN_group_colors"] = ["#1f77b4"]

    # CellOracle requires a 2D embedding. Build it on a temporary log1p copy.
    n_pca_use = min(n_pca, adata.n_obs - 1, adata.n_vars - 1)
    if n_pca_use < 2:
        raise ValueError("At least 3 cells and 3 genes are needed for PCA.")

    adata_embed = adata.copy()
    sc.pp.log1p(adata_embed)
    sc.tl.pca(
        adata_embed,
        n_comps=n_pca_use,
        svd_solver="arpack",
    )
    adata.obsm["X_pca_2d"] = adata_embed.obsm["X_pca"][:, :2].copy()

    return adata, n_pca_use


def build_oracle(
    adata: ad.AnnData,
    n_pca: int,
    knn_fraction: float,
    knn_k: int | None,
    n_jobs: int,
    base_grn,
) -> tuple[co.Oracle, int]:

    # adata.X is library-size normalized but not log-transformed.
    # CellOracle's normalized-count importer expects normalized,
    # log-transformed, unscaled/uncentered expression.
    adata_for_oracle = adata.copy()
    sc.pp.log1p(adata_for_oracle)

    oracle = co.Oracle()

    oracle.import_anndata_as_normalized_count(
        adata=adata_for_oracle,
        cluster_column_name="GRN_group",
        embedding_name="X_pca_2d",
        test_mode=True,  # Skip simulation-QC variable-gene selection.
    )

    oracle.import_TF_data(TF_info_matrix=base_grn)

    # Fail early before expensive PCA/KNN if identifiers still do not overlap.
    scrna_genes = set(oracle.adata.var_names)
    targets_in_tfdict = set(oracle.TFdict.keys())

    regulators_in_tfdict = set()
    for regulators in oracle.TFdict.values():
        regulators_in_tfdict.update(regulators)

    n_target_overlap = len(scrna_genes & targets_in_tfdict)
    n_regulator_overlap = len(scrna_genes & regulators_in_tfdict)

    print(f"Base-GRN target overlap: {n_target_overlap}")
    print(f"Base-GRN regulator overlap: {n_regulator_overlap}")

    if n_target_overlap == 0 or n_regulator_overlap == 0:
        raise ValueError(
            "No usable overlap between scRNA-seq genes and the CellOracle "
            "base GRN after gene-symbol preprocessing. Check gene identifiers."
        )

    oracle.perform_PCA(n_components=n_pca)


    # KNN setting ---------------------------------------------------------
    # If --knn-k is supplied by the wrapper, use that fixed KNN size.
    # Otherwise use the fraction-based rule k = int(knn_fraction * n_cells).
    
    if knn_k is None:
        k = max(1, int(knn_fraction * oracle.adata.n_obs))
        knn_mode = "fraction"
    else:
        if knn_k < 1:
            raise ValueError("--knn-k must be >= 1.")
        k = min(int(knn_k), oracle.adata.n_obs - 1)
        knn_mode = "fixed"

    print(f"KNN mode: {knn_mode}")
    print(f"KNN k: {k}")

    oracle.knn_imputation(
        n_pca_dims=n_pca,
        k=k,
        balanced=True,
        b_sight=k * 8,
        b_maxl=k * 4,
        n_jobs=n_jobs,
    )

    return oracle, k


def infer_global_grn(
    oracle: co.Oracle,
    alpha: float,
    bagging_number: int,
    model_method: str,
    verbose_level: int,
    n_jobs: int,
):
    return oracle.get_links(
        cluster_name_for_GRN_unit="GRN_group",
        alpha=alpha,
        bagging_number=bagging_number,
        model_method=model_method,
        verbose_level=verbose_level,
        n_jobs=n_jobs,
    )


def summarize_base_grn(oracle: co.Oracle) -> dict:
    scrna_genes = set(oracle.adata.var_names)
    targets_in_tfdict = set(oracle.TFdict.keys())

    regulators_in_tfdict = set()
    for regulators in oracle.TFdict.values():
        regulators_in_tfdict.update(regulators)

    regulators_in_scrna = regulators_in_tfdict & scrna_genes
    targets_in_scrna = targets_in_tfdict & scrna_genes

    return {
        "targets_in_TFdict": targets_in_tfdict,
        "regulators_in_TFdict": regulators_in_tfdict,
        "regulators_in_scRNA": regulators_in_scrna,
        "targets_in_scRNA": targets_in_scrna,
    }


def save_outputs(
    oracle: co.Oracle,
    links,
    output_dir: Path,
    dataset: str,
    metadata: dict,
    overlap: dict,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    oracle_path = output_dir / f"{dataset}.celloracle.oracle"
    links_path = output_dir / f"{dataset}_global_GRN.celloracle.links"
    grn_path = output_dir / f"{dataset}_global_GRN_raw.csv"

    oracle.to_hdf5(file_path=str(oracle_path))
    links.to_hdf5(file_path=str(links_path))

    if "all_cells" not in links.links_dict:
        raise KeyError(
            f"'all_cells' not found in links.links_dict. "
            f"Available groups: {list(links.links_dict.keys())}"
        )

    grn = links.links_dict["all_cells"].copy()
    grn.to_csv(grn_path, index=False)

    metadata["n_raw_GRN_edges"] = int(grn.shape[0])

    pd.DataFrame([metadata]).to_csv(
        output_dir / f"{dataset}_celloracle_metadata.csv",
        index=False,
    )
    with (output_dir / f"{dataset}_celloracle_metadata.json").open("w") as f:
        json.dump(metadata, f, indent=4)

    pd.DataFrame(
        {"gene": list(oracle.adata.var_names)}
    ).to_csv(
        output_dir / f"{dataset}_celloracle_input_genes.csv",
        index=False,
    )

    pd.DataFrame(
        {"regulator": sorted(overlap["regulators_in_scRNA"])}
    ).to_csv(
        output_dir / f"{dataset}_celloracle_regulators_in_data.csv",
        index=False,
    )

    pd.DataFrame(
        {"target": sorted(overlap["targets_in_scRNA"])}
    ).to_csv(
        output_dir / f"{dataset}_celloracle_targets_in_data.csv",
        index=False,
    )

    print(f"\nSaved outputs to: {output_dir}")
    print(f"Oracle: {oracle_path.name}")
    print(f"Links:  {links_path.name}")
    print(f"GRN:    {grn_path.name}")


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    start_dt = datetime.now()
    start = time.perf_counter()

    print(f"Start time: {start_dt:%Y-%m-%d %H:%M:%S}")
    print(f"Dataset: {args.dataset}")
    print(f"Species: {args.species}")

    # Load species-specific base GRN once.
    # For mouse data, it is also used to canonicalize gene symbols.
    base_grn = load_base_grn(args.species)

    adata = load_and_validate(
        matrix_path=args.matrix,
        gene_path=args.genes,
        cell_path=args.cells,
        species=args.species,
        base_grn=base_grn,
    )
    print(f"Input AnnData: {adata.n_obs} cells x {adata.n_vars} genes")

    adata, n_pca_use = prepare_anndata(
        adata=adata,
        target_sum=args.target_sum,
        n_pca=args.n_pca,
    )

    oracle, knn_k = build_oracle(
        adata=adata,
        n_pca=n_pca_use,
        knn_fraction=args.knn_fraction,
        knn_k=args.knn_k,
        n_jobs=args.n_jobs,
        base_grn=base_grn,
    )

    print("\nOracle status before GRN inference:")
    print(oracle)

    overlap = summarize_base_grn(oracle)

    links = infer_global_grn(
        oracle=oracle,
        alpha=args.alpha,
        bagging_number=args.bagging_number,
        model_method=args.model_method,
        verbose_level=args.verbose_level,
        n_jobs=args.n_jobs,
    )

    end_dt = datetime.now()
    elapsed = time.perf_counter() - start

    metadata = {
        "dataset": args.dataset,
        "species": args.species,
        "base_grn_source": f"CellOracle {args.species} promoter base GRN",
        "mouse_gene_symbol_case_mapping": args.species == "mouse",
        "expression_import": "normalized_log1p",
        "import_test_mode": True,
        "n_cells": int(oracle.adata.n_obs),
        "n_genes": int(oracle.adata.n_vars),
        "n_target_genes_in_TFdict": int(len(overlap["targets_in_TFdict"])),
        "n_regulatory_in_TFdict": int(len(overlap["regulators_in_TFdict"])),
        "n_regulatory_in_both_TFdict_and_scRNAseq": int(
            len(overlap["regulators_in_scRNA"])
        ),
        "n_target_genes_both_TFdict_and_scRNAseq": int(
            len(overlap["targets_in_scRNA"])
        ),
        "GRN_group": "all_cells",
        "target_sum": float(args.target_sum),
        "n_pca_dims": int(n_pca_use),
        "knn_fraction": float(args.knn_fraction),
        "knn_k_requested": None if args.knn_k is None else int(args.knn_k),
        "knn_k": int(knn_k),
        "knn_mode": "fraction" if args.knn_k is None else "fixed",
        "alpha": float(args.alpha),
        "bagging_number": int(args.bagging_number),
        "model_method": args.model_method,
        "n_jobs": int(args.n_jobs),
        "celloracle_version": co.__version__,
        "python_version": sys.version.split()[0],
        "start_time": start_dt.isoformat(timespec="seconds"),
        "end_time": end_dt.isoformat(timespec="seconds"),
        "elapsed_minutes": round(elapsed / 60, 3),
    }

    save_outputs(
        oracle=oracle,
        links=links,
        output_dir=args.output_dir,
        dataset=args.dataset,
        metadata=metadata,
        overlap=overlap,
    )

    print(f"End time:   {end_dt:%Y-%m-%d %H:%M:%S}")
    print(f"Elapsed:    {elapsed / 60:.2f} minutes ({elapsed / 3600:.2f} hours)")


if __name__ == "__main__":
    main()
