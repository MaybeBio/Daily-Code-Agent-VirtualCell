"""Pool d-spin BulkFormer gene embeddings into broader cell-type groups.

Each input folder contains ``bulkformer_gene_embeddings.npz`` with
``embeddings`` shaped [samples, genes, embedding_dim]. This script pools every
sample in each requested group, averages duplicate gene symbols, and writes
the gene->vector NPZ format consumed by ``GNNBulkEmbedding``.

Default groups:
    CD4T    <- all listed CD4 subtypes
    Myeloid <- classical + nonclassical monocytes

Run from the repository root with:
    python scripts/d-spin_etl/convert_dspin_cell_type_embeddings.py
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
FEATURES_DIR = (
    ROOT
    / "datasets/bulk_models/bulkformer_weights/ds-spin/"
    "bulkformer_cell_line_features_dspin"
)
GENE_INFO = ROOT / "datasets/bulk_models/bulkformer_files/bulkformer_gene_info.csv"
OUTPUT_DIR = (
    ROOT
    / "datasets/bulk_models/bulkformer_weights/ds-spin/embeddings_by_cell_type"
)

GROUPS = {
    "CD4T": [
        "CD4_NAIVE",
        "CD4_TFH",
        "CD4_TH1",
        "CD4_TH17",
        "CD4_TH2",
        "CD4_THSTAR",
        "CD4_TREG_MEM",
        "CD4_TREG_NAIVE",
    ],
    "Myeloid": ["CLASSICAL_MONOCYTES", "NONCLASSICAL_MONOCYTES"],
}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--features-dir", type=Path, default=FEATURES_DIR)
    parser.add_argument("--gene-info", type=Path, default=GENE_INFO)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    return parser.parse_args()


def normalize_ensembl_ids(values):
    return np.asarray(
        [str(value).strip().split(".")[0] for value in values], dtype=str
    )


def load_gene_symbols(gene_info_path, ensembl_ids):
    gene_info = pd.read_csv(gene_info_path, dtype=str)
    required = {"ensg_id", "gene_symbol"}
    if not required.issubset(gene_info.columns):
        raise ValueError(f"{gene_info_path} must contain columns {sorted(required)}")

    gene_info["ensg_id"] = normalize_ensembl_ids(gene_info["ensg_id"])
    if gene_info["ensg_id"].duplicated().any():
        duplicates = gene_info.loc[
            gene_info["ensg_id"].duplicated(False), "ensg_id"
        ].unique()
        raise ValueError(f"Duplicate Ensembl IDs in gene info: {duplicates[:5].tolist()}")

    symbols = (
        gene_info.assign(gene_symbol=gene_info["gene_symbol"].fillna("").str.strip())
        .set_index("ensg_id")["gene_symbol"]
        .reindex(ensembl_ids)
    )
    missing = symbols.isna() | symbols.eq("")
    if missing.any():
        missing_ids = ensembl_ids[missing.to_numpy()]
        raise ValueError(
            f"{int(missing.sum())} genes lack symbols; first IDs: "
            f"{missing_ids[:5].tolist()}"
        )
    return symbols.to_numpy(dtype=str)


def aggregate_group(label, source_groups, features_dir):
    """Return the sample-summed embeddings and total sample count for a group."""
    total = None
    n_samples = 0
    expected_genes = None
    seen_samples = set()

    for source_group in source_groups:
        input_path = features_dir / source_group / "bulkformer_gene_embeddings.npz"
        if not input_path.is_file():
            raise FileNotFoundError(f"Missing embeddings for {source_group}: {input_path}")

        with np.load(input_path, allow_pickle=True) as data:
            required = {"embeddings", "samples", "genes"}
            missing_keys = required - set(data.files)
            if missing_keys:
                raise ValueError(f"{input_path} is missing keys: {sorted(missing_keys)}")

            embeddings = data["embeddings"]
            samples = data["samples"].astype(str)
            genes = normalize_ensembl_ids(data["genes"])

            if embeddings.ndim != 3:
                raise ValueError(
                    f"Expected [samples, genes, dim] in {input_path}; "
                    f"got shape {embeddings.shape}"
                )
            if embeddings.shape[:2] != (len(samples), len(genes)):
                raise ValueError(
                    f"Embedding dimensions do not match samples/genes in {input_path}: "
                    f"{embeddings.shape} vs {len(samples)} samples, {len(genes)} genes"
                )
            if len(samples) == 0:
                raise ValueError(f"No sample embeddings in {input_path}")
            if expected_genes is not None and not np.array_equal(genes, expected_genes):
                raise ValueError(
                    f"Gene order differs in {input_path}; all groups must use the "
                    "same BulkFormer gene order"
                )

            duplicated_samples = seen_samples.intersection(samples.tolist())
            if duplicated_samples:
                raise ValueError(
                    f"Duplicate sample IDs in {label}: "
                    f"{sorted(duplicated_samples)[:5]}"
                )
            seen_samples.update(samples.tolist())

            group_sum = embeddings.sum(axis=0, dtype=np.float64)
            if total is None:
                total = group_sum
                expected_genes = genes
            else:
                if group_sum.shape != total.shape:
                    raise ValueError(f"Embedding dimensions differ in {input_path}")
                total += group_sum
            n_samples += len(samples)
            print(f"  {source_group}: {len(samples)} samples, shape {embeddings.shape}")

    return total, n_samples, expected_genes


def average_duplicate_symbols(mean_by_gene, gene_symbols):
    """Average Ensembl rows sharing a symbol, matching the SciPlex conversion."""
    indices_by_symbol = defaultdict(list)
    for index, symbol in enumerate(gene_symbols):
        indices_by_symbol[symbol.strip().lower()].append(index)

    return {
        symbol: mean_by_gene[indices].mean(axis=0).astype(np.float32)
        for symbol, indices in indices_by_symbol.items()
    }


def main():
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    for label, source_groups in GROUPS.items():
        print(f"\nBuilding {label} from {', '.join(source_groups)}")
        summed_embeddings, n_samples, ensembl_ids = aggregate_group(
            label, source_groups, args.features_dir
        )
        gene_symbols = load_gene_symbols(args.gene_info, ensembl_ids)
        mean_by_gene = summed_embeddings / n_samples
        gene_embeddings = average_duplicate_symbols(mean_by_gene, gene_symbols)

        output_path = args.output_dir / f"{label}_gene_embeddings.npz"
        np.savez_compressed(output_path, **gene_embeddings)
        print(
            f"  Saved {len(gene_embeddings):,} gene vectors from {n_samples:,} "
            f"samples to {output_path}"
        )

    print("\nDone. Output keys are CD4T and Myeloid.")


if __name__ == "__main__":
    main()