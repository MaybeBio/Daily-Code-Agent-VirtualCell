"""Stage 3: per-gene statistics for every feature.

Reads Stage 1's per-task gene_stats.npz and Stage 2's global feature max to
compute per-gene statistics for each feature.

PER-GENE STATISTICS (every feature with at least one active token)
A token is active for a feature when its activation is > 0. For each (feature,
gene) pair with at least one active token:

  n_active_tokens         tokens of the gene that are active for the feature.
                          Equals the number of cells where the gene is active
                          for Geneformer and scGPT, where a gene appears at most
                          once per cell; UCE counts each repeated copy.
  mean_activation_active  mean activation over those active tokens
  mean_activation_all     mean activation over every token of the gene in the
                          dataset, inactive ones counting as 0

Activations are divided by the feature's global max first, as Stage 2 does, so
both means sit between 0 and 1.

Per feature, prop_active_tokens is the proportion of all tokens in the dataset
that are active for it.

OUTPUTS (output_dir/)
  feature_gene_stats.parquet  feature, gene_ensembl_id, n_active_tokens,
                              mean_activation_active, mean_activation_all
  feature_activity.csv        feature, n_active_tokens, prop_active_tokens (every feature)

Requires Stage 1: activation_parts/part_K/gene_stats.npz for all K
Requires Stage 2: feature_max.npy
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Merge Stage 1 gene statistics into per-gene statistics for every feature."
    )
    p.add_argument("--output_dir", required=True, help="Pipeline output directory.")
    p.add_argument(
        "--n_jobs", type=int, required=True, help="Number of Stage 1 tasks to merge."
    )
    return p


def merge_gene_stats(parts_dir: Path, n_jobs: int, dict_size: int):
    """Add up every task's gene_stats.npz into whole-dataset tables.

    Each task saw only some genes, so tasks are aligned on the union of their gene
    IDs before adding.

    Returns (gene_ids, gene_token_count, n_active_tokens, activation_sum):
        gene_ids          (n_genes,) every gene seen by any task, sorted
        gene_token_count  (n_genes,) tokens of each gene in the whole dataset
        n_active_tokens   (dict_size, n_genes) int32, active tokens per (feature, gene)
        activation_sum    (dict_size, n_genes) float32, raw activation summed over them
    """
    paths = [parts_dir / f"part_{k}" / "gene_stats.npz" for k in range(n_jobs)]
    missing = [path for path in paths if not path.exists()]
    if missing:
        raise FileNotFoundError(
            f"Stage 1 gene stats missing for {len(missing)} task(s), first: {missing[0]}"
        )

    gene_ids = np.unique(np.concatenate([np.load(path)["gene_ids"] for path in paths]))
    gene_token_count = np.zeros(len(gene_ids), dtype=np.int64)
    n_active_tokens = np.zeros((dict_size, len(gene_ids)), dtype=np.int32)
    activation_sum = np.zeros((dict_size, len(gene_ids)), dtype=np.float32)

    for path in paths:
        part = np.load(path)
        if len(part["feature"]) and part["feature"].max() >= dict_size:
            raise ValueError(
                f"{path} has feature {part['feature'].max()} but dict_size is "
                f"{dict_size} — the tasks used different SAEs."
            )
        # Where each of this task's genes sits in the merged gene list.
        columns = np.searchsorted(gene_ids, part["gene_ids"])
        gene_token_count[columns] += part["gene_token_count"]
        # A task lists each (feature, gene) pair once, so fancy-index += adds every
        # entry without losing repeats.
        rows, cols = part["feature"], columns[part["gene"]]
        n_active_tokens[rows, cols] += part["n_active_tokens"]
        activation_sum[rows, cols] += part["activation_sum"]
        print(f"  merged {path.parent.name}", flush=True)

    return gene_ids, gene_token_count, n_active_tokens, activation_sum


def write_gene_stats(
    output_dir: Path,
    gene_ids: np.ndarray,
    gene_token_count: np.ndarray,
    n_active_tokens: np.ndarray,
    activation_sum: np.ndarray,
    feature_max: np.ndarray,
) -> None:
    """Write feature_gene_stats.parquet and feature_activity.csv."""
    # One row per (feature, gene) pair with at least one active token.
    feature, gene = np.nonzero(n_active_tokens)
    active_count = n_active_tokens[feature, gene]
    normalised_sum = activation_sum[feature, gene] / feature_max[feature]
    table = pa.table(
        {
            "feature": feature.astype(np.int32),
            # Dictionary-encoded, so each gene ID is stored once rather than per row.
            "gene_ensembl_id": pa.DictionaryArray.from_arrays(
                gene.astype(np.int32), pa.array(gene_ids.astype(str))
            ),
            "n_active_tokens": active_count,
            "mean_activation_active": (normalised_sum / active_count).astype(
                np.float32
            ),
            "mean_activation_all": (normalised_sum / gene_token_count[gene]).astype(
                np.float32
            ),
        }
    )
    pq.write_table(table, output_dir / "feature_gene_stats.parquet")
    print(
        f"  {len(feature):,} (feature, gene) rows → feature_gene_stats.parquet",
        flush=True,
    )

    # Every feature, dead ones included, so prop_active_tokens can be filtered on directly.
    feature_active_tokens = n_active_tokens.sum(axis=1, dtype=np.int64)
    pd.DataFrame(
        {
            "feature": np.arange(len(feature_active_tokens)),
            "n_active_tokens": feature_active_tokens,
            "prop_active_tokens": feature_active_tokens / gene_token_count.sum(),
        }
    ).to_csv(output_dir / "feature_activity.csv", index=False)


def main() -> None:
    args = _build_arg_parser().parse_args()
    output_dir = Path(args.output_dir)

    feature_max = np.load(output_dir / "feature_max.npy")
    print(f"Merging gene stats from {args.n_jobs} tasks...", flush=True)
    gene_ids, gene_token_count, n_active_tokens, activation_sum = merge_gene_stats(
        output_dir / "activation_parts", args.n_jobs, len(feature_max)
    )
    print(
        f"  {len(feature_max):,} features, {len(gene_ids):,} genes, "
        f"{gene_token_count.sum():,} tokens",
        flush=True,
    )

    write_gene_stats(
        output_dir,
        gene_ids,
        gene_token_count,
        n_active_tokens,
        activation_sum,
        feature_max,
    )
    print("Done.", flush=True)


if __name__ == "__main__":
    main()
