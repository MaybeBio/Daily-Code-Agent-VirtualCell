"""Extract the unique gene set fed into scGPT from a tokenised dataset.

The ORA background gene universe should be the genes the model actually saw.
tokenise.py's `genes` column is exactly that: scGPT's own
include_zero_gene=False tokenisation, already sub-sampled to --max_len, which
is the set every per-layer embedding run is fed. So the background is read
from there rather than from the embeddings.zarr, and it needs no embedding run
to have happened first.

The `genes` column also carries the <cls> and <pad> tokens that padding added.
Those have no Ensembl id, so they are dropped using the special_ids list
tokenise.py recorded — an exact list, so any *other* unmapped id still raises
rather than being quietly skipped.

Run this once per dataset; interpret_sae/judge_feature_annotation/run_pathway_analysis.py
(--background_csv) reuses the saved gene list across as many ORA runs as
needed.

Usage:
  python -m extract_background_genes.scgpt \
      --tokenised_data /path/to/tokens/k562_essential.dataset \
      --gene_id_to_ensembl /path/to/tokens/gene_id_to_ensembl.json \
      --output_csv background_genes_scgpt.csv

tokenise_params.json is read from alongside the tokenised dataset.

Output: CSV with a single column, gene_ensembl_id.
"""

import argparse
import json
from pathlib import Path

import pandas as pd
import pyarrow.compute as pc
from datasets import load_from_disk


def extract_background_genes(
    tokenised_data_path: Path,
    gene_id_to_ensembl_path: Path,
    special_ids: list[int],
) -> list[str]:
    """Return the sorted Ensembl IDs appearing in the tokenised dataset's genes column.

    special_ids are the <cls>/<pad>/... token ids to skip; every remaining id is
    looked up directly, so one missing from the map is a KeyError rather than a
    silently shorter background.
    """
    gene_id_to_ensembl = json.loads(gene_id_to_ensembl_path.read_text())
    special = set(special_ids)

    # Row-by-row (or bulk dataset["genes"]) access goes through HF datasets' Python
    # object formatting for every cell, which is orders of magnitude slower than
    # working on the underlying Arrow column directly: flattening a nested list
    # column and deduplicating are both vectorised C++ kernels in pyarrow that
    # never construct a Python object per token.
    dataset = load_from_disk(str(tokenised_data_path)).select_columns(["genes"])
    flat_gene_ids = dataset.data.column("genes").combine_chunks().flatten()
    unique_gene_ids = pc.unique(flat_gene_ids).to_pylist()

    return sorted(
        gene_id_to_ensembl[str(gene_id)]
        for gene_id in unique_gene_ids
        if gene_id not in special
    )


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Extract the unique gene set fed into scGPT from a tokenised dataset."
    )
    parser.add_argument(
        "--tokenised_data",
        required=True,
        help="Path to the .dataset folder produced by token_embedding/scgpt/tokenise.py.",
    )
    parser.add_argument(
        "--gene_id_to_ensembl",
        required=True,
        help="Path to gene_id_to_ensembl.json, saved alongside the tokenised dataset by tokenise.py.",
    )
    parser.add_argument("--output_csv", required=True, help="Output CSV path.")
    return parser


def main() -> None:
    args = _build_arg_parser().parse_args()
    params_path = Path(args.tokenised_data).parent / "tokenise_params.json"
    special_ids = json.loads(params_path.read_text())["special_ids"]
    genes = extract_background_genes(
        Path(args.tokenised_data), Path(args.gene_id_to_ensembl), special_ids
    )
    print(f"[extract_background] total unique genes: {len(genes):,}", flush=True)

    output_path = Path(args.output_csv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"gene_ensembl_id": genes}).to_csv(output_path, index=False)
    print(f"[extract_background] saved to {output_path}", flush=True)


if __name__ == "__main__":
    main()
