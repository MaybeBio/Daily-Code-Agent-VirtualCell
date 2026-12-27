"""Extract the unique gene set fed into Geneformer from a tokenised dataset.

The ORA background gene universe should be the genes the model actually saw.
Geneformer's TranscriptomeTokenizer decides, at tokenisation time, which genes
make it into each cell's input_ids sequence (rank-value encoding, truncated to
the model's input size); get_token_embds.py then embeds those input_ids
unchanged (batching only adds padding, which is masked out before genes are
recorded — see get_token_embds.py's non_special_mask). So the tokenised
dataset's input_ids is exactly the set of tokens the model is fed, and the
background can be built right after tokenise.py runs, without waiting on the
(GPU, per-layer) embedding step.

Run this once per dataset; interpret_sae/judge_feature_annotation/run_pathway_analysis.py
(--background_csv) reuses the saved gene list across as many ORA runs as
needed.

Usage:
  python -m extract_background_genes.geneformer \
      --tokenised_data /path/to/tokens/k562_essential.dataset \
      --token_dict_path /path/to/token_dictionary_gc104M.pkl \
      --output_csv background_genes_geneformer.csv

Output: CSV with a single column, gene_ensembl_id.
"""

import argparse
import pickle
from pathlib import Path

import pandas as pd
import pyarrow.compute as pc
from datasets import load_from_disk


def load_token_dict(token_dict_path: Path) -> dict[int, str]:
    with token_dict_path.open("rb") as f:
        token_dict = pickle.load(f)
    # token_dict is {ensembl_id: token_index}; invert to {token_index: ensembl_id}
    return {v: k for k, v in token_dict.items()}


def extract_background_genes(tokenised_data_path: Path, token_dict_path: Path) -> list[str]:
    """Return the sorted Ensembl IDs appearing in the tokenised dataset's input_ids."""
    token_dict = load_token_dict(token_dict_path)
    special_token_indices = {
        idx for idx, name in token_dict.items() if name.startswith("<") and name.endswith(">")
    }

    # Row-by-row (or bulk dataset["input_ids"]) access goes through HF datasets'
    # Python object formatting for every cell, which is orders of magnitude slower
    # than working on the underlying Arrow column directly: flattening a nested
    # list column and deduplicating are both vectorised C++ kernels in pyarrow
    # that never construct a Python object per token.
    dataset = load_from_disk(str(tokenised_data_path)).select_columns(["input_ids"])
    flat_token_indices = dataset.data.column("input_ids").combine_chunks().flatten()
    unique_token_indices = set(pc.unique(flat_token_indices).to_pylist())

    gene_token_indices = unique_token_indices - special_token_indices
    return sorted(token_dict[idx] for idx in gene_token_indices)


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Extract the unique gene set fed into Geneformer from a tokenised dataset."
    )
    parser.add_argument(
        "--tokenised_data", required=True, help="Path to the .dataset folder produced by tokenise.py."
    )
    parser.add_argument("--token_dict_path", required=True, help="Path to token_dictionary_gc104M.pkl.")
    parser.add_argument("--output_csv", required=True, help="Output CSV path.")
    return parser


def main() -> None:
    args = _build_arg_parser().parse_args()
    genes = extract_background_genes(Path(args.tokenised_data), Path(args.token_dict_path))
    print(f"[extract_background] total unique genes: {len(genes):,}", flush=True)

    output_path = Path(args.output_csv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"gene_ensembl_id": genes}).to_csv(output_path, index=False)
    print(f"[extract_background] saved to {output_path}", flush=True)


if __name__ == "__main__":
    main()
