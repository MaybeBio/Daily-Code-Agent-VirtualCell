"""Tokenise a preprocessed scGPT AnnData into per-cell gene-token sequences.

Counterpart to token_embedding/geneformer/tokenise.py. It takes as input, the preprocessed h5ad from
scGPT preprocessing notebook which filter genes based on the scGPT
vocabulary, normalise them (cptt), and bin them using scGPT's preprocessor.

This script runs the scGPT tokenizer which turns each cell into a
a sequence of (gene token, binned expression value) pairs.
It uses scGPT API's `tokenize_and_pad_batch` function with `include_zero_gene=False`.
This drops genes which have zero expression and prepend <cls> token to the sequence.
Cells which have more than --max_len genes are randomly sub-sampled down to --max_len.
Every cell is "right-padded" to a common length if it has fewer than --max_len genes.

Outputs (under <output_folder>/tokens/):
  <prefix>.dataset/           HuggingFace dataset, one row per cell:
      genes    list[int]      scGPT vocab ids: <cls>, the cell's genes, <pad>
      values   list[float]    matching binned values (0 for <cls>, pad_value
                              for padding)
      cell_id, condition            condition takes after the --condition_key
                              obs values in the input h5ad file
  gene_id_to_ensembl.json     {vocab_id: ensembl_id} mapping. Used by get_token_embds
                              to label each gene token with its Ensembl id.
  tokenise_params.json        {max_len, seed, special_ids}. Json file which
                              documents the parameters used for tokenising data.

Note: This is the tokenisation stage only and runs scGPT tokenizer, not the model.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import scanpy as sc
from datasets import Dataset
from scgpt.tokenizer.gene_tokenizer import GeneVocab, tokenize_and_pad_batch


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Tokenise a preprocessed scGPT AnnData into per-cell gene-token sequences."
    )
    parser.add_argument("--dataset_name", required=True, help="Name used for logging.")
    parser.add_argument(
        "--preprocessed_h5ad",
        required=True,
        help="Preprocessed h5ad from the scGPT preprocessing notebook (has the binned layer).",
    )
    parser.add_argument(
        "--output_folder",
        required=True,
        help="Root output folder; a 'tokens/' subdirectory is created here.",
    )
    parser.add_argument(
        "--output_prefix", required=True, help="Prefix for the tokenised dataset dir."
    )
    parser.add_argument(
        "--model_dir",
        required=True,
        help="scGPT model directory containing vocab.json.",
    )
    parser.add_argument(
        "--gene_symbol_col",
        default="gene_name",
        help="var column with gene symbols matching the scGPT vocab (default: 'gene_name').",
    )
    parser.add_argument(
        "--condition_key",
        required=True,
        help=(
            "obs column with each cell's condition label, written to the dataset's "
            "'condition' column (e.g. 'gene' for K562, 'label' for Kang, 'disease' "
            "for Perez). No default, since every dataset names it differently."
        ),
    )
    parser.add_argument(
        "--max_len",
        type=int,
        default=1200,
        help=(
            "Maximum tokens per cell, including the prepended <cls>. Cells with "
            "more expressed genes are randomly sub-sampled down by scGPT's own "
            "pad_batch, as scGPT does (args.json sets trunc_by_sample). "
            "Default 1200: scGPT_human's pretraining max_seq_len, and what "
            "scgpt.tasks.embed_data uses."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=0,
        help=(
            "Seeds numpy's global RNG, which scGPT's pad_batch draws on to "
            "sub-sample over-long cells. Fixed so the tokenised dataset is "
            "reproducible."
        ),
    )
    parser.add_argument(
        "--chunk_size",
        type=int,
        default=10_000,
        help="Cells densified per chunk while streaming (default: 10000).",
    )
    return parser


def main() -> None:
    args = build_arg_parser().parse_args()

    output_folder = Path(args.output_folder)
    tokens_dir = output_folder / "tokens"
    tokens_dir.mkdir(parents=True, exist_ok=True)

    vocab_file = Path(args.model_dir) / "vocab.json"
    config_file = Path(args.model_dir) / "args.json"

    print(f"Tokenising dataset for scGPT: {args.dataset_name}", flush=True)
    adata = sc.read_h5ad(args.preprocessed_h5ad)

    # Pad with the model's own pad_value, so the padded rows written here are
    # exactly what get_token_embds feeds the model.
    with config_file.open() as f:
        pad_value = json.load(f)["pad_value"]

    vocab = GeneVocab.from_file(vocab_file)

    # Map each gene symbol in var to its scGPT vocab id;
    # var_names are Ensembl ids, hence it's not used.
    # This assumes that the preprocessing notebook has already filtered
    # the var to only include genes in the vocab.
    # If there are any missing symbols, they will be silently mapped to <pad> id
    # and not checked here.
    # If there is any duplicated symbol because multiple ensembl ids share the
    # same symbol, the first one in var will be used, and this is the responsibility
    # of the preprocessing notebook to do.
    gene_symbols = adata.var[args.gene_symbol_col].astype(str).tolist()
    gene_ids = np.array(vocab(gene_symbols), dtype=np.int64)
    ensembl_ids = adata.var_names.astype(str).tolist()
    gene_id_to_ensembl = {
        int(gene_id): ens for gene_id, ens in zip(gene_ids, ensembl_ids)
    }

    cell_ids = adata.obs_names.astype(str).tolist()
    conditions = adata.obs[args.condition_key].astype(str).tolist()

    # The preprocessing notebook writes the binned values to this layer.
    binned = adata.layers["X_binned"]
    n_cells = adata.n_obs

    # pad_batch sub-samples over-long cells using numpy's global RNG.
    # Set the seed here once for the rest of the workflow.
    np.random.seed(args.seed)

    def tokenize_cell():
        """Yield one row per cell, splitting the binned matrix into chunks."""
        for chunk_start in range(0, n_cells, args.chunk_size):
            chunk_end = min(chunk_start + args.chunk_size, n_cells)
            chunk = binned[chunk_start:chunk_end]
            if hasattr(chunk, "toarray"):
                chunk = chunk.toarray()
            chunk = np.asarray(chunk)

            # use scGPT's own tokenise + pad.
            # include_zero_gene=False keeps only expressed genes
            # (one token per (cell, gene) pair), <cls> goes in
            # front, over-long cells are sub-sampled to max_len, and
            # the chunk is padded to a common width.
            tokenised_chunk = tokenize_and_pad_batch(
                chunk,
                gene_ids,
                max_len=args.max_len,
                vocab=vocab,
                pad_token="<pad>",
                pad_value=pad_value,
                append_cls=True,
                include_zero_gene=False,
            )
            for offset in range(chunk_end - chunk_start):
                cell_index = chunk_start + offset
                yield {
                    "genes": tokenised_chunk["genes"][offset].tolist(),
                    "values": tokenised_chunk["values"][offset].tolist(),
                    "cell_id": cell_ids[cell_index],
                    "condition": conditions[cell_index],
                }

    dataset = Dataset.from_generator(tokenize_cell)
    dataset_path = tokens_dir / f"{args.output_prefix}.dataset"
    dataset.save_to_disk(str(dataset_path))

    map_path = tokens_dir / "gene_id_to_ensembl.json"
    with map_path.open("w") as f:
        json.dump({str(gene_id): ens for gene_id, ens in gene_id_to_ensembl.items()}, f)

    special_ids = sorted(
        vocab[token]
        for token in vocab.get_itos()
        if token.startswith("<") and token.endswith(">")
    )
    params_path = tokens_dir / "tokenise_params.json"
    with params_path.open("w") as f:
        json.dump(
            {"max_len": args.max_len, "seed": args.seed, "special_ids": special_ids}, f
        )

    print(f"Tokenisation complete. {len(dataset):,} cells.", flush=True)
    print(f"Tokenised dataset: {dataset_path}", flush=True)
    print(f"Gene id -> Ensembl map: {map_path}", flush=True)
    print(f"Tokenise params: {params_path}", flush=True)


if __name__ == "__main__":
    main()
