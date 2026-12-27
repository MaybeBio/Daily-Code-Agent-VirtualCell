"""Generate scGPT per-gene token embeddings for a single transformer layer.

Counterpart to token_embedding/geneformer/get_token_embds.py. Reads the tokenised dataset from
token_embedding/scgpt/tokenise.py, runs the model on batches of cells, and writes one
embedding row per (cell, gene) token to the embeddings.zarr file.

Note: scGPT's public API only returns the final layer CLS embedding, so some tricks
are needed to get the per-token embeddings from an intermediate layer.
The encode_to_layer function is a copy of scGPT's _encode function but stops at
the requested layer.

Output layout
-------------
<dest_folder>/embeddings.zarr/
  layer_{N}/embeddings              (n_tokens, embsize) float32
  metadata/cell_id                  (n_tokens,) str
  metadata/token_ensembl_id         (n_tokens,) str
  metadata/condition                (n_tokens,) str
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np
import torch
from datasets import load_from_disk
from scgpt.model import TransformerModel
from scgpt.tokenizer.gene_tokenizer import GeneVocab
from scgpt.utils import load_pretrained
from torch.utils.data import Dataset

from token_embedding.common import (
    create_embedding_store,
    embed_and_write,
    make_batch_loader,
)

SPECIAL_TOKENS = ["<pad>", "<cls>", "<eoc>"]


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate scGPT per-gene token embeddings for a single layer."
    )
    parser.add_argument(
        "--dataset_name", required=True, help="Name used for logging and metadata."
    )
    parser.add_argument(
        "--tokenised_data",
        required=True,
        help="Path to the .dataset folder produced by tokenise.py.",
    )
    parser.add_argument(
        "--dest_folder",
        required=True,
        help="Root destination folder; embeddings.zarr is created inside.",
    )
    parser.add_argument("--model_dir", required=True, help="scGPT model directory.")
    parser.add_argument(
        "--random_init",
        action="store_true",
        help=(
            "Build the model architecture from --model_dir's args.json but skip "
            "loading its pretrained weights. So the model architecture is the "
            "but the weights are not loaded."
        ),
    )
    parser.add_argument(
        "--random_init_seed",
        type=int,
        default=None,
        help="Seed for the random weight init. Required with --random_init, invalid without it.",
    )
    parser.add_argument(
        "--batch_size", type=int, required=True, help="Number of cells per batch."
    )
    parser.add_argument(
        "--layer",
        type=int,
        required=True,
        help="Transformer layer to extract (1-indexed, 1..nlayers).",
    )
    parser.add_argument(
        "--condition_key",
        default="condition",
        help=(
            "Column in the tokenised dataset holding each cell's condition label. "
            "Written to metadata/condition. Default: 'condition'. The K562 dataset "
            "tokenised before the rename calls it 'perturbed_gene_symbol'."
        ),
    )
    parser.add_argument(
        "--num_workers",
        type=int,
        default=4,
        help=(
            "DataLoader workers preparing batches while the GPU runs the previous "
            "one. Performance only -- output is identical at any value."
        ),
    )
    parser.add_argument(
        "--prefetch_factor",
        type=int,
        default=4,
        help="Batches each worker keeps ready ahead of demand. Ignored when --num_workers 0.",
    )
    parser.add_argument(
        "--device",
        choices=["auto", "cuda", "cpu"],
        default="auto",
        help="Device to run inference on.",
    )
    return parser


def resolve_device(device_arg: str) -> torch.device:
    if device_arg == "cuda":
        if not torch.cuda.is_available():
            raise RuntimeError("--device cuda requested but CUDA is not available.")
        return torch.device("cuda")
    if device_arg == "cpu":
        return torch.device("cpu")
    return torch.device("cuda" if torch.cuda.is_available() else "cpu")


def load_scgpt_model(
    model_dir: Path,
    device: torch.device,
    random_init: bool = False,
    random_init_seed: int | None = None,
) -> tuple[TransformerModel, GeneVocab, dict]:
    """Load scGPT model, its vocab, and its config.

    If random_init is set, the architecture is still built from args.json, but
    best_model.pt's pretrained weights are never loaded.
    The model will also use whatever random init TransformerModel.__init__ produces,
    seeded by random_init_seed.
    """
    vocab = GeneVocab.from_file(model_dir / "vocab.json")
    for token in SPECIAL_TOKENS:
        if token not in vocab:
            vocab.append_token(token)
    vocab.set_default_index(vocab["<pad>"])

    with (model_dir / "args.json").open() as f:
        configs = json.load(f)

    use_fast_transformer = device.type == "cuda"
    if random_init:
        torch.manual_seed(random_init_seed)
    model = TransformerModel(
        ntoken=len(vocab),
        d_model=configs["embsize"],
        nhead=configs["nheads"],
        d_hid=configs["d_hid"],
        nlayers=configs["nlayers"],
        nlayers_cls=configs.get("n_layers_cls", 3),
        n_cls=1,
        vocab=vocab,
        dropout=0.0,
        pad_token=configs["pad_token"],
        pad_value=configs["pad_value"],
        do_mvc=False,
        do_dab=False,
        use_batch_labels=False,
        use_fast_transformer=use_fast_transformer,
        fast_transformer_backend="flash",
    )
    if random_init:
        print(
            f"Random-init baseline (seed={random_init_seed}): skipping load_pretrained.",
            flush=True,
        )
    else:
        load_pretrained(
            model,
            torch.load(model_dir / "best_model.pt", map_location=device),
            verbose=False,
        )
    model.to(device)
    model.eval()
    return model, vocab, configs


def encode_to_layer(
    model: TransformerModel,
    genes: torch.Tensor,
    values: torch.Tensor,
    src_key_padding_mask: torch.Tensor,
    layer: int,
) -> torch.Tensor:
    """Run scGPT's encoder up to and including `layer`.

    This function is a modification of scGPT's _encode which generate
    an embedding by running the tokens through all transformer blocks.
    Here, we only want the embedding up until a given layer, which is
    not available in scGPT API.

    Note, this is not a pytorch hook which relies on the model's forward pass.
    Instead, we manually run the forward pass (the encoder blocks) step by step
    until the requested layer.
    This is how scGPT's _encode works, but we stop early.
    """
    gene_embs = model.encoder(genes)  # gene id -> embedding + layer norm
    total_embs = gene_embs + model.value_encoder(values)  # continuous style: sum
    # Run blocks 1..layer in order. We can't skip ahead to the target block: the
    # blocks are a chain where each one's input is the previous one's output, so
    # every earlier block has to run to produce the input the target block needs.
    # The [:layer] slice already stops there, leaving the later blocks unrun.
    for block in model.transformer_encoder.layers[:layer]:
        total_embs = block(total_embs, src_key_padding_mask=src_key_padding_mask)
    return total_embs


class _PreparedBatchDataset(Dataset):
    """Prepare the model inputs for one batch of cells.

    It reads only the tokenised dataset and the gene id -> Ensembl map.
    The idea behind this class is so the DataLoader workers (when --num_workers > 0)
    can prepare the next batch of input cells while the model (loaded on GPU)
    processes the current one.

    Each index is a whole batch, not one cell: __getitem__(i) reads cells
    [i * batch_size, (i + 1) * batch_size) from the tokenised dataset in one go
    and returns them padded and labelled. So this class also does the job of a
    collator (combining cells into a batch), and make_batch_loader is called
    with batch_size=None and no collate_fn.

    Batches come back in order (batch 0, 1, 2, ...) even with several workers,
    because this is an indexed (map-style) dataset and the DataLoader doesn't
    shuffle.
    Everything stays on the CPU here: workers are started as fresh
    processes (spawn) and do not touch the GPU.
    The GPU simply pulls a batch out of the queue while the CPU just queues more
    batches in.
    """

    def __init__(
        self,
        tokenised_data,
        batch_size: int,
        pad_id: int,
        special_ids: list[int],
        gene_id_to_ensembl: dict[int, str],
        condition_key: str,
    ) -> None:
        """Setup the class; no data is read until __getitem__.

        Args:
            tokenised_data: the Hugging Face dataset from token_embedding/scgpt/tokenise.py,
                one row per cell, with columns genes, values, cell_id and condition.
            batch_size: number of cells per batch.
            pad_id: vocab id of <pad>, used to build the attention padding mask.
            special_ids: vocab ids that are not genes (<pad>, <cls>, <eoc>).
                Their positions get no embedding row.
            gene_id_to_ensembl: scGPT vocab id -> Ensembl id, written as
                token_ensembl_id.
            condition_key: tokenised_data column holding each cell's condition
                label, written as the condition column.
        """
        self.tokenised_data = tokenised_data
        self.condition_key = condition_key
        self.batch_size = batch_size
        self.pad_id = pad_id
        self.special_ids = torch.tensor(special_ids, dtype=torch.int64)
        self.gene_id_to_ensembl = gene_id_to_ensembl

    def __len__(self) -> int:
        return math.ceil(len(self.tokenised_data) / self.batch_size)

    def __getitem__(self, idx: int) -> dict:
        """Build the batch at position idx.

        Args:
            idx: batch number, counting from 0. It counts batches, not cells:
                batch idx covers cells [idx*batch_size, (idx+1)*batch_size).

        Returns:
            A dict with the model inputs (genes, values, src_key_padding_mask),
            the `keep` mask selecting real gene tokens, and one metadata entry
            per kept token (cell_ids, token_ensembl_ids, conditions) in the same
            order `keep` selects them.
        """
        batch_start = idx * self.batch_size
        batch_end = min(batch_start + self.batch_size, len(self.tokenised_data))
        batch = self.tokenised_data[batch_start:batch_end]

        genes = torch.tensor(batch["genes"], dtype=torch.int64)
        # values store each gene's bin in that cell, 1-50.
        # bin-0 genes are never expressed.
        values = torch.tensor(batch["values"], dtype=torch.float32)
        # this marks only <pad>. <cls> stays visible to the model.
        # Needed by nn.TransformerEncoderLayer.
        src_key_padding_mask = genes.eq(self.pad_id)

        # Drop every special token (<cls>, <pad>, ...) by id, wherever it sits.
        keep = ~torch.isin(genes, self.special_ids)
        kept_tokens_per_cell = keep.sum(dim=1).numpy()

        kept_gene_ids = genes[keep].numpy()
        token_ensembl_ids = [self.gene_id_to_ensembl[int(g)] for g in kept_gene_ids]

        # One metadata entry per surviving token, so rows line up.
        cell_ids = np.repeat(batch["cell_id"], kept_tokens_per_cell).tolist()
        conditions = np.repeat(batch[self.condition_key], kept_tokens_per_cell).tolist()

        return {
            "genes": genes,
            "values": values,
            "src_key_padding_mask": src_key_padding_mask,
            "keep": keep,
            "cell_ids": cell_ids,
            "token_ensembl_ids": token_ensembl_ids,
            "conditions": conditions,
        }


def main() -> None:
    args = build_arg_parser().parse_args()

    if args.random_init_seed is not None and not args.random_init:
        raise ValueError("--random_init_seed was set but --random_init was not.")
    if args.random_init and args.random_init_seed is None:
        raise ValueError(
            "--random_init requires --random_init_seed for reproducibility."
        )

    device = resolve_device(args.device)
    model_dir = Path(args.model_dir)

    # Check --layer against the model's depth from args.json alone, so a bad
    # value fails before the model or the dataset is loaded.
    with (model_dir / "args.json").open() as f:
        n_layers = json.load(f)["nlayers"]
    if not (1 <= args.layer <= n_layers):
        raise ValueError(
            f"--layer {args.layer} is out of range. Model has {n_layers} "
            f"transformer layers (use 1..{n_layers})."
        )

    # --- Load tokenised data and the gene-id -> Ensembl map ---------------
    print("Loading tokenised dataset...", flush=True)
    tokenised = load_from_disk(args.tokenised_data)
    if args.condition_key not in tokenised.column_names:
        raise ValueError(
            f"Key '{args.condition_key}' not found in dataset columns: {tokenised.column_names}"
        )
    # tokenise.py writes the gene id -> Ensembl map next to the tokenised dataset.
    map_path = Path(args.tokenised_data).parent / "gene_id_to_ensembl.json"
    with map_path.open() as f:
        gene_id_to_ensembl = {
            int(gene_id): ens for gene_id, ens in json.load(f).items()
        }

    # The cap and its seed belong to the tokenised dataset, not to this job --
    # read them only so the finished store records what produced its rows.
    params_path = Path(args.tokenised_data).parent / "tokenise_params.json"
    with params_path.open() as f:
        tokenise_params = json.load(f)

    total_cells = len(tokenised)

    print("Loading scGPT model...", flush=True)
    model, vocab, configs = load_scgpt_model(
        model_dir, device, args.random_init, args.random_init_seed
    )
    pad_id = vocab[configs["pad_token"]]
    embsize = configs["embsize"]

    # Special tokens (<pad>, <cls>, <eoc>, ...) are excluded from the output by id,
    # mirroring how the Geneformer extractor drops every <...>-named token.
    special_ids = [
        vocab[tok]
        for tok in vocab.get_itos()
        if tok.startswith("<") and tok.endswith(">")
    ]

    # --- Create the output store -------------------------------------------
    dest_folder = Path(args.dest_folder)
    dest_folder.mkdir(parents=True, exist_ok=True)
    zarr_path = dest_folder / "embeddings.zarr"
    if zarr_path.exists():
        print(
            f"Store already exists at {zarr_path} -- discarding it and starting "
            "over (this extractor has no resume).",
            flush=True,
        )
    print(f"Creating zarr store at {zarr_path}...", flush=True)
    root = create_embedding_store(zarr_path, args.layer, embsize)
    print(
        f"Extracting all {total_cells:,} cells, layer {args.layer} of {n_layers}.",
        flush=True,
    )

    # --- Batched inference ------------------------------------------------
    dataset = _PreparedBatchDataset(
        tokenised_data=tokenised,
        batch_size=args.batch_size,
        pad_id=pad_id,
        special_ids=special_ids,
        gene_id_to_ensembl=gene_id_to_ensembl,
        condition_key=args.condition_key,
    )

    loader = make_batch_loader(dataset, args.num_workers, args.prefetch_factor)

    # --- Run inference and write out the embeddings -----------------------
    def embed_batch(prepared: dict) -> tuple[np.ndarray, dict[str, list[str]]]:
        """Run one prepared batch through scGPT and return its gene-token
        embeddings and their metadata, for embed_and_write to save."""
        genes = prepared["genes"].to(device)
        values = prepared["values"].to(device)
        src_key_padding_mask = prepared["src_key_padding_mask"].to(device)
        keep = prepared["keep"].to(device)

        # Run the encoder up to the requested layer and read out its output:
        # one embedding vector per token position. (n_cells, L, embsize).
        with torch.no_grad():
            hidden = encode_to_layer(
                model, genes, values, src_key_padding_mask, args.layer
            )

        # After generating the embeddings, drop every special token (<cls>, <pad>, ...)
        # by id using the previously calculated keep mask.
        kept_embeddings = hidden[keep].cpu().numpy()

        # check that the batch has as many embedding rows as metadata rows before
        # queing the write.
        n_tokens_batch = len(prepared["cell_ids"])
        assert kept_embeddings.shape[0] == n_tokens_batch, (
            f"This batch has {kept_embeddings.shape[0]:,} gene embeddings but "
            f"{n_tokens_batch:,} metadata rows (cell id, Ensembl id and condition). "
            "There should be exactly one metadata row per embedding row.. "
        )

        metadata = {
            "cell_id": prepared["cell_ids"],
            "token_ensembl_id": prepared["token_ensembl_ids"],
            "condition": prepared["conditions"],
        }
        return kept_embeddings, metadata

    n_batches = embed_and_write(
        loader, embed_batch, root, args.layer, progress_label=f"{total_cells:,} cells"
    )

    # Read back off the array rather than counted in this process, so the attr
    # reflects what is actually on disk.
    total_tokens = int(root[f"layer_{args.layer}/embeddings"].shape[0])

    # --- Write summary to zarr attrs --------------------------------------
    root.attrs.update(
        {
            "dataset": args.dataset_name,
            "model": "scgpt",
            "layer": args.layer,
            "cell_start": 0,
            "cell_end": total_cells,
            "total_cells_in_dataset": total_cells,
            "total_tokens": total_tokens,
            "max_len": tokenise_params["max_len"],
            "seed": tokenise_params["seed"],
            "total_batches": n_batches,
            "tokenised_data": str(Path(args.tokenised_data)),
            "n_transformer_layers": n_layers,
            "hidden_dim": embsize,
            "zarr_store": str(zarr_path),
            "random_init": args.random_init,
            "random_init_seed": args.random_init_seed,
            "completed": True,
        }
    )

    print(
        f"Done. {total_tokens:,} gene-token embeddings across {n_batches} batches "
        f"(layer {args.layer}), all {total_cells:,} cells.",
        flush=True,
    )
    print(f"Zarr store: {zarr_path}", flush=True)


if __name__ == "__main__":
    main()
