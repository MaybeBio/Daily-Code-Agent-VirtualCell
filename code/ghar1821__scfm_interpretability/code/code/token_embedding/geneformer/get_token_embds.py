"""Extract Geneformer token embeddings for a single transformer layer.

Runs the model over a tokenised dataset and writes one row per (cell, gene)
token. Only the layer named by --layer is kept; every other hidden state is
dropped straight after the forward pass, which is what keeps peak VRAM and
output size down. The output path carries the layer index, so runs for
different layers never collide.

One job covers every cell and writes the final store directly, as the scGPT
and UCE extractors do: no part stores, so nothing to merge.

Three things run concurrently, using the loop shared by all three extractors
(make_batch_loader and embed_and_write in token_embedding/common.py), because doing
them in sequence left the GPU idle most of the time (docs/DESIGN.md section 1
has the measurements):

  DataLoader workers          prepare batch N+1  -- padding, the non-special
  (--num_workers)                                   token mask, metadata
        |
  main thread                 forward pass on batch N
        |
  one background thread       appends batch N-1 to zarr, at most
  (_MAX_PENDING_WRITES)                          two batches behind

--num_workers and --prefetch_factor only affect speed here; the batch order,
and so the output, is identical whatever they are set to. That is the opposite
of train_sae's same-named options, which change the shuffle and therefore the
trained weights.

Output layout
-------------
<dest_folder>/
  embeddings.zarr/
    .zattrs                      <- run provenance, as zarr root attrs
    layer_{N}/
      embeddings    shape (n_tokens, hidden_dim), float32
    metadata/
      cell_id                    shape (n_tokens,), str
      token_ensembl_id           shape (n_tokens,), str
      condition                  shape (n_tokens,), str
"""

import argparse
import math
import pickle as pkl
from pathlib import Path

import numpy as np
import torch
from datasets import load_from_disk
from torch.nn.utils.rnn import pad_sequence
from torch.utils.data import Dataset
from transformers import BertConfig, BertForMaskedLM

from token_embedding.common import (
    METADATA_COLS,
    create_embedding_store,
    embed_and_write,
    make_batch_loader,
)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Extract token embeddings from a single Geneformer layer for a tokenised dataset."
        )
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
    parser.add_argument(
        "--model_path", required=True, help="Path to the Geneformer model directory."
    )
    parser.add_argument(
        "--random_init",
        action="store_true",
        help=(
            "Build the model architecture from --model_path's config but skip "
            "loading its pretrained weights — a same-architecture, untrained-weights "
            "baseline for downstream SAE-feature comparisons."
        ),
    )
    parser.add_argument(
        "--random_init_seed",
        type=int,
        default=None,
        help="Seed for the random weight init. Required with --random_init, invalid without it.",
    )
    parser.add_argument(
        "--token_dict_path", required=True, help="Path to token_dictionary_gc104M.pkl."
    )
    parser.add_argument(
        "--batch_size", type=int, required=True, help="Number of cells per batch."
    )
    parser.add_argument(
        "--layer",
        type=int,
        required=True,
        help=(
            "Index of the hidden state to extract. 0 = input embedding layer; "
            "1..N = transformer block outputs."
        ),
    )
    parser.add_argument(
        "--num_workers",
        type=int,
        default=4,
        help=(
            "DataLoader worker processes that prepare batches (cell selection, padding, "
            "metadata) in the background while the GPU runs the previous batch's forward "
            "pass. 0 disables this and prepares each batch in-process, as before. Pure "
            "performance knob -- does not change the output. Default: 4."
        ),
    )
    parser.add_argument(
        "--prefetch_factor",
        type=int,
        default=4,
        help="Batches each worker keeps ready ahead of demand. Ignored when num_workers is 0. Default: 4.",
    )
    parser.add_argument(
        "--cell_id_key",
        default="obs_names",
        help="Column in the tokenised dataset to use as cell identifier (default: obs_names).",
    )
    parser.add_argument(
        "--condition_key",
        default="condition",
        help=(
            "Column in the tokenised dataset holding each cell's biological group label "
            "(e.g. the perturbed gene, or ctrl/stim). Written to metadata/condition. "
            "Default: 'condition'. The K562 datasets tokenised before the refactoring used "
            "'perturbed_gene_symbol' for this column. If you are using one of those old zarr stores, "
            "use 'perturbed_gene_symbol' for this parameter."
        ),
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


def load_token_dict(token_dict_path: Path) -> dict[int, str]:
    with token_dict_path.open("rb") as f:
        token_dict = pkl.load(f)
    # token_dict is {ensembl_id: token_index}; invert to {token_index: ensembl_id}
    return {v: k for k, v in token_dict.items()}


class _PreparedBatchDataset(Dataset):
    """Builds one forward-pass-ready batch per index.

    Everything here -- cell selection, padding, the non-special-token mask,
    and the three metadata columns -- only depends on the tokenised dataset
    and the token dictionary, never on the model's output. So none of it
    needs to happen on the same thread as the GPU forward pass; when
    num_workers > 0, a DataLoader runs __getitem__ in background worker
    processes, preparing batch N+1 while the GPU is still busy with batch N.

    Each index is a whole batch, not one cell: __getitem__(i) reads cells
    [i * batch_size, (i + 1) * batch_size) from the tokenised dataset in one go
    and returns them padded and labelled. So this class also does the job of a
    collator (combining cells into a batch), and make_batch_loader is called
    with batch_size=None and no collate_fn.

    A map-style Dataset (not IterableDataset) so a plain, non-shuffled
    DataLoader delivers batches in strict index order even across multiple
    workers -- unlike train_sae's ActivationBuffer, which deliberately
    shuffles for training, extraction here must preserve the same batch
    order the old single-threaded loop produced.

    __getitem__ must never touch CUDA: the model is already on the GPU
    before this dataset's DataLoader is created, and forking worker
    processes from a CUDA-initialised parent is a documented PyTorch hazard
    even if the worker itself stays off the GPU. The caller uses
    multiprocessing_context="spawn" to sidestep it entirely.
    """

    def __init__(
        self,
        tokenised_data,
        batch_size: int,
        pad_token_index: int,
        special_token_indices: list[int],
        token_dict: dict[int, str],
        cell_id_key: str,
        condition_key: str,
    ) -> None:
        """Store what each batch needs; no data is read until __getitem__.

        Args:
            tokenised_data: the Hugging Face dataset from token_embedding/geneformer/tokenise.py,
                one row per cell with an input_ids column of Geneformer token ids.
            batch_size: cells per batch.
            pad_token_index: token id used to right-pad shorter cells.
            special_token_indices: token ids that are not genes (e.g. <cls>,
                <eos>, <pad>). Their positions get no embedding row.
            token_dict: token id -> Ensembl id, written as token_ensembl_id.
            cell_id_key: tokenised_data column holding the cell id (obs_names).
            condition_key: tokenised_data column holding each cell's condition
                label, written as the condition column.
        """
        self.tokenised_data = tokenised_data
        self.batch_size = batch_size
        self.pad_token_index = pad_token_index
        self.special_token_set = set(special_token_indices)
        self.special_tokens_tensor = torch.tensor(special_token_indices)
        self.token_dict = token_dict
        self.cell_id_key = cell_id_key
        self.condition_key = condition_key
        # special_token_set and special_tokens_tensor hold the same ids in two
        # forms on purpose: the per-token metadata loop below does Python
        # membership tests, while the mask needs a tensor for torch.isin.
        # Converting either way per batch would cost more than storing both.

    def __len__(self) -> int:
        return math.ceil(len(self.tokenised_data) / self.batch_size)

    def __getitem__(self, idx: int) -> dict:
        """Build the batch at position idx.

        Args:
            idx: batch number, counting from 0. It counts batches, not cells:
                batch idx covers cells [idx*batch_size, ...), which is why
                __len__ divides the number of cells by batch_size.

        Returns:
            The dict below, which is the whole contract with the main loop:
            input_ids_padded         (cells in batch, max_len) token ids, right-padded
            attention_mask           1 on real tokens, 0 on padding
            non_special_mask         True on gene tokens only -- what selects
                                     the rows that get written
            cell_ids, token_ensembl_ids, conditions
                                     one entry per gene token, already flat and
                                     in the same order the mask selects
        """
        batch_start = idx * self.batch_size
        batch_end = min(batch_start + self.batch_size, len(self.tokenised_data))
        batch = self.tokenised_data.select(range(batch_start, batch_end))

        input_ids_list = [torch.tensor(ids) for ids in batch["input_ids"]]
        input_ids_padded = pad_sequence(
            input_ids_list, batch_first=True, padding_value=self.pad_token_index
        )
        attention_mask = (input_ids_padded != self.pad_token_index).long()
        non_special_mask = ~torch.isin(input_ids_padded, self.special_tokens_tensor)

        # Build metadata. Depends only on input_ids_padded/batch, computed
        # here rather than back in the GPU-adjacent main loop -- this
        # per-token Python loop is the single biggest CPU cost per batch.
        cell_ids: list[str] = []
        token_ensembl_ids: list[str] = []
        conditions: list[str] = []

        for row_idx, input_id_row in enumerate(input_ids_padded):
            cell_id = batch[row_idx][self.cell_id_key]
            condition = batch[row_idx][self.condition_key]
            for token_idx in input_id_row:
                token_idx_int = token_idx.item()
                if token_idx_int not in self.special_token_set:
                    cell_ids.append(cell_id)
                    token_ensembl_ids.append(self.token_dict[token_idx_int])
                    conditions.append(condition)

        return {
            "input_ids_padded": input_ids_padded,
            "attention_mask": attention_mask,
            "non_special_mask": non_special_mask,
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

    model_path = Path(args.model_path)
    if not model_path.exists():
        raise FileNotFoundError(f"model_path not found: {model_path}")

    # Check --layer against the model's depth from its config alone, so a bad
    # value fails before the weights are loaded.
    config = BertConfig.from_pretrained(
        str(model_path), output_hidden_states=True, output_attentions=False
    )
    n_layers = config.num_hidden_layers
    hidden_dim = config.hidden_size
    total_hidden = (
        n_layers + 1
    )  # index 0 = input embedding; 1..n_layers = transformer blocks

    if not (0 <= args.layer < total_hidden):
        raise ValueError(
            f"--layer {args.layer} is out of range. "
            f"Model has {total_hidden} hidden states (0 to {total_hidden - 1})."
        )

    # --- Load token dictionary --------------------------------------------
    token_dict_path = Path(args.token_dict_path)
    if not token_dict_path.exists():
        raise FileNotFoundError(f"token_dict_path not found: {token_dict_path}")
    print("Loading token dictionary...", flush=True)
    token_dict = load_token_dict(token_dict_path)

    special_tokens = [
        v for v in token_dict.values() if v.startswith("<") and v.endswith(">")
    ]
    special_token_indices = [
        idx for idx, name in token_dict.items() if name in special_tokens
    ]
    print(f"Special tokens (excluded from output): {special_tokens}", flush=True)

    pad_token_indices = [idx for idx, name in token_dict.items() if name == "<pad>"]
    if len(pad_token_indices) != 1:
        raise ValueError("Expected exactly one <pad> token in dictionary.")
    pad_token_index = pad_token_indices[0]

    # --- Load tokenised dataset -------------------------------------------
    # load_from_disk memory-maps the dataset, so checking its columns is cheap
    # and a wrong key fails before the model loads.
    print("Loading tokenised dataset...", flush=True)
    tokenised_data = load_from_disk(args.tokenised_data)

    for key in [args.cell_id_key, args.condition_key]:
        if key not in tokenised_data.column_names:
            raise ValueError(
                f"Key '{key}' not found in dataset columns: {tokenised_data.column_names}"
            )

    total_cells = len(tokenised_data)
    print(f"Processing all {total_cells:,} cells.", flush=True)

    # --- Load model -------------------------------------------------------
    print("Loading Geneformer model...", flush=True)
    if args.random_init:
        print(
            f"Random-init baseline (seed={args.random_init_seed}): skipping pretrained weights.",
            flush=True,
        )
        torch.manual_seed(args.random_init_seed)
        model = BertForMaskedLM(config)
    else:
        model = BertForMaskedLM.from_pretrained(str(model_path), config=config)
    model = model.to(device)
    model.eval()

    layer_desc = (
        "input embedding (before transformer blocks)"
        if args.layer == 0
        else f"transformer block {args.layer} output"
    )
    print(
        f"Model has {n_layers} transformer layers "
        f"({total_hidden} hidden states including embedding layer), "
        f"hidden_dim={hidden_dim}.",
        flush=True,
    )
    print(f"Extracting layer {args.layer}: {layer_desc}", flush=True)

    # --- Create zarr store ------------------------------------------------
    dest_folder = Path(args.dest_folder)
    dest_folder.mkdir(parents=True, exist_ok=True)
    zarr_path = dest_folder / "embeddings.zarr"
    print(f"Creating zarr store at {zarr_path}...", flush=True)
    root = create_embedding_store(zarr_path, args.layer, hidden_dim)

    # --- Batch inference --------------------------------------------------
    # Cell selection, padding, and metadata-building move into this dataset
    # so a DataLoader can prepare batch N+1 in the background while the GPU
    # is still on batch N -- see _PreparedBatchDataset's docstring.
    dataset = _PreparedBatchDataset(
        tokenised_data=tokenised_data,
        batch_size=args.batch_size,
        pad_token_index=pad_token_index,
        special_token_indices=special_token_indices,
        token_dict=token_dict,
        cell_id_key=args.cell_id_key,
        condition_key=args.condition_key,
    )

    loader = make_batch_loader(dataset, args.num_workers, args.prefetch_factor)

    def embed_batch(prepared: dict) -> tuple[np.ndarray, dict[str, list[str]]]:
        """Run one prepared batch through Geneformer and return its gene-token
        embeddings and their metadata, for embed_and_write to save."""
        input_ids_padded = prepared["input_ids_padded"].to(device)
        attention_mask = prepared["attention_mask"].to(device)
        non_special_mask = prepared["non_special_mask"].to(device)

        with torch.no_grad():
            # note, output_hidden_states=True returns tuple containing all layers, including the embedding layer at index 0.
            # Thus, if a model has 18 transformer layers, the tuple will have 19 elements.
            # Index 0 will be embedding layer output.
            # Index 1..18 will be transformer layer outputs, with 18 as the final layer.
            outputs = model(input_ids=input_ids_padded, attention_mask=attention_mask)

        # Extract only the requested layer; discard the rest immediately, so the
        # other layers' hidden states don't sit in GPU memory during the copy below.
        hidden_state = outputs.hidden_states[args.layer]
        del outputs

        # Keep only the gene tokens, and move them to the CPU.
        embeddings = hidden_state[non_special_mask].cpu().numpy()

        n_metadata_rows = len(prepared["cell_ids"])
        assert embeddings.shape[0] == n_metadata_rows, (
            f"This batch has {embeddings.shape[0]:,} gene embeddings but "
            f"{n_metadata_rows:,} metadata rows (cell id, Ensembl id and condition). "
            "There should be exactly one metadata row per embedding."
        )

        metadata = {
            "cell_id": prepared["cell_ids"],
            "token_ensembl_id": prepared["token_ensembl_ids"],
            "condition": prepared["conditions"],
        }
        return embeddings, metadata

    n_batches = embed_and_write(
        loader,
        embed_batch,
        root,
        args.layer,
        progress_label=f"Layer {args.layer}: {total_cells:,} cells",
    )

    # Read the row count back from the store, so the attr reflects what was written.
    total_tokens = int(root[f"layer_{args.layer}/embeddings"].shape[0])

    # --- Write summary to zarr attrs --------------------------------------
    root.attrs.update(
        {
            "dataset": args.dataset_name,
            "layer": args.layer,
            "layer_description": layer_desc,
            "total_cells_in_dataset": total_cells,
            "total_tokens": total_tokens,
            "total_batches": n_batches,
            "tokenised_data": str(Path(args.tokenised_data)),
            "n_transformer_layers": n_layers,
            "hidden_dim": hidden_dim,
            "zarr_store": str(zarr_path),
            "metadata_columns": METADATA_COLS,
            "random_init": args.random_init,
            "random_init_seed": args.random_init_seed,
            "completed": True,
        }
    )

    print("Done.", flush=True)
    print(
        f"Summary: {total_tokens:,} gene-token embeddings across {n_batches} batches "
        f"(layer {args.layer}), {total_cells:,} cells.",
        flush=True,
    )
    print(f"Zarr store: {zarr_path}", flush=True)


if __name__ == "__main__":
    main()
