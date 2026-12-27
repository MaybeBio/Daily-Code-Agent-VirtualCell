"""Stage 1: run the SAE over token embeddings and sum its activations per cell.

The aim of this script is to generate (per feature):
1. For each cell, the sums and counts of the SAE's activations
2. For each gene, how many of its tokens activated the feature, and the summed
   activation score of those tokens.

It does this by running the embeddings.zarr through the SAE in batches, and
accumulating the sums and counts.

The script is meant to be run as an array job, with each task taking a contiguous slice of the token rows.
The output of this script is a set of files in output_dir/activation_parts/part_K/, one per array job.
It will be fed to merge_and_score.py (Stage 2) and then build_gene_sets.py
(Stage 3).
Stage 3 needs the dataset-wide feature max that Stage 2 builds
from every task's feature_max.npy.

The activation scores are stored raw.
Stage 2 will do the normalisation as required.

OUTPUTS (output_dir/activation_parts/part_K/)
  cell_ids.npy       (n_task_cells,)                  cell IDs processed by this task
  cell_perturbed.npy (n_task_cells,)                  each cell's condition
                                                      (biological group) label
  cell_sum.npy       (n_task_cells, n_sae_features)   float32, sum of raw activations
  cell_count.npy     (n_task_cells, n_sae_features)   int32, number of tokens that fired
  feature_max.npy    (n_sae_features,)                float32, largest raw activation
                                                      in this slice
  gene_stats.npz     gene_ids, gene_token_count (tokens of each gene in this slice),
                     and one entry per (feature, gene) pair with an active token:
                     feature, gene, n_active_tokens, activation_sum (raw)

SCRAMBLED-LABEL CONTROL (--scramble_seed)
Each token's cell ID, gene and condition "scrambled" (permuted) in that
they are all taken from the metadata from another row.
Because this script is meant to be run as a parallel array job, what it does it
builds a random permutations of the indices, pick the slice that matches the task's job_index,
and reads the metadata from those rows instead of the original ones.
Because the seeds are set the same across all tasks, the tasks agree on the same permutation
and use every row exactly once.
"""

import argparse
import json
import math
from pathlib import Path

import dictionary_learning.utils as dl_utils
import numpy as np
import torch
import zarr
from tqdm import tqdm

_BATCH_SIZE = 16_384


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Aggregate SAE activations to per-cell sums, counts and gene counts."
    )
    parser.add_argument(
        "--zarr_store",
        required=True,
        help="Path to the embeddings.zarr written by the model's get_token_embds.py.",
    )
    parser.add_argument(
        "--layer",
        type=int,
        required=True,
        help="Layer to read (layer_{layer}/embeddings).",
    )
    parser.add_argument(
        "--ae_path", required=True, help="Trained SAE directory (trainer_N folder)."
    )
    parser.add_argument(
        "--output_dir", required=True, help="Pipeline output directory."
    )
    parser.add_argument(
        "--job_index", type=int, required=True, help="Array index (0-based)."
    )
    parser.add_argument("--n_jobs", type=int, required=True, help="Total array jobs.")
    parser.add_argument(
        "--batch_size",
        type=int,
        default=_BATCH_SIZE,
        help=(
            "Number of token rows (one row per gene token, not per cell) read from "
            "embeddings.zarr and passed through the SAE at once. Lower it if a task "
            f"runs out of GPU memory. Default: {_BATCH_SIZE}."
        ),
    )
    parser.add_argument(
        "--device", default="cuda", help="Device for SAE inference (default: cuda)."
    )
    parser.add_argument(
        "--scramble_seed",
        type=int,
        default=None,
        help=(
            "Negative control: shuffle which metadata row each activation is labelled "
            "with, across the whole dataset. Omit for a real run. Point --output_dir at "
            "a separate root."
        ),
    )
    return parser


def infer_row_range(n_total_rows: int, job_index: int, n_jobs: int) -> tuple[int, int]:
    """Infer row range for a given task based on the total number of rows and the task's index.
    This will return the start and the end row (exclusive) for the given job_index.
    """
    if n_jobs < 1:
        raise ValueError(f"n_jobs must be at least 1, got {n_jobs}")
    if not 0 <= job_index < n_jobs:
        raise ValueError(f"job_index {job_index} out of range for n_jobs={n_jobs}")
    if n_jobs > n_total_rows:
        raise ValueError(
            f"n_jobs={n_jobs} exceeds the {n_total_rows:,} rows available; "
            "a task would be empty."
        )
    start_row = math.floor(job_index * n_total_rows / n_jobs)
    end_row = math.floor((job_index + 1) * n_total_rows / n_jobs)
    return start_row, end_row


def add_batch_to_cell_totals(
    batch_activations: torch.Tensor,
    cell_index_per_token: np.ndarray,
    activation_sum_per_cell: torch.Tensor,
    n_active_tokens_per_cell: torch.Tensor,
) -> None:
    """Add one batch of tokens' activation scores to each cell's running totals in place.

    A token is active for a feature when its activation is > 0.
    Assumption: SAE uses ReLU, so activations are never negative.

    Args:
        batch_activations: (tokens in batch, SAE features) SAE activations
            for a batch of tokens.
        cell_index_per_token: (tokens in batch,) the index of each token's cell
            in the task's unique cell list.
        activation_sum_per_cell: (cells in task, SAE features). Storage for
            each cell's activation score sum over all of its tokens (in the batches
            processed in this task).
            This is what is updated in place by this function.
        n_active_tokens_per_cell: (cells in task, SAE features). Storage for
            how many active tokens each cell has for each feature.
            This is what is updated in place.

    Returns:
        None. See Args for the arrays updated in place.
    """
    cell_index_per_token = torch.from_numpy(cell_index_per_token.astype(np.int64)).to(
        device=batch_activations.device
    )
    is_token_active_on_feature = batch_activations > 0

    # index_add_ adds row i of source into row index[i] of the table.
    # Here index[i] is the index of token i's cell in the task's unique cell list.
    activation_sum_per_cell.index_add_(
        dim=0, index=cell_index_per_token, source=batch_activations
    )
    n_active_tokens_per_cell.index_add_(
        dim=0,
        index=cell_index_per_token,
        source=is_token_active_on_feature.to(dtype=batch_activations.dtype),
    )


def add_batch_to_gene_totals(
    batch_activations: torch.Tensor,
    gene_index_per_token: np.ndarray,
    activation_sum_per_gene: np.ndarray,
    n_active_tokens_per_gene: np.ndarray,
) -> None:
    """Add one batch of tokens' activation scores to each gene's running totals in place.

    A token is active for a feature when its activation is > 0.
    Only active tokens are added.
    Stage 3 divides the sum by the count to get each gene's mean activation
    on each feature.
    Assumption: SAE uses ReLU, so activations are never negative.

    Args:
        batch_activations: (tokens in batch, SAE features) SAE activations
            for a batch of tokens.
        gene_index_per_token: (tokens in batch,) the index of each token's gene
            in the task's unique gene list.
        activation_sum_per_gene: (SAE features, genes in task). Storage for
            each gene's activation score sum over its active tokens, per feature
            (in the batches processed in this task).
            This is what is updated in place by this function.
        n_active_tokens_per_gene: (SAE features, genes in task). Storage for
            how many active tokens each gene has for each feature.
            This is what is updated in place.

    Returns:
        None. See Args for the arrays updated in place.
    """
    # One entry per active (token, feature) pair.
    active_token_indices, active_feature_indices = (batch_activations > 0).nonzero(
        as_tuple=True
    )
    active_gene_indices = torch.from_numpy(
        gene_index_per_token[active_token_indices.cpu().numpy()].astype(np.int64)
    )
    active_feature_indices = active_feature_indices.cpu()
    active_values = batch_activations[
        active_token_indices, active_feature_indices
    ].cpu()

    # The tables are NumPy arrays. torch.from_numpy shares their memory, so
    # writing into the tensor writes into the array. index_put_ with
    # accumulate=True adds each value at its (feature, gene) position, adding up
    # repeats instead of overwriting them.
    torch.from_numpy(activation_sum_per_gene).index_put_(
        indices=(active_feature_indices, active_gene_indices),
        values=active_values,
        accumulate=True,
    )
    torch.from_numpy(n_active_tokens_per_gene).index_put_(
        indices=(active_feature_indices, active_gene_indices),
        values=torch.ones(size=(len(active_values),), dtype=torch.int32),
        accumulate=True,
    )


def shuffled_row_order(seed: int, n_rows: int) -> np.ndarray:
    """Shuffle the row indices of the dataset

    The idea is you take all the indices in the dataset, put
    them in an array, and shuffle them with a fixed seed.
    That way, if the seed is set, all tasks will give out the
    same shuffled array, and each task can then just take its
    own slice.
    """
    row_index_dtype = np.int32 if n_rows <= np.iinfo(np.int32).max else np.int64

    shuffled_row_indices = np.arange(stop=n_rows, dtype=row_index_dtype)
    np.random.default_rng(seed=seed).shuffle(x=shuffled_row_indices)
    return shuffled_row_indices


def extract_labels(
    metadata_column, row_indices: np.ndarray, rows_per_read: int = 5_000_000
) -> np.ndarray:
    """Read a metadata column at the given set of row indices.

    For scrambled run, `row_indices` is unsorted and can spread across the dataset.
    Rather than using one scattered read per index, the function reads the column in
    contiguous blocks of `rows_per_read` rows and keeps the values at the indices it
    needs. Blocks holding none of them are skipped. The values are returned in the
    same order as `row_indices`, so labels[i] is the value at row_indices[i].

    .astype(object): zarr's "str" dtype loads as NumPy 2.0's StringDType, which
    segfaults in np.unique on fancy-indexed arrays elsewhere in this pipeline.
    """
    labels = np.empty(len(row_indices), dtype=object)
    # Sort the row indices in ascending order, but remember where each one
    # originally belongs: sorted_row_indices[k] came from position
    # original_position_of_sorted[k] in row_indices.
    original_position_of_sorted = np.argsort(a=row_indices, kind="stable")
    sorted_row_indices = row_indices[original_position_of_sorted]

    # n_found counts how many of sorted_row_indices have been read so far. The
    # ones still to read start at sorted_row_indices[n_found].
    n_found = 0
    n_column_rows = metadata_column.shape[0]
    for block_start in range(0, n_column_rows, rows_per_read):
        block_end = min(block_start + rows_per_read, n_column_rows)
        # Which of the wanted indices fall inside this block.
        n_found_after_block = np.searchsorted(
            a=sorted_row_indices, v=block_end, side="left"
        )
        if n_found_after_block == n_found:
            continue
        wanted_rows_in_block = sorted_row_indices[n_found:n_found_after_block]
        block_values = np.asarray(metadata_column[block_start:block_end]).astype(object)
        labels[original_position_of_sorted[n_found:n_found_after_block]] = block_values[
            wanted_rows_in_block - block_start
        ]
        n_found = n_found_after_block
        if n_found == len(sorted_row_indices):
            break

    if n_found != len(sorted_row_indices):
        raise ValueError(
            f"{len(sorted_row_indices) - n_found} requested indices lie beyond the "
            f"column's {n_column_rows:,} rows."
        )
    return labels


def _read_labels(metadata_column, start_row: int, end_row: int) -> np.ndarray:
    """Read a metadata column for a contiguous row range as object-dtype strings.

    .astype(object): zarr's "str" dtype loads as NumPy 2.0's StringDType, which
    segfaults in np.unique on fancy-indexed arrays elsewhere in this pipeline.
    """
    return np.asarray(metadata_column[start_row:end_row]).astype(object)


def _infer_condition_column(zarr_root: zarr.Group):
    """Return the store's per-token condition-label column.

    The fallback is only here for backwards compatibility. Stores written before
    the label was renamed (the existing K562 layers) call the column
    "perturbed_gene_symbol" instead of "condition", with the same values. Those
    stores are read through the old name, with a message saying so. Once no
    pre-rename store is in use, this fallback can be removed.

    Args:
        zarr_root: the opened embeddings.zarr root group.

    Returns:
        The zarr array metadata/condition, or metadata/perturbed_gene_symbol for
        a store written before the rename. One string per token.
    """
    if "condition" in zarr_root["metadata"]:
        return zarr_root["metadata/condition"]
    print(
        "  zarr store predates the condition rename; reading metadata/perturbed_gene_symbol",
        flush=True,
    )
    return zarr_root["metadata/perturbed_gene_symbol"]


def main() -> None:
    args = _build_arg_parser().parse_args()

    output_dir = Path(args.output_dir)
    part_output_dir = output_dir / "activation_parts" / f"part_{args.job_index}"
    part_output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Loading SAE from {args.ae_path}...", flush=True)
    sae, _ = dl_utils.load_dictionary(base_path=args.ae_path, device=args.device)
    sae = sae.to(dtype=torch.float32)
    n_sae_features = sae.dict_size
    print(f"  {n_sae_features} SAE features", flush=True)

    zarr_root = zarr.open_group(store=args.zarr_store, mode="r")
    token_embeddings = zarr_root[f"layer_{args.layer}/embeddings"]
    n_total_rows = token_embeddings.shape[0]
    task_start_row, task_end_row = infer_row_range(
        n_total_rows=n_total_rows, job_index=args.job_index, n_jobs=args.n_jobs
    )
    n_task_rows = task_end_row - task_start_row
    print(
        f"Job {args.job_index}/{args.n_jobs}: rows [{task_start_row:,}, "
        f"{task_end_row:,}) of {n_total_rows:,} ({n_task_rows:,} rows, "
        f"hidden_dim={token_embeddings.shape[1]})",
        flush=True,
    )
    if args.scramble_seed is None:
        cell_id_per_token = _read_labels(
            metadata_column=zarr_root["metadata/cell_id"],
            start_row=task_start_row,
            end_row=task_end_row,
        )
        gene_id_per_token = _read_labels(
            metadata_column=zarr_root["metadata/token_ensembl_id"],
            start_row=task_start_row,
            end_row=task_end_row,
        )
        condition_per_token = _read_labels(
            metadata_column=_infer_condition_column(zarr_root=zarr_root),
            start_row=task_start_row,
            end_row=task_end_row,
        )
    else:
        # Scrambled control.
        # shuffle the index of the metadata, then take a slice
        # for this task only.
        label_indices = shuffled_row_order(
            seed=args.scramble_seed, n_rows=n_total_rows
        )[task_start_row:task_end_row]
        print(
            f"Scrambled control (seed {args.scramble_seed})",
            flush=True,
        )
        # One order for all three columns, so a token's labels stay together and each
        # cell keeps a single condition label.
        cell_id_per_token = extract_labels(
            metadata_column=zarr_root["metadata/cell_id"], row_indices=label_indices
        )
        gene_id_per_token = extract_labels(
            metadata_column=zarr_root["metadata/token_ensembl_id"],
            row_indices=label_indices,
        )
        condition_per_token = extract_labels(
            metadata_column=_infer_condition_column(zarr_root=zarr_root),
            row_indices=label_indices,
        )

    # unique() here will yield unique values but also return back the array
    # as the index of those unique values.
    # return_index also gives the position of each cell's first token.
    unique_cell_ids, first_idx_of_each_cell, cell_index_per_token = np.unique(
        ar=cell_id_per_token, return_index=True, return_inverse=True
    )
    unique_gene_ids, gene_index_per_token = np.unique(
        ar=gene_id_per_token, return_inverse=True
    )
    # Each cell has exactly one condition. Thus, to infer the condition label
    # for each cell, we can just take the condition label of the very first occurrence
    # of the cell.
    condition_per_cell = condition_per_token[first_idx_of_each_cell]
    n_cells = len(unique_cell_ids)
    n_genes = len(unique_gene_ids)
    print(
        f"  {n_cells:,} distinct cells, {n_genes:,} distinct genes",
        flush=True,
    )

    # define all the storage arrays for the sums and counts, and the max per feature.
    device = torch.device(args.device)
    activation_sum_per_cell = torch.zeros(
        size=(n_cells, n_sae_features), dtype=torch.float32, device=device
    )
    n_active_tokens_per_cell = torch.zeros(
        size=(n_cells, n_sae_features), dtype=torch.float32, device=device
    )
    max_activation_per_feature = torch.zeros(
        size=(n_sae_features,), dtype=torch.float32, device=device
    )
    n_active_tokens_per_gene = np.zeros(shape=(n_sae_features, n_genes), dtype=np.int32)
    activation_sum_per_gene = np.zeros(
        shape=(n_sae_features, n_genes), dtype=np.float32
    )

    # start forward passes over the token embeddings. batch_start and
    # batch_end count from this task's first row, so they index the
    # per-token arrays above directly.
    n_batches = math.ceil(n_task_rows / args.batch_size)
    for batch_start in tqdm(
        iterable=range(0, n_task_rows, args.batch_size), total=n_batches, unit="batch"
    ):
        batch_end = min(batch_start + args.batch_size, n_task_rows)
        batch_embeddings = torch.from_numpy(
            np.asarray(
                token_embeddings[
                    task_start_row + batch_start : task_start_row + batch_end
                ]
            )
        ).to(device=device)

        with torch.no_grad():
            _, batch_activations = sae(x=batch_embeddings, output_features=True)

        # Update the running counts, totals, and max
        # using this batch's sae features.
        torch.maximum(
            input=max_activation_per_feature,
            other=batch_activations.max(dim=0).values,
            out=max_activation_per_feature,
        )

        # This updates the cell based running totals and counts in place.
        add_batch_to_cell_totals(
            batch_activations=batch_activations,
            cell_index_per_token=cell_index_per_token[batch_start:batch_end],
            activation_sum_per_cell=activation_sum_per_cell,
            n_active_tokens_per_cell=n_active_tokens_per_cell,
        )

        # This updates the gene based running totals and counts in place.
        add_batch_to_gene_totals(
            batch_activations=batch_activations,
            gene_index_per_token=gene_index_per_token[batch_start:batch_end],
            activation_sum_per_gene=activation_sum_per_gene,
            n_active_tokens_per_gene=n_active_tokens_per_gene,
        )
        del batch_embeddings, batch_activations

    np.save(file=part_output_dir / "cell_ids.npy", arr=unique_cell_ids)
    np.save(file=part_output_dir / "cell_perturbed.npy", arr=condition_per_cell)
    np.save(
        file=part_output_dir / "cell_sum.npy",
        arr=activation_sum_per_cell.cpu().numpy(),
    )

    np.save(
        file=part_output_dir / "cell_count.npy",
        arr=n_active_tokens_per_cell.to(dtype=torch.int32).cpu().numpy(),
    )
    np.save(
        file=part_output_dir / "feature_max.npy",
        arr=max_activation_per_feature.cpu().numpy(),
    )

    if args.scramble_seed is not None:
        # Provenance for the control. The seed alone reproduces the run, but recording
        # the task count and a checksum of this task's label indices makes it verifiable
        # that a rerun really did reproduce it.
        (part_output_dir / "scramble.json").write_text(
            json.dumps(
                {
                    "scramble_seed": args.scramble_seed,
                    "job_index": args.job_index,
                    "n_jobs": args.n_jobs,
                    "n_rows_total": int(n_total_rows),
                    "label_rows_checksum": int(
                        np.asarray(label_indices, dtype=np.int64).sum()
                    ),
                    "label_rows_first": int(label_indices[0]),
                    "label_rows_last": int(label_indices[-1]),
                },
                indent=2,
            )
        )

    # Written last: the submit scripts take its presence to mean the task finished.
    # Only (feature, gene) pairs with at least one active token are stored, as
    # parallel arrays; gene indexes into gene_ids.
    active_pair_feature_indices, active_pair_gene_indices = np.nonzero(
        n_active_tokens_per_gene
    )
    np.savez(
        file=part_output_dir / "gene_stats.npz",
        gene_ids=unique_gene_ids.astype(str),
        gene_token_count=np.bincount(gene_index_per_token, minlength=n_genes),
        feature=active_pair_feature_indices.astype(np.int32),
        gene=active_pair_gene_indices.astype(np.int32),
        n_active_tokens=n_active_tokens_per_gene[
            active_pair_feature_indices, active_pair_gene_indices
        ],
        activation_sum=activation_sum_per_gene[
            active_pair_feature_indices, active_pair_gene_indices
        ],
    )

    print(
        f"Saved → {part_output_dir}\n"
        f"  cells={n_cells:,}  features={n_sae_features:,}  "
        f"(feature, gene) entries={len(active_pair_feature_indices):,}",
        flush=True,
    )


if __name__ == "__main__":
    main()
