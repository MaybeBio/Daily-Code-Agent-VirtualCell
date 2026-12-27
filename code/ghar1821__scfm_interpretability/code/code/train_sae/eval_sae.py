# Evaluate a trained SAE on its layer's token embeddings, at several sample sizes
# in one pass over the store.
#
# Every row of the store is read once. Each row also gets a random number u
# (seeded, so the same every run); a row is in the p sample when u < p. So the
# 10% sample is a random ~10% of rows spread over the whole store, the 20%
# sample contains it, and so on up to 100% (every row). One copy of the SAE per
# sample size runs dictionary_learning's own evaluate() on its rows, each in its
# own thread, fed by the one reader through its own queue.
#
# Writes one JSON: the number of tokens in the dataset (the layer's store), the
# seed that chose the rows in every sample, and under "eval_res_by_sample" one
# entry per sample, smallest first and 100% last: evaluate()'s metrics, the
# requested sample size as a proportion of the dataset (e.g. 0.1), and the
# number of tokens the sample actually got.

import argparse
import json
import queue
from concurrent.futures import Future, ThreadPoolExecutor
from pathlib import Path

import dictionary_learning.utils as dl_utils
import numpy as np
import torch as t
import zarr
from dictionary_learning.evaluation import evaluate

DEFAULT_FRACTIONS = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]

# How many queued row blocks each SAE copy may fall behind the reader. Bounds
# memory; the reader waits for a copy that is that far behind.
MAX_QUEUED_BLOCKS = 4


def get_args():
    parser = argparse.ArgumentParser(
        description="Evaluate a trained SAE on its layer's token embeddings, at several sample sizes."
    )
    parser.add_argument(
        "--ae_path",
        type=str,
        required=True,
        help="Directory containing the trained SAE model and its configuration.",
    )
    parser.add_argument(
        "--zarr_store",
        type=str,
        required=True,
        help="Path to the layer's embeddings.zarr.",
    )
    parser.add_argument(
        "--layer",
        type=int,
        required=True,
        help="Transformer layer index to evaluate on (selects the zarr group).",
    )
    parser.add_argument(
        "--output_filename",
        type=str,
        required=True,
        help="Path to write evaluation results JSON.",
    )
    parser.add_argument(
        "--device",
        type=str,
        default="cpu",
        help="Device for evaluation ('cpu' or 'cuda'). Default: 'cpu'.",
    )
    parser.add_argument(
        "--buffer_batch_size",
        type=int,
        default=100,
        help="Rows per batch handed to evaluate(). Default: 100.",
    )
    parser.add_argument(
        "--fractions",
        type=float,
        nargs="+",
        default=DEFAULT_FRACTIONS,
        help="Sample sizes to evaluate, as fractions of the store's rows. Default: 0.1 0.2 ... 1.0.",
    )
    parser.add_argument(
        "--sample_seed",
        type=int,
        default=0,
        help="Seed for choosing which rows are in each sample. Default: 0.",
    )
    return parser.parse_args()


def row_draws(sample_seed: int, chunk_index: int, n_rows: int) -> np.ndarray:
    """The random number u of every row in one chunk; a row is in the p sample when u < p.

    Seeded from (sample_seed, chunk_index), so it can be regenerated for any chunk,
    in any order, without storing a number per row.
    """
    return np.random.default_rng([sample_seed, chunk_index]).random(n_rows)


class QueuedRowBatches:
    """The row stream one SAE copy's evaluate() reads from.

    The reader puts blocks of rows on this copy's queue, then None when every
    chunk has been read. Each next() returns the next batch_size rows as a torch
    tensor, and the final batch holds whatever rows are left, so every queued row
    is evaluated.
    """

    def __init__(self, row_queue: queue.Queue, batch_size: int):
        self.row_queue = row_queue
        self.batch_size = batch_size
        self.pending_rows: list[np.ndarray] = []
        self.n_pending = 0
        self.reader_finished = False

    def __iter__(self):
        return self

    def __next__(self) -> t.Tensor:
        while self.n_pending < self.batch_size and not self.reader_finished:
            rows = self.row_queue.get()
            if rows is None:
                self.reader_finished = True
            else:
                self.pending_rows.append(rows)
                self.n_pending += len(rows)
        if self.n_pending == 0:
            raise StopIteration
        all_pending = np.concatenate(self.pending_rows)
        batch, leftover = all_pending[: self.batch_size], all_pending[self.batch_size :]
        self.pending_rows = [leftover] if len(leftover) > 0 else []
        self.n_pending = len(leftover)
        return t.from_numpy(batch)


def evaluate_one_sample(dictionary, row_batches: QueuedRowBatches, n_batches: int, device: str) -> dict:
    """Run dictionary_learning's evaluate() over one sample's rows.

    no_grad because evaluation never needs gradients; it applies to this thread only.
    """
    with t.no_grad():
        return evaluate(
            dictionary,
            row_batches,
            max_len=128,
            batch_size=128,
            device=device,
            n_batches=n_batches,
        )


def put_rows(row_queue: queue.Queue, rows, copy_future: Future) -> None:
    """Queue rows for one SAE copy, without hanging if that copy has crashed.

    If the copy's thread failed, its queue would never empty and the reader would
    wait forever, so while the queue is full, check the copy and re-raise its error.
    """
    while True:
        try:
            row_queue.put(rows, timeout=10)
            return
        except queue.Full:
            if copy_future.done():
                copy_future.result()


def main():
    args = get_args()
    fractions = sorted(args.fractions)

    embeddings = zarr.open_group(args.zarr_store, mode="r")[f"layer_{args.layer}/embeddings"]
    n_rows_in_store = embeddings.shape[0]
    # Array.chunks is the compression chunk (10,000 rows); shards only group chunks into files.
    chunk_rows = embeddings.chunks[0]
    n_chunks = -(-n_rows_in_store // chunk_rows)

    # Before reading any data: count each sample's rows, so each evaluate() knows
    # how many batches it will get. Regenerating every chunk's draws takes seconds.
    rows_per_sample = np.zeros(len(fractions), dtype=np.int64)
    for chunk_index in range(n_chunks):
        n_rows = min(chunk_rows, n_rows_in_store - chunk_index * chunk_rows)
        draws = row_draws(args.sample_seed, chunk_index, n_rows)
        rows_per_sample += [(draws < fraction).sum() for fraction in fractions]
    batches_per_sample = -(-rows_per_sample // args.buffer_batch_size)

    print(f"Store: {n_rows_in_store:,} rows in {n_chunks:,} chunks of {chunk_rows:,}.", flush=True)
    for fraction, n_rows in zip(fractions, rows_per_sample):
        print(f"  {fraction:.0%} sample: {n_rows:,} rows ({n_rows / n_rows_in_store:.4%})", flush=True)

    # One copy of the SAE per sample size, each with its own queue and thread.
    print(f"Loading {len(fractions)} copies of the SAE from {args.ae_path}...", flush=True)
    row_queues = [queue.Queue(maxsize=MAX_QUEUED_BLOCKS) for _ in fractions]
    executor = ThreadPoolExecutor(max_workers=len(fractions))
    copy_futures = []
    for row_queue, n_batches in zip(row_queues, batches_per_sample):
        dictionary, _ = dl_utils.load_dictionary(Path(args.ae_path), args.device)
        dictionary = dictionary.to(dtype=t.float32)
        row_batches = QueuedRowBatches(row_queue, args.buffer_batch_size)
        copy_futures.append(executor.submit(evaluate_one_sample, dictionary, row_batches, int(n_batches), args.device))

    # The one pass: decompress each chunk once, send each copy the rows in its sample.
    for chunk_index in range(n_chunks):
        chunk_start = chunk_index * chunk_rows
        rows = np.asarray(embeddings[chunk_start : chunk_start + chunk_rows], dtype=np.float32)
        draws = row_draws(args.sample_seed, chunk_index, len(rows))
        for fraction, row_queue, copy_future in zip(fractions, row_queues, copy_futures):
            selected = rows if fraction >= 1.0 else rows[draws < fraction]
            if len(selected) > 0:
                put_rows(row_queue, selected, copy_future)
        if chunk_index % 1000 == 0:
            print(f"  read chunk {chunk_index:,} of {n_chunks:,}", flush=True)
    for row_queue, copy_future in zip(row_queues, copy_futures):
        put_rows(row_queue, None, copy_future)

    eval_res_by_sample = []
    for fraction, n_rows, copy_future in zip(fractions, rows_per_sample, copy_futures):
        metrics = copy_future.result()
        eval_res_by_sample.append({
            **metrics,
            "sample_size_as_proportion": fraction,
            "n_tokens_in_sample": int(n_rows),
        })
    executor.shutdown(wait=True)

    eval_results = {
        "n_tokens_in_dataset": int(n_rows_in_store),
        "sample_seed": args.sample_seed,
        "eval_res_by_sample": eval_res_by_sample,
    }

    print(f"\n{'sample':>8} {'tokens':>15} {'share':>9} {'frac_alive':>11} {'var_explained':>14} {'l0':>7}", flush=True)
    for result in eval_res_by_sample:
        print(
            f"{result['sample_size_as_proportion']:>8.0%} {result['n_tokens_in_sample']:>15,} "
            f"{result['n_tokens_in_sample'] / n_rows_in_store:>9.4%} {result['frac_alive']:>11.4f} "
            f"{result['frac_variance_explained']:>14.4f} {result['l0']:>7.2f}",
            flush=True,
        )

    output_path = Path(args.output_filename)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(eval_results, indent=2))
    print(f"Results written to {output_path}", flush=True)


if __name__ == "__main__":
    main()
