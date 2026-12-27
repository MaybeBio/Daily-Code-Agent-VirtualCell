# ActivationBuffer: streams token embeddings from a zarr store into SAE training.
#
# Reads happen in background worker processes via torch's DataLoader, so the GPU
# trains on one batch while the next is being read and shuffled. The previous
# version refilled a GPU-resident buffer synchronously inside __next__, which
# stalled training on every refill -- real accounting on a layer 12 run measured
# 20% GPU utilisation with ~1 of 12 CPU cores busy across a 25:47:53 walltime.
#
# Changes from the synchronous version:
#   - The rolling GPU buffer plus its gc.collect()/empty_cache() refresh is gone.
#     Rows are read, shuffled and batched by DataLoader workers; the main process
#     only moves finished batches to the GPU.
#   - activation_buffer_size keeps its name but changes meaning: it now sizes one
#     CPU-side shuffle window per worker, not one global GPU-resident buffer.
#   - Shuffling is per worker per window rather than over one global window, so
#     batches are drawn from num_workers separate regions of the store at once.

import math
import time

import numpy as np
import torch as t
import zarr
from torch.utils.data import DataLoader, IterableDataset, get_worker_info

# How often to report whether the workers are keeping the GPU fed. A full layer is
# millions of batches, so this is a handful of lines per run.
_REPORT_EVERY_BATCHES = 10_000


def chunk_aligned_shard(
    total_tokens: int, store_chunk_rows: int, worker_id: int, num_workers: int
) -> tuple[int, int]:
    """Give worker_id its row range, aligned to the store's own chunk boundaries.

    Splitting on whole zarr chunks rather than on an even token count means no
    physical chunk is ever read by two workers, so none is decompressed twice.
    """
    total_chunks = math.ceil(total_tokens / store_chunk_rows)
    chunks_per_worker = math.ceil(total_chunks / num_workers)
    tokens_per_worker = chunks_per_worker * store_chunk_rows

    start = min(worker_id * tokens_per_worker, total_tokens)
    end = min(start + tokens_per_worker, total_tokens)
    return start, end


class _ZarrShardDataset(IterableDataset):
    """Yields shuffled batches from one worker's slice of the embeddings store.

    Each DataLoader worker is a separate process holding its own copy of this
    object, so __iter__ opens the store itself rather than inheriting a handle
    across the fork.
    """

    def __init__(
        self,
        zarr_store: str,
        layer: int,
        d_submodule: int,
        out_batch_size: int,
        chunk_size: int,
    ):
        if chunk_size < out_batch_size:
            raise ValueError(
                f"chunk_size ({chunk_size}) must be at least out_batch_size "
                f"({out_batch_size}); a smaller window cannot fill a batch."
            )

        # Read the store's metadata now, then drop the handle -- only picklable
        # values may survive to a worker process.
        root = zarr.open_group(zarr_store, mode="r")
        emb_array = root[f"layer_{layer}/embeddings"]
        self.total_tokens = emb_array.shape[0]
        # Rows per zarr chunk on disk, used to align the per-worker split below.
        self.store_chunk_rows = emb_array.chunks[0]

        self.zarr_store = zarr_store
        self.layer = layer
        self.d_submodule = d_submodule
        self.out_batch_size = out_batch_size
        self.chunk_size = chunk_size

    def __iter__(self):
        worker_info = get_worker_info()
        if worker_info is None:
            worker_id, num_workers = 0, 1
        else:
            worker_id, num_workers = worker_info.id, worker_info.num_workers

        start, end = chunk_aligned_shard(
            self.total_tokens, self.store_chunk_rows, worker_id, num_workers
        )

        # Opened here, inside the worker process that will read it.
        root = zarr.open_group(self.zarr_store, mode="r")
        emb_array = root[f"layer_{self.layer}/embeddings"]

        # Rows left over from the previous window, carried forward so batches stay
        # full instead of ending short at every window boundary.
        leftover = t.empty(0, self.d_submodule, dtype=t.float32)

        # One read per window, stepping forward through this worker's shard; the
        # batches below all come out of that single read.
        for window_start in range(start, end, self.chunk_size):
            window_end = min(window_start + self.chunk_size, end)
            window_np = np.asarray(emb_array[window_start:window_end])
            window = t.cat([leftover, t.from_numpy(window_np)])
            shuffled_rows = t.randperm(len(window))

            # Index by row rather than slicing a pre-shuffled copy: gathering rows
            # gives each batch its own storage, where a slice would be a view onto
            # the whole window and would carry all of it -- hundreds of MB per
            # batch -- through the worker queue and pin_memory.
            rows_taken = 0
            while rows_taken + self.out_batch_size <= len(window):
                batch_rows = shuffled_rows[rows_taken : rows_taken + self.out_batch_size]
                yield window[batch_rows]
                rows_taken += self.out_batch_size

            # Too few rows left to fill a batch; they go into the next window.
            leftover = window[shuffled_rows[rows_taken:]]

        # The shard's tail, shorter than a full batch.
        if len(leftover) > 0:
            yield leftover


class ActivationBuffer:
    def __init__(
        self,
        zarr_store: str,  # path to the zarr store produced by get_token_embds_all_layers.py
        layer: int,  # which transformer layer to read
        d_submodule: int,  # hidden dimension of the model layer being trained on
        out_batch_size: int = 100,
        device: str = "cpu",
        activation_buffer_size: int = int(1e4),
        num_workers: int = 4,
        prefetch_factor: int = 4,
    ):
        self.device = device
        self.d_submodule = d_submodule
        self.out_batch_size = out_batch_size
        self.zarr_store_path = zarr_store
        self.layer = layer
        self.activation_buffer_size = activation_buffer_size
        self.num_workers = num_workers
        self.prefetch_factor = prefetch_factor

        dataset = _ZarrShardDataset(
            zarr_store=zarr_store,
            layer=layer,
            d_submodule=d_submodule,
            out_batch_size=out_batch_size,
            chunk_size=activation_buffer_size,
        )
        self._dataloader = DataLoader(
            dataset,
            # The dataset already yields whole batches, so DataLoader must not try
            # to collate them into batches of batches.
            batch_size=None,
            num_workers=num_workers,
            # Pinned memory only pays off when there is a host-to-device copy to
            # overlap with, and torch rejects prefetch_factor without workers.
            pin_memory=str(device).startswith("cuda"),
            prefetch_factor=prefetch_factor if num_workers > 0 else None,
        )
        self._iterator = None

        # How well num_workers/prefetch_factor are set shows up here: time spent
        # inside next() is time training sat waiting for a batch that was not
        # ready. Workers keeping up means a batch is already queued and the wait
        # is ~0; a large fraction means they are not, and num_workers is the knob.
        self.batches_served = 0
        self.seconds_waiting = 0.0
        self._started_at = None

    # Returns self rather than a fresh DataLoader iterator, so iterating this
    # object more than once continues the same pass instead of restarting it --
    # the synchronous version behaved the same way.
    def __iter__(self):
        return self

    def __next__(self):
        if self._iterator is None:
            self._iterator = iter(self._dataloader)
            self._started_at = time.perf_counter()

        waiting_since = time.perf_counter()
        batch = next(self._iterator)
        self.seconds_waiting += time.perf_counter() - waiting_since
        self.batches_served += 1

        if self.batches_served % _REPORT_EVERY_BATCHES == 0:
            print(self.wait_summary(), flush=True)

        return batch.to(self.device, non_blocking=True)

    def wait_summary(self) -> str:
        """One line on whether the workers are keeping the GPU fed."""
        elapsed = time.perf_counter() - self._started_at
        share_waiting = self.seconds_waiting / elapsed if elapsed > 0 else 0.0
        return (
            f"[buffer] {self.batches_served:,} batches | "
            f"waited {self.seconds_waiting:,.0f}s of {elapsed:,.0f}s "
            f"({share_waiting:.1%}) for data | "
            f"num_workers={self.num_workers} prefetch_factor={self.prefetch_factor}"
        )

    @property
    def config(self):
        return {
            "d_submodule": self.d_submodule,
            "out_batch_size": self.out_batch_size,
            "device": self.device,
            "zarr_store": self.zarr_store_path,
            "layer": self.layer,
            "activation_buffer_size": self.activation_buffer_size,
            "num_workers": self.num_workers,
            "prefetch_factor": self.prefetch_factor,
        }
