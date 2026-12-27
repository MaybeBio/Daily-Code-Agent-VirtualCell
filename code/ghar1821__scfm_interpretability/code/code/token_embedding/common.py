"""Shared code for the token-embedding extractors (Geneformer, scGPT and UCE).

Every foundation model in this pipeline (Geneformer, scGPT, ...) writes the
same on-disk contract: one embeddings array per layer plus a metadata group
holding one string column per METADATA_COLS entry, with one row per
(cell, gene) token. This module owns that layout so each model's extractor
doesn't reimplement it.

The arrays start empty and grow. Extraction writes to them through
ShardAlignedWriter (create_shard_aligned_writers, append_embeddings_batch),
which buffers rows and writes one whole shard at a time.

The extraction loop is shared too. Each extractor builds its own dataset (how a
batch of cells is prepared) and its own embed_batch function (how one batch goes
through the model). make_batch_loader and embed_and_write then run the same
pipeline for every model:

  DataLoader worker processes   prepare the next batches on the CPU
        |
  main thread                   runs embed_batch on the current batch (GPU)
        |
  one writer thread             writes finished batches to zarr, in order,
                                with at most _MAX_PENDING_WRITES waiting

    <dest>/embeddings.zarr/
      layer_<N>/embeddings              (n_tokens, hidden_dim) float32
      metadata/<col>                    (n_tokens,) str   -- one per METADATA_COLS
"""

import gc
from collections.abc import Callable
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from pathlib import Path

import numpy as np
import torch
import zarr
from torch.utils.data import DataLoader, Dataset
from tqdm import tqdm
from zarr.codecs import BloscCodec

# Metadata arrays co-located with embeddings in each zarr store.
# One entry per token (cell x gene pair). "condition" is the
# biological group the cell belongs to.
# For K562, it is the perturbed gene symbols (or "non-targeting").
# For Kang, it is ctrl/stim.
# The disease (normal or lupus) for Perez.
# Zarr stores written before this change used the column name "perturbed_gene_symbol"
# and "perturbed_gene_ensembl_id" (not used, hence removed).
METADATA_COLS = [
    "cell_id",
    "token_ensembl_id",
    "condition",
]

# Rows per zarr chunk. Matches the chunking the SAE activation buffer streams by.
_CHUNK_ROWS = 10_000

# Rows per zarr shard -- bundles 100 chunks into one file on disk so a full
# layer (~1B tokens) lands at ~6,400 files instead of ~640,000. Chunk size is
# left unchanged (same read/memory footprint per access); only the number of
# files sharing one chunk's worth of storage changes. Confirmed compatible
# with the incremental append() pattern below, and transparent to readers --
# Array.chunks still reports the inner chunk shape, so nothing downstream
# (e.g. activation_buffer.py's chunk-aligned reads) needs to know shards exist.
_SHARD_ROWS = _CHUNK_ROWS * 100

# Batches allowed to sit written-but-unconfirmed while extraction runs ahead.
# The cap bounds the memory those finished-but-unwritten batches hold; it is not
# a throughput knob, since zarr appends stay strictly single-threaded and in
# order regardless of how many are queued.
_MAX_PENDING_WRITES = 2


def create_embedding_store(zarr_path: Path, layer: int, hidden_dim: int) -> zarr.Group:
    """Create an embeddings.zarr with the standard layout and return its root group.

    The arrays start at length 0 and grow as batches are processed using
    append_embeddings_batch.
    """
    float_compressor = BloscCodec(cname="lz4", clevel=5, shuffle="bitshuffle")
    str_compressor = BloscCodec(cname="lz4", clevel=5)

    root = zarr.open_group(str(zarr_path), mode="w")
    root.require_group(f"layer_{layer}").create_array(
        "embeddings",
        shape=(0, hidden_dim),
        chunks=(_CHUNK_ROWS, hidden_dim),
        shards=(_SHARD_ROWS, hidden_dim),
        dtype=np.float32,
        compressors=[float_compressor],
    )
    meta_group = root.require_group("metadata")
    for col in METADATA_COLS:
        meta_group.create_array(
            col,
            shape=(0,),
            chunks=(_CHUNK_ROWS,),
            shards=(_SHARD_ROWS,),
            dtype=str,
            compressors=[str_compressor],
        )
    return root


class ShardAlignedWriter:
    """A buffered writer for one zarr array: keeps incoming rows in memory and
    writes them to the array one whole shard at a time.

    Why: zarr stores a shard as one file, so writing rows into a partly filled
    shard rewrites everything already in that shard. Appending small batches
    straight into the store therefore rewrites each shard many times over, and
    each rewrite gets slower as the shard fills (measured for UCE: ~0.2s for the
    first 25,600-row append into a shard, ~5s near its end). Buffering to a
    whole shard writes each shard exactly once.

    add_rows(rows) adds a batch of rows to the buffer. Whenever the buffer holds
    at least flush_row_threshold rows (one shard), the first flush_row_threshold
    rows are appended to the array and the rest stay in the buffer for the next
    shard. flush_remaining() writes whatever is left at the end.

    Worked example, flush_row_threshold=100:
        add_rows(60)  -> buffered=60                       (no write yet)
        add_rows(60)  -> buffered=120 -> write 100, buffered=20
        add_rows(90)  -> buffered=110 -> write 100, buffered=10
        add_rows(250) -> buffered=260 -> write 100, write 100, buffered=60
                    (260 rows cover two whole shards, with 60 left over)
        flush_remaining() -> buffered=60 -> write 60
                    (the last shard, the only write allowed to be smaller
                    than flush_row_threshold)

    It is not a thread. In extraction, embed_and_write's writer thread calls
    add_rows, and the main thread calls flush_remaining after that thread has
    stopped. One instance is created per array in the store (the embeddings and
    each metadata column) by create_shard_aligned_writers.

    Attributes:
        _output_array: the zarr array rows are appended to.
        _flush_row_threshold: rows per shard, the row count that triggers a
            write, and the size of every write except the last.
        _buffer: row batches not yet written, in arrival order.
        _buffer_row_count: total rows currently in _buffer, kept as a running
            count so add_rows doesn't re-sum _buffer on every call.
    """

    def __init__(self, output_array: zarr.Array, flush_row_threshold: int):
        self._output_array = output_array
        self._flush_row_threshold = flush_row_threshold
        self._buffer: list[np.ndarray] = []
        self._buffer_row_count = 0

    def add_rows(self, rows: np.ndarray) -> None:
        self._buffer.append(rows)
        self._buffer_row_count += len(rows)
        while self._buffer_row_count >= self._flush_row_threshold:
            self._flush(self._flush_row_threshold)

    def flush_remaining(self) -> None:
        if self._buffer_row_count > 0:
            self._flush(self._buffer_row_count)

    def _flush(self, rows_to_write: int) -> None:
        buffered_rows = (
            self._buffer[0] if len(self._buffer) == 1 else np.concatenate(self._buffer)
        )
        self._output_array.append(buffered_rows[:rows_to_write])
        remaining_rows = buffered_rows[rows_to_write:].copy()
        self._buffer = [remaining_rows] if len(remaining_rows) > 0 else []
        self._buffer_row_count = len(remaining_rows)


def create_shard_aligned_writers(
    root: zarr.Group, layer: int
) -> dict[str, ShardAlignedWriter]:
    """One ShardAlignedWriter per array in the store: "embeddings", then each
    METADATA_COLS column. Pass them to append_embeddings_batch for every batch,
    then call flush_remaining() on each after the last batch."""
    writers = {
        "embeddings": ShardAlignedWriter(root[f"layer_{layer}/embeddings"], _SHARD_ROWS)
    }
    for col in METADATA_COLS:
        writers[col] = ShardAlignedWriter(root[f"metadata/{col}"], _SHARD_ROWS)
    return writers


def append_embeddings_batch(
    writers: dict[str, ShardAlignedWriter],
    embeddings: np.ndarray,
    metadata: dict[str, list[str]],
) -> None:
    """Add one batch of token embeddings and their per-token metadata.

    writers come from create_shard_aligned_writers. The rows are buffered and
    written to the store a whole shard at a time, so nothing is guaranteed to be
    on disk until flush_remaining() has been called on every writer.

    embeddings is (n_tokens, hidden_dim). metadata maps each METADATA_COLS name
    to a length-n_tokens sequence of strings. Every array must share the same
    leading length; a mismatch raises before anything is buffered.
    """
    embeddings = np.asarray(embeddings, dtype=np.float32)
    n_tokens = embeddings.shape[0]

    missing = [col for col in METADATA_COLS if col not in metadata]
    if missing:
        raise ValueError(f"metadata is missing required columns: {missing}")

    for col in METADATA_COLS:
        if len(metadata[col]) != n_tokens:
            raise ValueError(
                f"metadata['{col}'] has {len(metadata[col])} rows "
                f"but embeddings has {n_tokens}"
            )

    writers["embeddings"].add_rows(embeddings)
    for col in METADATA_COLS:
        writers[col].add_rows(np.array(metadata[col], dtype=object))


def make_batch_loader(
    dataset: Dataset,
    num_workers: int,
    prefetch_factor: int,
    batch_size: int | None = None,
    collate_fn: Callable | None = None,
) -> DataLoader:
    """Build the DataLoader that prepares batches in the background.

    With num_workers > 0, that many worker prepare batches on the CPU
    while the GPU works on the current one, each keeping prefetch_factor batches
    ready. With num_workers = 0, batches are prepared in the main process, one at
    a time.

    Batches always come out in order (batch 0, 1, 2, ...), because shuffle is
    off. The store needs the cells in dataset order.

    batch_size and collate_fn are passed straight to DataLoader; None means
    PyTorch's default.

    Geneformer and scGPT leave both as None. Their dataset class
    (_PreparedBatchDataset) returns a whole batch for each index, not one cell:
    it reads batch_size cells from the tokenised dataset in one go, pads them
    and labels every gene token itself. That is the work a collator would
    normally do, so none is needed. With batch_size=None the DataLoader does not
    group anything, and PyTorch's default only passes each batch through.

    UCE needed a custom collate_fn because its dataset class returns one cell
    at a time. The DataLoader needs to take batch_size cells and TokenCollator
    combines them into one batch.
    """
    extra_options = {}
    if num_workers > 0:
        # Start workers as fresh processes (spawn) rather than copies of this one
        # (fork, Linux's default). This process may already have set up the GPU,
        # and PyTorch warns that copying such a process is unsafe.
        extra_options["prefetch_factor"] = prefetch_factor
        extra_options["multiprocessing_context"] = "spawn"
    return DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=False,
        num_workers=num_workers,
        collate_fn=collate_fn,
        **extra_options,
    )


def embed_and_write(
    loader: DataLoader,
    embed_batch: Callable[[dict], tuple[np.ndarray, dict[str, list[str]]]],
    root: zarr.Group,
    layer: int,
    progress_label: str,
) -> int:
    """Run every batch through the model and write the results to the store.

    For each batch from loader, embed_batch(batch) must return the batch's gene
    token embeddings, (n_tokens, hidden_dim) on the CPU, and a metadata dict with
    one list per METADATA_COLS column, n_tokens long.

    root is the store from create_embedding_store, and layer the layer it was
    created for. This function creates the store's shard writers itself.

    One background thread writes each finished batch to the store while the main
    thread pass the next batch to the GPU to run inferrence.
    There is exactly one writer thread so batches are written in the order they
    were processed.
    There can be at most _MAX_PENDING_WRITES batches waiting to be written
    When that many are waiting, the main thread pauses until there are more space.
    This is to avoid CPU memory being filled with too many finished batches
    waiting to be written to disk.

    A batch is not the size of a shard. Instead of writing each batch to the store
    as it arrives, the writer thread adds the batch's rows to in-memory buffers.
    Whenever a buffer holds a whole shard, the writer
    thread writes that shard to disk at once.

    When this function returns, every batch must has been written and the
    writers' last rows have been flushed.
    An incomplete or failed write will raise exception and stop the job.

    Returns the number of batches processed.
    """
    writers = create_shard_aligned_writers(root, layer)
    write_executor = ThreadPoolExecutor(max_workers=1)
    pending_writes: set[Future] = set()
    n_batches = 0

    for batch in tqdm(loader, desc=progress_label):
        embeddings, metadata = embed_batch(batch)

        # If the write queue is full, wait for the oldest write to finish.
        # result() raises any error that write hit.
        if len(pending_writes) >= _MAX_PENDING_WRITES:
            finished_writes, pending_writes = wait(
                pending_writes, return_when=FIRST_COMPLETED
            )
            for finished_write in finished_writes:
                finished_write.result()

        pending_writes.add(
            write_executor.submit(
                append_embeddings_batch, writers, embeddings, metadata
            )
        )
        n_batches += 1

        # Free the batch's GPU memory before the next one.
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    # Need 2 emptying steps. first the write queue, then the shard writers' buffers.
    # The first step is to make sure that all the batches have been written to the
    # shard writers.
    for pending_write in pending_writes:
        pending_write.result()
    write_executor.shutdown(wait=True)

    # The second step is to make sure that all the shard writers have flushed
    # their remaining rows to the store.
    for writer in writers.values():
        writer.flush_remaining()

    return n_batches


def resume_point(root: zarr.Group, layer: int) -> int:
    """Rows already safely written, across all 5 arrays in the store.

    Takes the shortest current length rather than trusting any one array: a
    batch that died mid-write can leave arrays at different lengths (one
    finished appending, another didn't), so the shortest length is the only
    point every array is guaranteed to agree on. Anything past that point on a
    longer array is a partial, unconfirmed batch -- discarded via resize()
    before writing resumes, never data that was ever fully written.
    """
    emb = root[f"layer_{layer}/embeddings"]
    lengths = [emb.shape[0]] + [
        root[f"metadata/{col}"].shape[0] for col in METADATA_COLS
    ]
    resume_at = min(lengths)
    if len(set(lengths)) > 1:
        print(
            f"  arrays disagree on length {lengths} -- an earlier attempt died "
            f"mid-batch; resizing all arrays down to the common {resume_at:,} "
            "rows before resuming",
            flush=True,
        )
        emb.resize((resume_at, emb.shape[1]))
        for col in METADATA_COLS:
            root[f"metadata/{col}"].resize((resume_at,))
    return resume_at
