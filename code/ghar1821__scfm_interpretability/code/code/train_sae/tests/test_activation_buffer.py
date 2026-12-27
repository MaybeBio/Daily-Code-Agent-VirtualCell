"""Tests for the DataLoader-backed activation buffer.

The properties worth pinning are about coverage rather than speed: workers read
disjoint slices of the store, and between them a full pass must yield every row
exactly once. A silently dropped or duplicated shard would still train, just on
the wrong data, so these tests identify rows by content rather than trusting
counts alone.
"""

import numpy as np
import pytest
import torch
import zarr

from train_sae.activation_buffer import (
    ActivationBuffer,
    _ZarrShardDataset,
    chunk_aligned_shard,
)

LAYER = 1
D_SUBMODULE = 4


def make_store(tmp_path, n_rows, store_chunk_rows=10):
    """Build a small embeddings store whose rows carry their own row index.

    Every value in row i is i, so a batch can be traced back to the rows it came
    from after shuffling has thrown away the original order.
    """
    store_path = tmp_path / "embeddings.zarr"
    embeddings = np.tile(
        np.arange(n_rows, dtype=np.float32).reshape(n_rows, 1), (1, D_SUBMODULE)
    )

    root = zarr.open_group(str(store_path), mode="w")
    root.require_group(f"layer_{LAYER}").create_array(
        "embeddings",
        shape=embeddings.shape,
        chunks=(store_chunk_rows, D_SUBMODULE),
        dtype=np.float32,
    )
    root[f"layer_{LAYER}/embeddings"][:] = embeddings
    return str(store_path)


def rows_in(batch):
    """Recover the original row indices a batch was built from."""
    return [int(row[0].item()) for row in batch]


def drain(iterable):
    """Collect every row index yielded, in order."""
    seen = []
    for batch in iterable:
        seen.extend(rows_in(batch))
    return seen


# ---------------------------------------------------------------------------
# Shard boundaries
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "total_tokens, store_chunk_rows, num_workers",
    [(100, 10, 4), (100, 10, 3), (95, 10, 4), (7, 10, 4), (1000, 64, 7), (10, 10, 1)],
)
def test_shards_tile_the_store_without_gaps_or_overlaps(
    total_tokens, store_chunk_rows, num_workers
):
    shards = [
        chunk_aligned_shard(total_tokens, store_chunk_rows, worker_id, num_workers)
        for worker_id in range(num_workers)
    ]

    assert shards[0][0] == 0
    assert shards[-1][1] == total_tokens
    for (_, earlier_end), (later_start, _) in zip(shards, shards[1:]):
        assert earlier_end == later_start
    assert sum(end - start for start, end in shards) == total_tokens


def test_shard_boundaries_land_on_store_chunk_edges():
    """Split on whole zarr chunks so no chunk is decompressed by two workers."""
    total_tokens, store_chunk_rows, num_workers = 100, 10, 3
    shards = [
        chunk_aligned_shard(total_tokens, store_chunk_rows, worker_id, num_workers)
        for worker_id in range(num_workers)
    ]

    for start, _ in shards:
        assert start % store_chunk_rows == 0
    # Every end but the last, which stops at the store's own end.
    for _, end in shards[:-1]:
        assert end % store_chunk_rows == 0


def test_workers_beyond_the_data_get_empty_shards_rather_than_negative_ranges():
    shards = [chunk_aligned_shard(7, 10, worker_id, 4) for worker_id in range(4)]

    assert shards[0] == (0, 7)
    assert all(start == end == 7 for start, end in shards[1:])


# ---------------------------------------------------------------------------
# Coverage of a full pass
# ---------------------------------------------------------------------------


def test_single_process_pass_yields_every_row_exactly_once(tmp_path):
    n_rows = 100
    dataset = _ZarrShardDataset(
        make_store(tmp_path, n_rows), LAYER, D_SUBMODULE, out_batch_size=8, chunk_size=32
    )

    assert sorted(drain(dataset)) == list(range(n_rows))


def test_multi_worker_pass_yields_every_row_exactly_once(tmp_path):
    """The one test that actually reopens the store inside forked workers.

    Everything else runs in-process, so this is what would catch a shard split
    that overlaps, a worker that never runs, or a handle that does not survive
    the fork.
    """
    n_rows = 100
    buffer = ActivationBuffer(
        zarr_store=make_store(tmp_path, n_rows),
        layer=LAYER,
        d_submodule=D_SUBMODULE,
        out_batch_size=8,
        device="cpu",
        activation_buffer_size=32,
        num_workers=2,
    )

    assert sorted(drain(buffer)) == list(range(n_rows))


def test_more_workers_than_rows_still_covers_the_store(tmp_path):
    buffer = ActivationBuffer(
        zarr_store=make_store(tmp_path, 3, store_chunk_rows=10),
        layer=LAYER,
        d_submodule=D_SUBMODULE,
        out_batch_size=2,
        device="cpu",
        activation_buffer_size=4,
        num_workers=4,
    )

    assert sorted(drain(buffer)) == [0, 1, 2]


# ---------------------------------------------------------------------------
# Iteration contract
# ---------------------------------------------------------------------------


def test_iterating_twice_continues_instead_of_restarting(tmp_path):
    """trainSAE consumes the buffer once for the norm factor, then again to train.

    Both passes have to come off one stream, so the second must not rewind to the
    start of the store.
    """
    n_rows = 100
    buffer = ActivationBuffer(
        zarr_store=make_store(tmp_path, n_rows),
        layer=LAYER,
        d_submodule=D_SUBMODULE,
        out_batch_size=8,
        device="cpu",
        activation_buffer_size=32,
        num_workers=0,
    )

    first_pass = rows_in(next(buffer)) + rows_in(next(buffer))
    rest = drain(buffer)

    assert sorted(first_pass + rest) == list(range(n_rows))


def test_exhausted_buffer_raises_stop_iteration(tmp_path):
    buffer = ActivationBuffer(
        zarr_store=make_store(tmp_path, 16),
        layer=LAYER,
        d_submodule=D_SUBMODULE,
        out_batch_size=8,
        device="cpu",
        activation_buffer_size=16,
        num_workers=0,
    )

    drain(buffer)

    with pytest.raises(StopIteration):
        next(buffer)


# ---------------------------------------------------------------------------
# Batch shape, device, config
# ---------------------------------------------------------------------------


def test_batches_are_full_width_float32(tmp_path):
    out_batch_size = 8
    dataset = _ZarrShardDataset(
        make_store(tmp_path, 96),
        LAYER,
        D_SUBMODULE,
        out_batch_size=out_batch_size,
        chunk_size=32,
    )

    for batch in dataset:
        assert batch.shape == (out_batch_size, D_SUBMODULE)
        assert batch.dtype == torch.float32


def test_batches_do_not_carry_their_whole_window(tmp_path):
    """A batch must own its rows, not view into the window it came from.

    Slicing a shuffled window yields a view whose storage is the entire window,
    so every batch would drag that window through the worker queue and
    pin_memory -- hundreds of MB per batch at production window sizes.
    """
    out_batch_size = 8
    dataset = _ZarrShardDataset(
        make_store(tmp_path, 500),
        LAYER,
        D_SUBMODULE,
        out_batch_size=out_batch_size,
        chunk_size=250,
    )

    batch = next(iter(dataset))
    floats_held = batch.untyped_storage().nbytes() // batch.element_size()
    assert floats_held == out_batch_size * D_SUBMODULE


def test_cpu_device_does_not_pin_memory(tmp_path):
    """Pinning only pays off against a host-to-device copy that does not happen here."""
    buffer = ActivationBuffer(
        zarr_store=make_store(tmp_path, 32),
        layer=LAYER,
        d_submodule=D_SUBMODULE,
        out_batch_size=8,
        device="cpu",
        activation_buffer_size=16,
        num_workers=0,
    )

    assert buffer._dataloader.pin_memory is False
    assert next(buffer).device.type == "cpu"


def test_chunk_size_below_batch_size_is_rejected(tmp_path):
    """A window too small to fill a batch would stall rather than fail visibly."""
    with pytest.raises(ValueError, match="at least out_batch_size"):
        _ZarrShardDataset(
            make_store(tmp_path, 32),
            LAYER,
            D_SUBMODULE,
            out_batch_size=16,
            chunk_size=8,
        )


def test_wait_time_is_tracked_so_worker_settings_can_be_judged(tmp_path):
    """Time spent inside next() is time training waited on data it did not have."""
    buffer = ActivationBuffer(
        zarr_store=make_store(tmp_path, 64),
        layer=LAYER,
        d_submodule=D_SUBMODULE,
        out_batch_size=8,
        device="cpu",
        activation_buffer_size=32,
        num_workers=0,
    )

    assert buffer.batches_served == 0

    drain(buffer)

    assert buffer.batches_served == 8
    assert buffer.seconds_waiting > 0
    assert "8 batches" in buffer.wait_summary()


def test_config_records_what_the_buffer_was_built_with(tmp_path):
    """trainSAE writes this into each run's config.json as provenance."""
    buffer = ActivationBuffer(
        zarr_store=make_store(tmp_path, 32),
        layer=LAYER,
        d_submodule=D_SUBMODULE,
        out_batch_size=8,
        device="cpu",
        activation_buffer_size=16,
        num_workers=3,
        prefetch_factor=5,
    )

    assert buffer.config == {
        "d_submodule": D_SUBMODULE,
        "out_batch_size": 8,
        "device": "cpu",
        "zarr_store": buffer.zarr_store_path,
        "layer": LAYER,
        "activation_buffer_size": 16,
        "num_workers": 3,
        "prefetch_factor": 5,
    }


def test_rows_are_shuffled_within_a_window(tmp_path):
    """Without the shuffle the SAE would see the store in write order."""
    n_rows = 200
    dataset = _ZarrShardDataset(
        make_store(tmp_path, n_rows),
        LAYER,
        D_SUBMODULE,
        out_batch_size=8,
        chunk_size=64,
    )

    assert drain(dataset) != list(range(n_rows))
