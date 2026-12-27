"""Unit tests for the shared token-embedding zarr writer."""

import numpy as np
import pytest
import zarr

from token_embedding.common import (
    _SHARD_ROWS,
    METADATA_COLS,
    append_embeddings_batch,
    create_embedding_store,
    create_shard_aligned_writers,
)

HIDDEN_DIM = 4
LAYER = 7


def _metadata_batch(n_tokens: int) -> dict[str, list[str]]:
    return {col: [f"{col}_{i}" for i in range(n_tokens)] for col in METADATA_COLS}


def test_create_store_has_expected_layout(tmp_path):
    zarr_path = tmp_path / "embeddings.zarr"
    create_embedding_store(zarr_path, LAYER, HIDDEN_DIM)

    root = zarr.open_group(str(zarr_path), mode="r")
    embeddings = root[f"layer_{LAYER}/embeddings"]
    assert embeddings.shape == (0, HIDDEN_DIM)
    assert embeddings.dtype == np.float32
    for col in METADATA_COLS:
        assert root[f"metadata/{col}"].shape == (0,)


def test_create_store_is_sharded(tmp_path):
    # Bundling many chunks into one shard file is what keeps a full layer's
    # inode count sane on Gadi scratch (see token_embedding/common.py's
    # _SHARD_ROWS comment) -- a regression here would silently bring back
    # the one-file-per-chunk problem.
    zarr_path = tmp_path / "embeddings.zarr"
    create_embedding_store(zarr_path, LAYER, HIDDEN_DIM)

    root = zarr.open_group(str(zarr_path), mode="r")
    embeddings = root[f"layer_{LAYER}/embeddings"]
    assert embeddings.shards == (_SHARD_ROWS, HIDDEN_DIM)
    for col in METADATA_COLS:
        assert root[f"metadata/{col}"].shards == (_SHARD_ROWS,)


def test_append_grows_arrays_with_matching_rows(tmp_path):
    zarr_path = tmp_path / "embeddings.zarr"
    root = create_embedding_store(zarr_path, LAYER, HIDDEN_DIM)

    first = np.arange(3 * HIDDEN_DIM, dtype=np.float32).reshape(3, HIDDEN_DIM)
    second = np.arange(2 * HIDDEN_DIM, dtype=np.float32).reshape(2, HIDDEN_DIM)
    writers = create_shard_aligned_writers(root, LAYER)
    append_embeddings_batch(writers, first, _metadata_batch(3))
    append_embeddings_batch(writers, second, _metadata_batch(2))
    for writer in writers.values():
        writer.flush_remaining()

    stored = zarr.open_group(str(zarr_path), mode="r")
    embeddings = stored[f"layer_{LAYER}/embeddings"]
    assert embeddings.shape == (5, HIDDEN_DIM)
    np.testing.assert_array_equal(embeddings[:3], first)
    np.testing.assert_array_equal(embeddings[3:], second)

    for col in METADATA_COLS:
        column = stored[f"metadata/{col}"]
        assert column.shape == (5,)
        assert column[0] == f"{col}_0"


def test_append_rejects_row_count_mismatch(tmp_path):
    zarr_path = tmp_path / "embeddings.zarr"
    root = create_embedding_store(zarr_path, LAYER, HIDDEN_DIM)

    embeddings = np.zeros((3, HIDDEN_DIM), dtype=np.float32)
    metadata = _metadata_batch(2)  # one short on purpose

    with pytest.raises(ValueError, match="rows"):
        append_embeddings_batch(create_shard_aligned_writers(root, LAYER), embeddings, metadata)


def test_append_rejects_missing_column(tmp_path):
    zarr_path = tmp_path / "embeddings.zarr"
    root = create_embedding_store(zarr_path, LAYER, HIDDEN_DIM)

    embeddings = np.zeros((2, HIDDEN_DIM), dtype=np.float32)
    metadata = _metadata_batch(2)
    del metadata[METADATA_COLS[0]]

    with pytest.raises(ValueError, match="missing required columns"):
        append_embeddings_batch(create_shard_aligned_writers(root, LAYER), embeddings, metadata)


def test_rows_reach_the_store_one_whole_shard_at_a_time(tmp_path, monkeypatch):
    # A tiny shard (4 rows; chunks must divide it, so 2) so a few 3-row batches
    # cross shard boundaries at odd points, as real batches do.
    monkeypatch.setattr("token_embedding.common._CHUNK_ROWS", 2)
    monkeypatch.setattr("token_embedding.common._SHARD_ROWS", 4)
    zarr_path = tmp_path / "embeddings.zarr"
    root = create_embedding_store(zarr_path, LAYER, HIDDEN_DIM)
    writers = create_shard_aligned_writers(root, LAYER)

    batches = [
        np.full((3, HIDDEN_DIM), batch_number, dtype=np.float32) for batch_number in range(3)
    ]
    rows_on_disk_after_each_batch = []
    for batch in batches:
        append_embeddings_batch(writers, batch, _metadata_batch(3))
        rows_on_disk_after_each_batch.append(root[f"layer_{LAYER}/embeddings"].shape[0])

    # 3 rows: no full shard yet. 6 rows: one shard of 4 written. 9 rows: two shards.
    assert rows_on_disk_after_each_batch == [0, 4, 8]

    for writer in writers.values():
        writer.flush_remaining()
    stored = zarr.open_group(str(zarr_path), mode="r")
    np.testing.assert_array_equal(stored[f"layer_{LAYER}/embeddings"][:], np.concatenate(batches))
    for col in METADATA_COLS:
        assert stored[f"metadata/{col}"].shape == (9,)
