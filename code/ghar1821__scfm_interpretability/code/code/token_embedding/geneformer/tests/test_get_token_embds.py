"""Tests for token_embedding/geneformer/get_token_embds.py: the random-init baseline path,
and the background-prefetch / background-write batch loop.
"""

import pickle as pkl
import sys

import numpy as np
import pytest
import torch
import zarr
from datasets import Dataset
from transformers import BertConfig, BertForMaskedLM

import token_embedding.common as embedding_common
from token_embedding.geneformer.get_token_embds import main

HIDDEN_SIZE = 8
NUM_LAYERS = 2
NUM_HEADS = 2
VOCAB_SIZE = 16


def _save_tiny_config(model_path):
    config = BertConfig(
        hidden_size=HIDDEN_SIZE,
        num_hidden_layers=NUM_LAYERS,
        num_attention_heads=NUM_HEADS,
        intermediate_size=HIDDEN_SIZE * 2,
        vocab_size=VOCAB_SIZE,
    )
    config.save_pretrained(model_path)
    return model_path


def _build_random_init_model(model_path, seed):
    config = BertConfig.from_pretrained(
        str(model_path), output_hidden_states=True, output_attentions=False
    )
    torch.manual_seed(seed)
    return BertForMaskedLM(config)


def test_same_seed_gives_identical_weights(tmp_path):
    model_path = _save_tiny_config(tmp_path)
    model_a = _build_random_init_model(model_path, seed=0)
    model_b = _build_random_init_model(model_path, seed=0)

    for param_a, param_b in zip(model_a.parameters(), model_b.parameters()):
        assert torch.equal(param_a, param_b)


def test_different_seeds_give_different_weights(tmp_path):
    model_path = _save_tiny_config(tmp_path)
    model_a = _build_random_init_model(model_path, seed=0)
    model_b = _build_random_init_model(model_path, seed=1)

    assert any(
        not torch.equal(param_a, param_b)
        for param_a, param_b in zip(model_a.parameters(), model_b.parameters())
    )


def _argv(tmp_path, model_path, random_init=False, random_init_seed=None):
    argv = [
        "get_token_embds.py",
        "--dataset_name", "test",
        "--tokenised_data", str(tmp_path / "missing.dataset"),
        "--dest_folder", str(tmp_path / "out"),
        "--model_path", str(model_path),
        "--token_dict_path", str(tmp_path / "missing.pkl"),
        "--batch_size", "1",
        "--layer", "0",
    ]
    if random_init:
        argv.append("--random_init")
    if random_init_seed is not None:
        argv += ["--random_init_seed", str(random_init_seed)]
    return argv


def test_random_init_seed_without_random_init_raises(tmp_path, monkeypatch):
    model_path = _save_tiny_config(tmp_path / "model")
    monkeypatch.setattr(
        sys, "argv", _argv(tmp_path, model_path, random_init=False, random_init_seed=42)
    )
    with pytest.raises(ValueError, match="--random_init_seed was set"):
        main()


def test_random_init_without_seed_raises(tmp_path, monkeypatch):
    model_path = _save_tiny_config(tmp_path / "model")
    monkeypatch.setattr(
        sys, "argv", _argv(tmp_path, model_path, random_init=True, random_init_seed=None)
    )
    with pytest.raises(ValueError, match="requires --random_init_seed"):
        main()


# --- Batch-loop tests: background prefetch (read side) and background write ---

# Token indices 4-7 are the "genes" our tiny dataset's input_ids use; 0-3 are
# the special tokens get_token_embds.py excludes from the output.
_TOKEN_DICT = {
    "<pad>": 0,
    "<mask>": 1,
    "<cls>": 2,
    "<eos>": 3,
    "ENSG00000000001": 4,
    "ENSG00000000002": 5,
    "ENSG00000000003": 6,
    "ENSG00000000004": 7,
}


def _write_tiny_token_dict(path):
    with path.open("wb") as f:
        pkl.dump(_TOKEN_DICT, f)
    return path


CONDITIONS = ["non-targeting", "GENE1", "GENE2", "non-targeting", "GENE1"]


def _write_tiny_tokenised_dataset(path, condition_column="condition"):
    """Write a five-cell tokenised dataset and return its path.

    Args:
        path: directory to save the Hugging Face dataset to.
        condition_column: name of the column holding CONDITIONS. The default is
            what datasets tokenised since the rename use; pass
            "perturbed_gene_symbol" to mimic the existing K562 datasets.
    """
    # Five cells with varying-length gene sequences, so batch_size=2 exercises
    # multiple batches including a final partial one.
    rows = {
        "input_ids": [
            [4, 5, 6],
            [4, 5],
            [4, 5, 6, 7],
            [5, 6],
            [4, 6, 7],
        ],
        "obs_names": [f"cell_{i}" for i in range(5)],
        condition_column: CONDITIONS,
    }
    Dataset.from_dict(rows).save_to_disk(str(path))
    return path


def _extraction_argv(
    model_path, tokenised_data_path, token_dict_path, dest_folder, num_workers,
    condition_key="condition",
):
    """Build a get_token_embds.py command line for the tiny test setup.

    Args:
        model_path: directory holding the tiny BERT config.
        tokenised_data_path: the dataset from _write_tiny_tokenised_dataset.
        token_dict_path: the pickle from _write_tiny_token_dict.
        dest_folder: where embeddings.zarr is written.
        num_workers: DataLoader workers; 0 runs batch prep on the main thread.
        condition_key: the dataset column passed as --condition_key.

    Returns:
        The argv list, for monkeypatching sys.argv before calling main().
    """
    return [
        "get_token_embds.py",
        "--dataset_name", "test",
        "--tokenised_data", str(tokenised_data_path),
        "--dest_folder", str(dest_folder),
        "--model_path", str(model_path),
        "--token_dict_path", str(token_dict_path),
        "--batch_size", "2",
        "--layer", "1",
        "--random_init",
        "--random_init_seed", "0",
        "--num_workers", str(num_workers),
        "--condition_key", condition_key,
        "--device", "cpu",
    ]


def _metadata_column(root, col):
    # .astype(object): zarr's "str" dtype loads as NumPy 2.0's StringDType,
    # which segfaults on some operations -- see code/README.md's
    # "Implementation decisions" #2. Not strictly needed for a plain
    # equality check, but matches the repo's established convention.
    return list(np.asarray(root[f"metadata/{col}"]).astype(object))


def test_prefetch_path_matches_synchronous_path(tmp_path, monkeypatch):
    """--num_workers 0 (old behaviour) and --num_workers 2 (background
    DataLoader workers) must produce byte-identical output -- this is what
    actually proves moving batch prep off the main thread doesn't change
    what gets computed, not just that it runs without crashing.
    """
    model_path = _save_tiny_config(tmp_path / "model")
    token_dict_path = _write_tiny_token_dict(tmp_path / "token_dict.pkl")
    tokenised_data_path = _write_tiny_tokenised_dataset(tmp_path / "tokenised.dataset")

    monkeypatch.setattr(
        sys,
        "argv",
        _extraction_argv(
            model_path, tokenised_data_path, token_dict_path, tmp_path / "sync", num_workers=0
        ),
    )
    main()

    monkeypatch.setattr(
        sys,
        "argv",
        _extraction_argv(
            model_path, tokenised_data_path, token_dict_path, tmp_path / "prefetch", num_workers=2
        ),
    )
    main()

    sync_root = zarr.open_group(str(tmp_path / "sync" / "embeddings.zarr"), mode="r")
    prefetch_root = zarr.open_group(str(tmp_path / "prefetch" / "embeddings.zarr"), mode="r")

    sync_embeddings = np.asarray(sync_root["layer_1/embeddings"])
    prefetch_embeddings = np.asarray(prefetch_root["layer_1/embeddings"])
    np.testing.assert_array_equal(sync_embeddings, prefetch_embeddings)

    for col in ["cell_id", "token_ensembl_id", "condition"]:
        assert _metadata_column(sync_root, col) == _metadata_column(prefetch_root, col)


def test_condition_key_reads_a_differently_named_column(tmp_path, monkeypatch):
    """The K562 datasets tokenised before the rename hold the label in
    'perturbed_gene_symbol'. Passing that as --condition_key must still put each
    cell's label, repeated once per gene token, into metadata/condition.
    """
    model_path = _save_tiny_config(tmp_path / "model")
    token_dict_path = _write_tiny_token_dict(tmp_path / "token_dict.pkl")
    tokenised_data_path = _write_tiny_tokenised_dataset(
        tmp_path / "tokenised.dataset", condition_column="perturbed_gene_symbol"
    )
    dest_folder = tmp_path / "old_column"

    monkeypatch.setattr(
        sys,
        "argv",
        _extraction_argv(
            model_path, tokenised_data_path, token_dict_path, dest_folder,
            num_workers=0, condition_key="perturbed_gene_symbol",
        ),
    )
    main()

    root = zarr.open_group(str(dest_folder / "embeddings.zarr"), mode="r")
    cell_ids = _metadata_column(root, "cell_id")
    conditions = _metadata_column(root, "condition")
    for cell_id, condition in zip(cell_ids, conditions):
        assert condition == CONDITIONS[int(cell_id.removeprefix("cell_"))]


def test_write_failure_is_not_silently_swallowed(tmp_path, monkeypatch):
    """A failed zarr write must crash the job, never disappear -- and the
    store must never end up marked completed while a batch went unwritten.
    """
    model_path = _save_tiny_config(tmp_path / "model")
    token_dict_path = _write_tiny_token_dict(tmp_path / "token_dict.pkl")
    tokenised_data_path = _write_tiny_tokenised_dataset(tmp_path / "tokenised.dataset")
    dest_folder = tmp_path / "fails"

    monkeypatch.setattr(
        sys,
        "argv",
        _extraction_argv(
            model_path, tokenised_data_path, token_dict_path, dest_folder, num_workers=0
        ),
    )

    # The write runs inside token_embedding/common.py's shared loop, so patch it there.
    real_append = embedding_common.append_embeddings_batch
    call_count = {"n": 0}

    def _flaky_append(*args, **kwargs):
        call_count["n"] += 1
        if call_count["n"] == 2:
            raise RuntimeError("simulated disk failure")
        return real_append(*args, **kwargs)

    monkeypatch.setattr(embedding_common, "append_embeddings_batch", _flaky_append)

    with pytest.raises(RuntimeError, match="simulated disk failure"):
        main()

    root = zarr.open_group(str(dest_folder / "embeddings.zarr"), mode="r")
    assert root.attrs.get("completed") is not True
