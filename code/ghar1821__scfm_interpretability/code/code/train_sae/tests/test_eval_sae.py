"""Tests for train_sae/eval_sae.py: several sample sizes evaluated in one pass."""

import json
import sys

import numpy as np
import pytest
import torch as t
from dictionary_learning.evaluation import evaluate
from dictionary_learning.trainers.batch_top_k import BatchTopKSAE

from token_embedding.common import (
    METADATA_COLS,
    append_embeddings_batch,
    create_embedding_store,
    create_shard_aligned_writers,
)
from train_sae import eval_sae

LAYER = 3
HIDDEN_DIM = 8
DICT_SIZE = 32
K = 4
N_ROWS = 25_000  # three 10,000-row chunks, the last one partly filled
BATCH_SIZE = 1_000


@pytest.fixture(scope="module")
def store_and_sae(tmp_path_factory):
    """A small embeddings store and a small SAE saved the way the trainer saves them."""
    work_dir = tmp_path_factory.mktemp("eval_sae")
    zarr_path = work_dir / "embeddings.zarr"
    root = create_embedding_store(zarr_path, LAYER, HIDDEN_DIM)
    writers = create_shard_aligned_writers(root, LAYER)
    embeddings = np.random.default_rng(0).normal(size=(N_ROWS, HIDDEN_DIM)).astype(np.float32)
    metadata = {col: [f"{col}_{i}" for i in range(N_ROWS)] for col in METADATA_COLS}
    append_embeddings_batch(writers, embeddings, metadata)
    for writer in writers.values():
        writer.flush_remaining()

    t.manual_seed(0)
    sae = BatchTopKSAE(HIDDEN_DIM, DICT_SIZE, K)
    # Threshold 0: only features with a positive pre-activation fire (about half),
    # and every row gets a non-zero reconstruction, so no metric divides by zero.
    sae.threshold.fill_(0.0)
    ae_dir = work_dir / "trainer_0"
    ae_dir.mkdir()
    t.save(sae.state_dict(), ae_dir / "ae.pt")
    (ae_dir / "config.json").write_text(json.dumps({"trainer": {"dict_class": "BatchTopKSAE", "k": K}}))
    return {"zarr_path": zarr_path, "ae_dir": ae_dir, "embeddings": embeddings, "work_dir": work_dir}


def run_eval(store_and_sae, monkeypatch, output_name, *extra_args):
    output = store_and_sae["work_dir"] / output_name
    monkeypatch.setattr(sys, "argv", [
        "eval_sae",
        "--ae_path", str(store_and_sae["ae_dir"]),
        "--zarr_store", str(store_and_sae["zarr_path"]),
        "--layer", str(LAYER),
        "--output_filename", str(output),
        "--buffer_batch_size", str(BATCH_SIZE),
        *extra_args,
    ])
    eval_sae.main()
    return json.loads(output.read_text())


def test_full_sample_matches_the_library_on_every_row(store_and_sae, monkeypatch):
    results = run_eval(store_and_sae, monkeypatch, "full.json", "--fractions", "0.5", "1.0")

    # The library's own evaluate(), fed every row in store order, in the same batches.
    sae = BatchTopKSAE.from_pretrained(store_and_sae["ae_dir"] / "ae.pt", k=K)
    every_row = t.from_numpy(store_and_sae["embeddings"])
    with t.no_grad():
        expected = evaluate(sae, iter(every_row.split(BATCH_SIZE)), n_batches=N_ROWS // BATCH_SIZE)

    every_row_result = results["eval_res_by_sample"][-1]
    assert every_row_result["n_tokens_in_sample"] == N_ROWS
    assert every_row_result["sample_size_as_proportion"] == 1.0
    for metric, value in expected.items():
        assert every_row_result[metric] == pytest.approx(value, rel=1e-5), metric


def test_each_sample_is_about_its_share_of_rows_and_nested(store_and_sae, monkeypatch):
    fractions = [0.1, 0.3, 0.6, 1.0]
    results = run_eval(store_and_sae, monkeypatch, "fractions.json", "--fractions", *map(str, fractions))

    eval_res_by_sample = results["eval_res_by_sample"]
    assert len(eval_res_by_sample) == len(fractions)
    for fraction, result in zip(fractions, eval_res_by_sample):
        assert result["sample_size_as_proportion"] == fraction
        # Rows join a sample at random, so its actual size is close to, not exactly, the request.
        assert result["n_tokens_in_sample"] / N_ROWS == pytest.approx(fraction, abs=0.01)
    # Nested: a larger sample never has fewer rows, and a feature alive in a
    # sample stays alive in every larger one, so frac_alive can't fall.
    sample_sizes = [r["n_tokens_in_sample"] for r in eval_res_by_sample]
    assert sample_sizes == sorted(sample_sizes)
    frac_alive_by_sample = [r["frac_alive"] for r in eval_res_by_sample]
    assert frac_alive_by_sample == sorted(frac_alive_by_sample)


def test_output_layout(store_and_sae, monkeypatch):
    results = run_eval(store_and_sae, monkeypatch, "keys.json", "--fractions", "0.2", "1.0")

    assert list(results) == ["n_tokens_in_dataset", "sample_seed", "eval_res_by_sample"]
    assert results["n_tokens_in_dataset"] == N_ROWS
    assert results["sample_seed"] == 0
    for result in results["eval_res_by_sample"]:
        # The metrics first, then the sample's size.
        for key in ["frac_variance_explained", "cossim", "l2_ratio", "relative_reconstruction_bias", "l0", "frac_alive"]:
            assert key in result
        assert list(result)[-2:] == ["sample_size_as_proportion", "n_tokens_in_sample"]


def test_same_seed_gives_the_same_samples(store_and_sae, monkeypatch):
    first = run_eval(store_and_sae, monkeypatch, "seed_a.json", "--fractions", "0.3", "1.0", "--sample_seed", "7")
    second = run_eval(store_and_sae, monkeypatch, "seed_b.json", "--fractions", "0.3", "1.0", "--sample_seed", "7")
    other_seed = run_eval(store_and_sae, monkeypatch, "seed_c.json", "--fractions", "0.3", "1.0", "--sample_seed", "8")

    assert first["eval_res_by_sample"][0] == second["eval_res_by_sample"][0]
    assert first["eval_res_by_sample"][0]["n_tokens_in_sample"] != other_seed["eval_res_by_sample"][0]["n_tokens_in_sample"]
