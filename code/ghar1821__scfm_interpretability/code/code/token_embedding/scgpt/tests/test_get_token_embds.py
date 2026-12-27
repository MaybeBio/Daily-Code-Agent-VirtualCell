"""Tests for token_embedding/scgpt/get_token_embds.py.

Covers the random-init baseline, the prefetch/async-write overlap (which must
not change output), and the one equivalence the extractor relies on but cannot
get from scGPT's public API: encode_to_layer against a full _encode.

Tokenisation, the --max_len cap and its seed all live in tokenise.py, so the
rows here arrive model-ready and nothing in this stage is random -- see
test_tokenise.py for that half.

There is no resume test because there is no resume -- see the extractor's
module docstring for why it was removed.
"""

import json
import sys

import numpy as np
import pytest
import torch
import zarr
from datasets import Dataset
from scgpt.tokenizer.gene_tokenizer import tokenize_and_pad_batch

from token_embedding.common import METADATA_COLS
from token_embedding.scgpt.get_token_embds import encode_to_layer, load_scgpt_model, main

EMBSIZE = 8
NHEAD = 2
D_HID = 16
N_LAYERS = 2


def _write_model_dir(tmp_path, n_genes: int = 2):
    tmp_path.mkdir(parents=True, exist_ok=True)
    vocab = {"<pad>": 0, "<cls>": 1, "<eoc>": 2}
    for i in range(n_genes):
        vocab[f"gene_{i}"] = len(vocab)
    (tmp_path / "vocab.json").write_text(json.dumps(vocab))
    args = {
        "embsize": EMBSIZE,
        "nheads": NHEAD,
        "d_hid": D_HID,
        "nlayers": N_LAYERS,
        "pad_token": "<pad>",
        "pad_value": 0,
    }
    (tmp_path / "args.json").write_text(json.dumps(args))
    return tmp_path


def test_same_seed_gives_identical_weights(tmp_path):
    model_dir = _write_model_dir(tmp_path)
    model_a, _, _ = load_scgpt_model(model_dir, torch.device("cpu"), random_init=True, random_init_seed=0)
    model_b, _, _ = load_scgpt_model(model_dir, torch.device("cpu"), random_init=True, random_init_seed=0)

    for param_a, param_b in zip(model_a.parameters(), model_b.parameters()):
        assert torch.equal(param_a, param_b)


def test_different_seeds_give_different_weights(tmp_path):
    model_dir = _write_model_dir(tmp_path)
    model_a, _, _ = load_scgpt_model(model_dir, torch.device("cpu"), random_init=True, random_init_seed=0)
    model_b, _, _ = load_scgpt_model(model_dir, torch.device("cpu"), random_init=True, random_init_seed=1)

    assert any(
        not torch.equal(param_a, param_b)
        for param_a, param_b in zip(model_a.parameters(), model_b.parameters())
    )


def test_random_init_skips_best_model_checkpoint(tmp_path):
    # best_model.pt is deliberately never written to tmp_path — random_init=True
    # must not try to read it.
    model_dir = _write_model_dir(tmp_path)
    model, _, configs = load_scgpt_model(
        model_dir, torch.device("cpu"), random_init=True, random_init_seed=0
    )
    assert configs["embsize"] == EMBSIZE


def _argv(tmp_path, model_dir, random_init=False, random_init_seed=None):
    argv = [
        "get_token_embds.py",
        "--dataset_name", "test",
        "--tokenised_data", str(tmp_path / "missing.dataset"),
        "--dest_folder", str(tmp_path / "out"),
        "--model_dir", str(model_dir),
        "--batch_size", "1",
        "--layer", "1",
    ]
    if random_init:
        argv.append("--random_init")
    if random_init_seed is not None:
        argv += ["--random_init_seed", str(random_init_seed)]
    return argv


def test_random_init_seed_without_random_init_raises(tmp_path, monkeypatch):
    model_dir = _write_model_dir(tmp_path / "model")
    monkeypatch.setattr(
        sys, "argv", _argv(tmp_path, model_dir, random_init=False, random_init_seed=42)
    )
    with pytest.raises(ValueError, match="--random_init_seed was set"):
        main()


def test_random_init_without_seed_raises(tmp_path, monkeypatch):
    model_dir = _write_model_dir(tmp_path / "model")
    monkeypatch.setattr(
        sys, "argv", _argv(tmp_path, model_dir, random_init=True, random_init_seed=None)
    )
    with pytest.raises(ValueError, match="requires --random_init_seed"):
        main()


# --- End-to-end helpers ----------------------------------------------------

N_GENES = 6
MAX_LEN = 4  # below some cells' gene counts, so sub-sampling is exercised
LAYER = 1


def _write_tokenised_dataset(tmp_path, model_dir):
    """A tiny tokenised dataset, built the way tokenise.py builds one.

    Goes through scGPT's tokenize_and_pad_batch rather than hand-assembling
    rows, so the fixture cannot drift from what the real tokenise stage writes:
    <cls> in front, over-long cells sub-sampled to MAX_LEN, everything padded
    to a common width.
    """
    _, vocab, configs = load_scgpt_model(
        model_dir, torch.device("cpu"), random_init=True, random_init_seed=0
    )
    gene_ids = np.array([3 + i for i in range(N_GENES)], dtype=np.int64)

    # Expressed-gene counts straddle MAX_LEN so both paths get exercised.
    expressed_per_cell = [2, 5, N_GENES, 1, 4]
    dense = np.zeros((len(expressed_per_cell), N_GENES), dtype=np.float32)
    for row, n_expressed in enumerate(expressed_per_cell):
        dense[row, :n_expressed] = np.arange(1, n_expressed + 1)

    np.random.seed(0)  # pad_batch samples from the global RNG, as tokenise.py fixes
    padded = tokenize_and_pad_batch(
        dense, gene_ids, max_len=MAX_LEN, vocab=vocab,
        pad_token="<pad>", pad_value=configs["pad_value"],
        append_cls=True, include_zero_gene=False,
    )
    rows = {
        "genes": padded["genes"].tolist(),
        "values": padded["values"].tolist(),
        "cell_id": [f"cell_{i}" for i in range(len(expressed_per_cell))],
        "condition": [f"KO_{i % 2}" for i in range(len(expressed_per_cell))],
    }
    dataset_dir = tmp_path / "tokens" / "k562.dataset"
    Dataset.from_dict(rows).save_to_disk(str(dataset_dir))

    gene_id_to_ensembl = {str(3 + i): f"ENSGENE{i}" for i in range(N_GENES)}
    (dataset_dir.parent / "gene_id_to_ensembl.json").write_text(json.dumps(gene_id_to_ensembl))
    (dataset_dir.parent / "tokenise_params.json").write_text(
        json.dumps({"max_len": MAX_LEN, "seed": 0})
    )
    return dataset_dir


def _run_extractor(dataset_dir, model_dir, dest, monkeypatch, num_workers=0, batch_size=2):
    argv = [
        "get_token_embds.py",
        "--dataset_name", "test",
        "--tokenised_data", str(dataset_dir),
        "--dest_folder", str(dest),
        "--model_dir", str(model_dir),
        "--batch_size", str(batch_size),
        "--layer", str(LAYER),
        "--num_workers", str(num_workers),
        "--device", "cpu",
        "--random_init", "--random_init_seed", "0",
    ]
    monkeypatch.setattr(sys, "argv", argv)
    main()
    return zarr.open_group(str(dest / "embeddings.zarr"), mode="r")


def _store_contents(root):
    return (
        root[f"layer_{LAYER}/embeddings"][:],
        {col: [str(x) for x in root[f"metadata/{col}"][:]] for col in METADATA_COLS},
    )


# --- The overlap must not change output ------------------------------------


def test_prefetch_path_matches_synchronous_path(tmp_path, monkeypatch):
    """--num_workers is a pure performance knob.

    Batch prep moved into DataLoader worker processes; if that ever reordered
    batches or resegmented cells, the embeddings would silently shift against
    their metadata. Pinning both paths to be byte-identical is what makes the
    knob safe to tune per queue.
    """
    model_dir = _write_model_dir(tmp_path / "model", n_genes=N_GENES)
    dataset_dir = _write_tokenised_dataset(tmp_path, model_dir)

    serial = _store_contents(
        _run_extractor(dataset_dir, model_dir, tmp_path / "serial", monkeypatch, num_workers=0)
    )
    prefetched = _store_contents(
        _run_extractor(dataset_dir, model_dir, tmp_path / "prefetch", monkeypatch, num_workers=2)
    )

    np.testing.assert_array_equal(serial[0], prefetched[0])
    assert serial[1] == prefetched[1]


def test_batch_size_does_not_change_the_output(tmp_path, monkeypatch):
    """--batch_size is a pure performance knob.

    Cells arrive already capped and padded from tokenise.py, so batching should
    only change how many rows go through the GPU at once. Pinning that keeps it
    safe to tune per queue, and would catch a regression that let batch
    boundaries reach the output -- misaligning embeddings against metadata.

    The metadata claim is exact and checked exactly (token_ensembl_id is the
    list of genes written, in order). The embeddings are only equal to float32
    tolerance: batching changes the GEMM reduction order, which moves the last
    bit or two (measured ~2e-07 here). Asserting bit-equality on them would pin
    an accident of the BLAS kernel rather than anything the pipeline promises.
    """
    model_dir = _write_model_dir(tmp_path / "model", n_genes=N_GENES)
    dataset_dir = _write_tokenised_dataset(tmp_path, model_dir)

    small_embeddings, small_metadata = _store_contents(
        _run_extractor(dataset_dir, model_dir, tmp_path / "b1", monkeypatch, batch_size=1)
    )
    large_embeddings, large_metadata = _store_contents(
        _run_extractor(dataset_dir, model_dir, tmp_path / "b5", monkeypatch, batch_size=5)
    )

    assert small_metadata == large_metadata
    np.testing.assert_allclose(small_embeddings, large_embeddings, rtol=1e-5, atol=1e-6)


# --- Equivalences with scGPT's own code ------------------------------------


def test_encode_to_layer_matches_full_encode(tmp_path):
    """Running every block via encode_to_layer must equal scGPT's own _encode.

    encode_to_layer exists to stop early at an arbitrary depth and to skip
    nn.TransformerEncoder's nested-tensor fast path; at full depth it should
    otherwise be the same computation, which is what pins the reimplementation
    to the library.

    Compared at real token positions only. _encode's fast path converts the
    batch to a nested tensor and never computes the padded positions, so those
    hold whatever was there before -- the very behaviour encode_to_layer skips.
    Padded positions are dropped from the output anyway (they are <pad>, which
    the special-token mask excludes), so the difference cannot reach disk.
    """
    model_dir = _write_model_dir(tmp_path / "model", n_genes=N_GENES)
    model, vocab, configs = load_scgpt_model(
        model_dir, torch.device("cpu"), random_init=True, random_init_seed=0
    )
    pad_id = vocab["<pad>"]

    genes = torch.tensor([[vocab["<cls>"], 3, 4, 5], [vocab["<cls>"], 3, pad_id, pad_id]])
    values = torch.tensor([[0.0, 1.0, 2.0, 3.0], [0.0, 1.0, 0.0, 0.0]])
    mask = genes.eq(pad_id)

    with torch.no_grad():
        ours = encode_to_layer(model, genes, values, mask, layer=N_LAYERS)
        theirs = model._encode(genes, values, src_key_padding_mask=mask)

    real_tokens = ~mask
    assert real_tokens.sum() > 0 and mask.sum() > 0, "test needs both real and pad positions"
    torch.testing.assert_close(ours[real_tokens], theirs[real_tokens], rtol=1e-6, atol=1e-6)


