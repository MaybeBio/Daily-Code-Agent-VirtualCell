"""Tests for token_embedding/scgpt/tokenise.py.

The --max_len cap lives in this stage, so what it writes is what every later
per-layer embedding run sees: rows come out model-ready, over-long cells cut to
the cap, and the result reproducible from --seed (scGPT's pad_batch samples
from numpy's global RNG, which main() seeds).

Runs against the real scGPT GeneVocab and tokenizer rather than mocks -- both
are cheap and pure, and a mock would hide the vocab mapping itself.
"""

import json
import sys

import anndata as ad
import numpy as np
from datasets import load_from_disk

N_GENES = 12
MAX_LEN = 5
PAD_VALUE = -2

# Expressed-gene count per cell, straddling MAX_LEN deliberately: some cells fit
# under the cap, others get sub-sampled down to it.
EXPRESSED_PER_CELL = [2, 4, 11, 12, 3, 9, 7]


def _write_model_dir(model_dir):
    """A model dir holding the vocab.json and args.json tokenise.py reads."""
    model_dir.mkdir(parents=True, exist_ok=True)
    vocab = {"<pad>": 0, "<cls>": 1, "<eoc>": 2}
    for i in range(N_GENES):
        vocab[f"gene_{i}"] = len(vocab)
    (model_dir / "vocab.json").write_text(json.dumps(vocab))
    (model_dir / "args.json").write_text(json.dumps({"pad_value": PAD_VALUE}))
    return model_dir


def _write_h5ad(path, gene_symbols=None, expressed_per_cell=None):
    """A preprocessed-shaped AnnData: binned layer, gene symbols, perturbation obs."""
    expressed_per_cell = expressed_per_cell or EXPRESSED_PER_CELL
    binned = np.zeros((len(expressed_per_cell), N_GENES), dtype=np.int64)
    for row, n_expressed in enumerate(expressed_per_cell):
        binned[row, :n_expressed] = np.arange(1, n_expressed + 1)

    adata = ad.AnnData(X=binned.astype(np.float32))
    adata.layers["X_binned"] = binned
    adata.var_names = [f"ENSG{i:05d}" for i in range(N_GENES)]
    adata.var["gene_name"] = gene_symbols or [f"gene_{i}" for i in range(N_GENES)]
    adata.obs_names = [f"cell_{i}" for i in range(len(expressed_per_cell))]
    adata.obs["gene"] = [f"KO_{i % 2}" for i in range(len(expressed_per_cell))]
    adata.write_h5ad(path)
    return path


def _run_tokenise(tmp_path, monkeypatch, out_name, chunk_size=10_000, seed=0):
    from token_embedding.scgpt.tokenise import main

    output_folder = tmp_path / out_name
    argv = [
        "tokenise.py",
        "--dataset_name", "test",
        "--preprocessed_h5ad", str(tmp_path / "pre.h5ad"),
        "--output_folder", str(output_folder),
        "--output_prefix", "k562",
        "--model_dir", str(tmp_path / "model"),
        "--condition_key", "gene",
        "--max_len", str(MAX_LEN),
        "--seed", str(seed),
        "--chunk_size", str(chunk_size),
    ]
    monkeypatch.setattr(sys, "argv", argv)
    main()
    return output_folder / "tokens"


def _load(tokens_dir):
    return load_from_disk(str(tokens_dir / "k562.dataset"))


# --- what the stage writes -------------------------------------------------


def test_rows_are_model_ready_and_uniformly_wide(tmp_path, monkeypatch):
    """Every cell comes out <cls>-prefixed, capped, and the same width.

    get_token_embds stacks these rows straight into a tensor, so a ragged
    dataset would fail there instead of here.
    """
    _write_model_dir(tmp_path / "model")
    _write_h5ad(tmp_path / "pre.h5ad")

    dataset = _load(_run_tokenise(tmp_path, monkeypatch, "out"))

    cls_id, pad_id = 1, 0
    widths = {len(genes) for genes in dataset["genes"]}
    assert widths == {MAX_LEN}, "pad_batch caps total width, <cls> included"
    for genes, values in zip(dataset["genes"], dataset["values"]):
        assert genes[0] == cls_id
        assert values[0] == 0
        assert len(values) == len(genes)
        # Padding, where present, sits at the end and carries the model's pad_value.
        for gene, value in zip(genes, values):
            if gene == pad_id:
                assert value == PAD_VALUE


def test_over_long_cells_are_sub_sampled_to_the_cap(tmp_path, monkeypatch):
    _write_model_dir(tmp_path / "model")
    _write_h5ad(tmp_path / "pre.h5ad")

    dataset = _load(_run_tokenise(tmp_path, monkeypatch, "out"))

    cls_id, pad_id = 1, 0
    for genes, n_expressed in zip(dataset["genes"], EXPRESSED_PER_CELL):
        real = [g for g in genes if g not in (cls_id, pad_id)]
        assert len(real) == min(n_expressed, MAX_LEN - 1)  # -1 for <cls>
        assert len(set(real)) == len(real), "no gene should appear twice"


def test_metadata_stays_aligned_with_cells(tmp_path, monkeypatch):
    _write_model_dir(tmp_path / "model")
    _write_h5ad(tmp_path / "pre.h5ad")

    dataset = _load(_run_tokenise(tmp_path, monkeypatch, "out"))

    assert dataset["cell_id"] == [f"cell_{i}" for i in range(len(EXPRESSED_PER_CELL))]
    assert dataset["condition"] == [
        f"KO_{i % 2}" for i in range(len(EXPRESSED_PER_CELL))
    ]


# --- reproducibility -------------------------------------------------------


def test_same_seed_gives_the_same_tokenised_dataset(tmp_path, monkeypatch):
    """pad_batch samples from numpy's global RNG, so --seed is what makes the
    dataset -- and therefore every layer extracted from it -- reproducible."""
    _write_model_dir(tmp_path / "model")
    _write_h5ad(tmp_path / "pre.h5ad")

    first = _load(_run_tokenise(tmp_path, monkeypatch, "first", seed=0))
    second = _load(_run_tokenise(tmp_path, monkeypatch, "second", seed=0))

    assert first["genes"] == second["genes"]
    assert first["values"] == second["values"]


def test_different_seed_changes_which_genes_survive(tmp_path, monkeypatch):
    _write_model_dir(tmp_path / "model")
    _write_h5ad(tmp_path / "pre.h5ad")

    baseline = _load(_run_tokenise(tmp_path, monkeypatch, "s0", seed=0))
    other = _load(_run_tokenise(tmp_path, monkeypatch, "s1", seed=1))

    assert baseline["genes"] != other["genes"]


def test_tokenise_params_record_the_cap(tmp_path, monkeypatch):
    """get_token_embds stamps the store with max_len/seed from here, and
    extract_background_genes uses special_ids to skip <cls>/<pad>."""
    _write_model_dir(tmp_path / "model")
    _write_h5ad(tmp_path / "pre.h5ad")

    tokens_dir = _run_tokenise(tmp_path, monkeypatch, "out", seed=7)

    params = json.loads((tokens_dir / "tokenise_params.json").read_text())
    assert params["max_len"] == MAX_LEN
    assert params["seed"] == 7
    assert params["special_ids"] == [0, 1, 2]  # <pad>, <cls>, <eoc>
