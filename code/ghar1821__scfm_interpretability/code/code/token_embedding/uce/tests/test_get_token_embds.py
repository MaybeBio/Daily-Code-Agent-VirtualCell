"""Tests for token_embedding/uce/get_token_embds.py and the pieces in uce_common.py.

Uses the real UCE files with UCE's 4-layer model. The pipeline uses the 33-layer
model; the code path is the same, the 4-layer model is just much faster.
"""

import json
import sys

import anndata as ad
import numpy as np
import pandas as pd
import torch
import zarr
from accelerate import Accelerator
from torch import nn

from token_embedding.uce import get_token_embds
from token_embedding.uce.get_token_embds import BATCH_SIZE, load_uce_model
from token_embedding.uce.tests.conftest import N_TEST_CELLS, UCE_DIR
from token_embedding.uce.uce_common import (
    SeededSentences,
    TokenCollator,
    build_uce_args,
    load_token_metadata,
)

# isort: split
# UCE's own modules, from the UCE checkout on PYTHONPATH (not packages of ours).
import eval_data as uce_eval_data
import evaluate as uce_evaluate

TEST_MODEL_FILE = "4layer_model.torch"
TEST_NLAYERS = 4


def uce_args_and_files(prepared_dataset):
    uce_args = build_uce_args(
        UCE_DIR, prepared_dataset["prepared_dir"], "test_cells", TEST_NLAYERS, TEST_MODEL_FILE
    )
    params = json.loads((prepared_dataset["prepared_dir"] / "prepare_params.json").read_text())
    return uce_args, params["uce_files"]


def run_extractor(prepared_dataset, dest_folder, monkeypatch, *extra_args):
    monkeypatch.setattr(sys, "argv", [
        "get_token_embds",
        "--dataset_name", "test_cells",
        "--prepared_dir", str(prepared_dataset["prepared_dir"]),
        "--uce_dir", str(UCE_DIR),
        "--dest_folder", str(dest_folder),
        "--layer", "2",
        "--nlayers", str(TEST_NLAYERS),
        "--model_file", TEST_MODEL_FILE,
        "--device", "cpu",
        *extra_args,
    ])
    get_token_embds.main()
    return zarr.open_group(str(dest_folder / "embeddings.zarr"), mode="r")


# --- Each cell's input -------------------------------------------------------


def test_same_seed_gives_the_same_input_whatever_the_order(prepared_dataset):
    uce_args, uce_files = uce_args_and_files(prepared_dataset)
    sentences = SeededSentences(uce_files, uce_args, seed=0)

    cell_5_first = sentences[5][0]
    _ = [sentences[i] for i in range(N_TEST_CELLS)]  # draw every other cell in between
    cell_5_again = sentences[5][0]

    assert torch.equal(cell_5_first, cell_5_again)


def test_different_seeds_give_different_inputs(prepared_dataset):
    uce_args, uce_files = uce_args_and_files(prepared_dataset)

    seed_0 = SeededSentences(uce_files, uce_args, seed=0)[5][0]
    seed_1 = SeededSentences(uce_files, uce_args, seed=1)[5][0]

    assert not torch.equal(seed_0, seed_1)


def test_every_copy_of_a_gene_gets_its_own_row(prepared_dataset):
    uce_args, uce_files = uce_args_and_files(prepared_dataset)
    token_to_gene_index, ensembl_ids, cell_ids, conditions = load_token_metadata(uce_files)
    sentences = SeededSentences(uce_files, uce_args, seed=0)
    collate = TokenCollator(uce_args, token_to_gene_index, ensembl_ids, cell_ids, conditions)

    batch = collate([sentences[0], sentences[1]])

    # Two cells, each drawn 1024 times: 2048 gene rows, repeats included.
    assert int(batch["is_gene"].sum()) == 2 * uce_args.sample_size
    assert len(batch["token_ensembl_ids"]) == 2 * uce_args.sample_size
    assert len(set(batch["token_ensembl_ids"])) < len(batch["token_ensembl_ids"])
    # CLS sits at position 0 of every input and is not a gene.
    assert not batch["is_gene"][:, 0].any()
    # Rows run cell by cell, in the order is_gene picks them.
    assert batch["cell_ids"] == ["cell_0"] * 1024 + ["cell_1"] * 1024
    assert batch["conditions"][:1024] == ["ctrl"] * 1024


# --- The model ---------------------------------------------------------------


def test_cell_embeddings_match_uce_run_eval(prepared_dataset, monkeypatch):
    """Our model loading and forward pass give exactly UCE's own cell embeddings.

    Runs UCE's evaluate.run_eval, with its sentence builder swapped for the same
    per-cell seeding we use, then compares its output (obsm["X_uce"]) with the
    CLS embedding from our load_uce_model and forward pass on the same batches.
    """
    uce_args, uce_files = uce_args_and_files(prepared_dataset)
    uce_args.batch_size = BATCH_SIZE

    class UceSentencesWithOurSeeding(uce_eval_data.MultiDatasetSentences):
        def __getitem__(self, cell_index):
            np.random.seed([0, cell_index])
            return super().__getitem__(cell_index)

    monkeypatch.setattr(uce_evaluate, "MultiDatasetSentences", UceSentencesWithOurSeeding)
    processed = ad.read_h5ad(uce_files["proc_h5_path"])
    uce_evaluate.run_eval(
        processed, uce_files["name"], uce_files["pe_idx_path"], uce_files["chroms_path"], uce_files["starts_path"],
        {uce_files["name"]: (processed.n_obs, processed.n_vars)}, Accelerator(cpu=True), uce_args,
    )
    uce_cell_embeddings = ad.read_h5ad(f"{uce_args.dir}{uce_files['name']}_uce_adata.h5ad").obsm["X_uce"]

    model = load_uce_model(uce_args, torch.device("cpu"), random_init=False, random_init_seed=None)
    sentences = SeededSentences(uce_files, uce_args, seed=0)
    collator = uce_eval_data.MultiDatasetSentenceCollator(uce_args)
    our_cell_embeddings = []
    for batch_start in range(0, N_TEST_CELLS, BATCH_SIZE):
        cells = [sentences[i] for i in range(batch_start, min(batch_start + BATCH_SIZE, N_TEST_CELLS))]
        batch_sentences, mask, _, _ = collator(cells)
        with torch.no_grad():
            token_embeddings = model.pe_embedding(batch_sentences.permute(1, 0).long())
            _, cell_embedding = model.forward(nn.functional.normalize(token_embeddings, dim=2), mask=mask)
        our_cell_embeddings.append(cell_embedding.numpy())

    np.testing.assert_allclose(np.vstack(our_cell_embeddings), uce_cell_embeddings, atol=1e-6)


def test_random_init_seed_gives_the_same_weights_and_differs_from_trained(prepared_dataset):
    uce_args, _ = uce_args_and_files(prepared_dataset)
    cpu = torch.device("cpu")
    random_a = load_uce_model(uce_args, cpu, random_init=True, random_init_seed=0)
    random_b = load_uce_model(uce_args, cpu, random_init=True, random_init_seed=0)
    trained = load_uce_model(uce_args, cpu, random_init=False, random_init_seed=None)

    first_layer = "transformer_encoder.layers.0.linear1.weight"
    assert torch.equal(random_a.state_dict()[first_layer], random_b.state_dict()[first_layer])
    assert not torch.equal(random_a.state_dict()[first_layer], trained.state_dict()[first_layer])


# --- The whole extractor ----------------------------------------------------


def test_store_holds_every_gene_token_of_every_cell(prepared_dataset, tmp_path, monkeypatch):
    root = run_extractor(prepared_dataset, tmp_path / "run", monkeypatch, "--num_workers", "0")

    assert root.attrs["completed"] is True
    assert root["layer_2/embeddings"].shape == (N_TEST_CELLS * 1024, 1280)
    assert set(np.asarray(root["metadata/cell_id"][:]).astype(str)) == {f"cell_{i}" for i in range(N_TEST_CELLS)}
    assert "" not in set(np.asarray(root["metadata/token_ensembl_id"][:]).astype(str))


def test_stopping_at_the_layer_gives_the_full_model_layer_output(prepared_dataset, tmp_path, monkeypatch):
    """The extractor runs only layers 1 to --layer, and that must not change the layer's output.

    The idea is to run the full 4-layer model on the same batches, read layer 2
    with a hook, and check the store holds exactly those values.
    """
    root = run_extractor(prepared_dataset, tmp_path / "run", monkeypatch, "--num_workers", "0")

    uce_args, uce_files = uce_args_and_files(prepared_dataset)
    full_model = load_uce_model(uce_args, torch.device("cpu"), random_init=False, random_init_seed=None)
    assert len(full_model.transformer_encoder.layers) == TEST_NLAYERS
    hook_output = {}
    full_model.transformer_encoder.layers[1].register_forward_hook(
        lambda layer, inputs, output: hook_output.update(layer_output=output)
    )
    sentences = SeededSentences(uce_files, uce_args, seed=0)
    collator = TokenCollator(uce_args, *load_token_metadata(uce_files))

    expected_rows = []
    for batch_start in range(0, N_TEST_CELLS, BATCH_SIZE):
        batch = collator([sentences[i] for i in range(batch_start, min(batch_start + BATCH_SIZE, N_TEST_CELLS))])
        with torch.no_grad():
            token_embeddings = full_model.pe_embedding(batch["sentences"].permute(1, 0))
            full_model.forward(nn.functional.normalize(token_embeddings, dim=2), mask=batch["mask"])
        layer_output = hook_output["layer_output"].permute(1, 0, 2)
        expected_rows.append(layer_output[batch["is_gene"]].numpy())

    np.testing.assert_array_equal(root["layer_2/embeddings"][:], np.vstack(expected_rows))


def test_workers_do_not_change_the_output(prepared_dataset, tmp_path, monkeypatch):
    without_workers = run_extractor(prepared_dataset, tmp_path / "no_workers", monkeypatch, "--num_workers", "0")
    with_workers = run_extractor(prepared_dataset, tmp_path / "workers", monkeypatch, "--num_workers", "2")

    np.testing.assert_array_equal(without_workers["layer_2/embeddings"][:], with_workers["layer_2/embeddings"][:])
    np.testing.assert_array_equal(
        np.asarray(without_workers["metadata/token_ensembl_id"][:]).astype(str),
        np.asarray(with_workers["metadata/token_ensembl_id"][:]).astype(str),
    )


def test_background_is_every_gene_in_the_store(prepared_dataset, tmp_path, monkeypatch):
    background_csv = tmp_path / "background_genes_uce.csv"
    root = run_extractor(
        prepared_dataset, tmp_path / "run", monkeypatch, "--num_workers", "0", "--background_csv", str(background_csv)
    )

    background = pd.read_csv(background_csv)["gene_ensembl_id"]
    assert set(background) == set(np.asarray(root["metadata/token_ensembl_id"][:]).astype(str))
    assert background.is_unique
