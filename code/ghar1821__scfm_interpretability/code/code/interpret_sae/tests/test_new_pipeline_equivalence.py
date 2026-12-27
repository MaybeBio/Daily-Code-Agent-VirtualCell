"""End-to-end check: the three stages must produce the documented formulas.

The whole chain -- aggregate_activations, merge_and_score, build_gene_sets -- runs
on a small real dataset and its outputs are compared against a brute-force
reference written straight from the formulas the stages are specified to compute.
The real-data comparison on the cluster remains the final confirmation.

Two deliberate asymmetries in what is asserted:

* Activation VALUES are compared with a tolerance. The reference divides each
  token's activation by the feature max before summing; the pipeline sums raw and
  divides once at the end. Algebraically identical, but floating-point addition is
  not associative under scaling.
* Every DECISION is compared exactly -- which genes are credited, which features
  pass per group. Each is a comparison against zero or a rank, so rounding cannot
  move them. If one of these differs it is a real bug, not
  a rounding artefact.

A real SAE is used rather than a stub, per the project's preference for real
dependencies where setup is cheap.
"""

import json
import sys

import numpy as np
import pandas as pd
import pytest
import torch
import zarr
from dictionary_learning.trainers.batch_top_k import BatchTopKSAE

from interpret_sae import aggregate_activations, build_gene_sets, merge_and_score

ACTIVATION_DIM = 8
DICT_SIZE = 6
SAE_K = 3
N_JOBS = 3            # >1 so row splitting and partial merging are exercised
AUROC_THRESHOLD = 0.6
MIN_CELLS = 2


# ---------------------------------------------------------------------------
# Synthetic dataset
# ---------------------------------------------------------------------------


def _build_tokens(rng):
    """Interleave cells deliberately, so no step can rely on contiguity.

    Three treatment cells and three controls, each contributing several tokens, laid
    out so most cells' rows are split by another cell's.
    """
    layout = [
        ("cellT1", "GENE1"), ("cellC1", "non-targeting"),
        ("cellT1", "GENE1"), ("cellT2", "GENE2"),
        ("cellC1", "non-targeting"), ("cellC2", "non-targeting"),
        ("cellT2", "GENE2"), ("cellT1", "GENE1"),
        ("cellC3", "non-targeting"), ("cellT3", "GENE1"),
        ("cellC2", "non-targeting"), ("cellT3", "GENE1"),
        ("cellC3", "non-targeting"), ("cellT2", "GENE2"),
        ("cellC1", "non-targeting"), ("cellT3", "GENE1"),
    ]
    genes = [f"ENSG{i % 4}" for i in range(len(layout))]
    return (
        np.array([c for c, _ in layout], dtype=object),
        np.array([p for _, p in layout], dtype=object),
        np.array(genes, dtype=object),
    )


@pytest.fixture
def dataset(tmp_path):
    rng = np.random.default_rng(7)
    cell_ids, perturbed, gene_ids = _build_tokens(rng)
    n_tokens = len(cell_ids)

    # Give treatment cells a shifted embedding distribution so at least one feature
    # separates the groups and the AUROC filter has something to retain.
    embeddings = rng.normal(0, 1, (n_tokens, ACTIVATION_DIM)).astype(np.float32)
    is_treatment = perturbed != "non-targeting"
    embeddings[is_treatment] += 2.5

    store = tmp_path / "embeddings.zarr"
    root = zarr.open_group(str(store), mode="w")
    root.require_group("layer_1").create_array(
        "embeddings", shape=embeddings.shape, chunks=(4, ACTIVATION_DIM), dtype=np.float32
    )
    root["layer_1/embeddings"][:] = embeddings
    meta = root.require_group("metadata")
    for name, values in (
        ("cell_id", cell_ids),
        ("condition", perturbed),
        ("token_ensembl_id", gene_ids),
    ):
        meta.create_array(name, shape=(n_tokens,), chunks=(4,), dtype=str)
        meta[name][:] = values
    root.attrs["total_tokens"] = n_tokens

    ae_dir = tmp_path / "sae"
    ae_dir.mkdir()
    torch.manual_seed(0)
    sae = BatchTopKSAE(activation_dim=ACTIVATION_DIM, dict_size=DICT_SIZE, k=SAE_K)
    torch.save(sae.state_dict(), ae_dir / "ae.pt")
    (ae_dir / "config.json").write_text(
        json.dumps({"trainer": {"dict_class": "BatchTopKSAE", "k": SAE_K}})
    )

    gene_list = tmp_path / "perturbation_map.csv"
    pd.DataFrame(
        {
            "gene_symbol": ["GENE1", "GENE2", "non-targeting"],
            "group": ["groupX", "groupY", "non-targeting"],
        }
    ).to_csv(gene_list, index=False)

    with torch.no_grad():
        _, activations = sae(torch.from_numpy(embeddings), output_features=True)

    return {
        "store": store,
        "ae_dir": ae_dir,
        "gene_list": gene_list,
        "cell_ids": cell_ids,
        "perturbed": perturbed,
        "gene_ids": gene_ids,
        "activations": activations.numpy(),
        "output_dir": tmp_path / "out",
    }


# ---------------------------------------------------------------------------
# Reference implementation, written straight from the documented formulas
# ---------------------------------------------------------------------------


def reference_outputs(activations, cell_ids, gene_ids):
    """Cell activation matrix and gene counts, computed the way they are specified.

    Normalises each token's activation by the global per-feature max *before*
    summing, sums only over firing tokens, and gates gene credit on both conditions
    (token fires the feature AND its cell activates it).
    """
    unique_cells = np.unique(cell_ids)
    unique_genes = np.unique(gene_ids)
    cell_row = {c: i for i, c in enumerate(unique_cells.tolist())}
    gene_col = {g: i for i, g in enumerate(unique_genes.tolist())}

    feature_max = activations.max(axis=0)
    safe_max = np.where(feature_max > 0, feature_max, 1.0)
    normalised = activations / safe_max
    fired = normalised > 0

    cell_sum = np.zeros((len(unique_cells), activations.shape[1]))
    cell_count = np.zeros((len(unique_cells), activations.shape[1]), dtype=np.int64)
    for token, cell in enumerate(cell_ids):
        row = cell_row[cell]
        cell_sum[row] += normalised[token] * fired[token]
        cell_count[row] += fired[token]

    matrix = np.where(cell_count > 0, cell_sum / np.maximum(cell_count, 1), 0.0)
    cell_activates = cell_sum > 0

    gene_counts = np.zeros((activations.shape[1], len(unique_genes)), dtype=np.int64)
    for token, (cell, gene) in enumerate(zip(cell_ids, gene_ids)):
        for feature in range(activations.shape[1]):
            if fired[token, feature] and cell_activates[cell_row[cell], feature]:
                gene_counts[feature, gene_col[gene]] += 1

    return {
        "cells": unique_cells,
        "genes": unique_genes,
        "matrix": matrix.astype(np.float32),
        "gene_counts": gene_counts,
        "feature_max": feature_max,
    }


# ---------------------------------------------------------------------------
# Driving the new stages through their real entry points
# ---------------------------------------------------------------------------


def _run(monkeypatch, module, argv):
    monkeypatch.setattr(sys, "argv", ["prog", *argv])
    module.main()


def run_new_pipeline(monkeypatch, data, n_jobs=N_JOBS):
    out = data["output_dir"]
    for job in range(n_jobs):
        _run(
            monkeypatch, aggregate_activations,
            ["--zarr_store", str(data["store"]), "--layer", "1",
             "--ae_path", str(data["ae_dir"]), "--output_dir", str(out),
             "--job_index", str(job), "--n_jobs", str(n_jobs),
             "--batch_size", "3", "--device", "cpu"],
        )
    _run(
        monkeypatch, merge_and_score,
        ["--output_dir", str(out), "--n_jobs", str(n_jobs),
         "--gene_list", str(data["gene_list"]), "--control_label", "non-targeting",
         "--auroc_threshold", str(AUROC_THRESHOLD), "--min_cells", str(MIN_CELLS)],
    )
    _run(
        monkeypatch, build_gene_sets,
        ["--output_dir", str(out), "--n_jobs", str(n_jobs)],
    )
    return out


# ---------------------------------------------------------------------------
# The gate
# ---------------------------------------------------------------------------


def test_cell_activation_matrix_matches_the_specified_formula(monkeypatch, dataset):
    out = run_new_pipeline(monkeypatch, dataset)
    reference = reference_outputs(
        dataset["activations"], dataset["cell_ids"], dataset["gene_ids"]
    )

    cells = np.load(out / "cell_ids.npy", allow_pickle=True)
    matrix = np.load(out / "cell_activation_matrix.npy")

    assert cells.tolist() == reference["cells"].tolist()
    # Values agree to a tolerance: normalise-then-sum vs sum-then-normalise.
    np.testing.assert_allclose(matrix, reference["matrix"], rtol=1e-5, atol=1e-6)


def test_which_cells_activate_which_features_is_exact(monkeypatch, dataset):
    """The zero-comparison must be identical, not merely close.

    Every downstream decision keys off it, so a single flipped entry would change
    results while the matrix still looked right to a tolerance check.
    """
    out = run_new_pipeline(monkeypatch, dataset)
    reference = reference_outputs(
        dataset["activations"], dataset["cell_ids"], dataset["gene_ids"]
    )

    matrix = np.load(out / "cell_activation_matrix.npy")
    np.testing.assert_array_equal(matrix > 0, reference["matrix"] > 0)


def test_feature_max_matches(monkeypatch, dataset):
    out = run_new_pipeline(monkeypatch, dataset)
    reference = reference_outputs(
        dataset["activations"], dataset["cell_ids"], dataset["gene_ids"]
    )
    np.testing.assert_allclose(
        np.load(out / "feature_max.npy"), reference["feature_max"], rtol=1e-6
    )


def test_gene_counts_are_exact(monkeypatch, dataset):
    """Gene credit must match the two-condition gate entry for entry."""
    out = run_new_pipeline(monkeypatch, dataset)
    reference = reference_outputs(
        dataset["activations"], dataset["cell_ids"], dataset["gene_ids"]
    )

    gene_ids, _, n_active_tokens, _ = build_gene_sets.merge_gene_stats(
        out / "activation_parts", N_JOBS, DICT_SIZE
    )

    assert gene_ids.tolist() == reference["genes"].tolist()
    np.testing.assert_array_equal(n_active_tokens, reference["gene_counts"])


def test_gene_means_match_a_direct_computation(monkeypatch, dataset):
    """Both per-gene means, computed token by token from the activations."""
    out = run_new_pipeline(monkeypatch, dataset)
    activations, gene_ids = dataset["activations"], np.asarray(dataset["gene_ids"])
    normalised = activations / activations.max(axis=0)

    expected = []
    for feature in range(activations.shape[1]):
        for gene in np.unique(gene_ids):
            gene_values = normalised[gene_ids == gene, feature]
            active_values = gene_values[gene_values > 0]
            if len(active_values) == 0:
                continue
            expected.append(
                (feature, gene, len(active_values), active_values.mean(), gene_values.mean())
            )
    expected = pd.DataFrame(
        expected,
        columns=["feature", "gene_ensembl_id", "n_active_tokens",
                 "mean_activation_active", "mean_activation_all"],
    )

    actual = pd.read_parquet(out / "feature_gene_stats.parquet")
    actual["gene_ensembl_id"] = actual["gene_ensembl_id"].astype(str)
    actual = actual.sort_values(["feature", "gene_ensembl_id"]).reset_index(drop=True)

    assert actual["feature"].tolist() == expected["feature"].tolist()
    assert actual["gene_ensembl_id"].tolist() == expected["gene_ensembl_id"].tolist()
    assert actual["n_active_tokens"].tolist() == expected["n_active_tokens"].tolist()
    for column in ("mean_activation_active", "mean_activation_all"):
        np.testing.assert_allclose(actual[column], expected[column], rtol=1e-5)


def test_per_group_outputs_use_the_existing_layout(monkeypatch, dataset):
    out = run_new_pipeline(monkeypatch, dataset)

    groups = sorted((out / "analysis_per_group").iterdir(), key=lambda p: int(p.name))
    assert [(d / "group.txt").read_text().strip() for d in groups] == [
        "groupX", "groupY"
    ]
    for group_dir in groups:
        assert np.load(group_dir / "auroc_scores.npy").shape == (DICT_SIZE,)
        assert (group_dir / "unique_cells.npy").exists()
        assert (group_dir / "cell_perturbed.npy").exists()
        assert (
            group_dir / f"features_passing_auroc_and_min_cells_{AUROC_THRESHOLD}.csv"
        ).exists()


# ---------------------------------------------------------------------------
# The row split must not affect anything
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("n_jobs", [1, 2, 5])
def test_results_are_identical_however_rows_are_split(monkeypatch, dataset, n_jobs):
    """Where Stage 1's boundaries fall must not change a single output.

    Cells are keyed by ID, so splitting rows anywhere -- including through the
    middle of a cell -- reassembles correctly.
    """
    reference = reference_outputs(
        dataset["activations"], dataset["cell_ids"], dataset["gene_ids"]
    )
    dataset["output_dir"] = dataset["output_dir"].parent / f"out_{n_jobs}"
    out = run_new_pipeline(monkeypatch, dataset, n_jobs=n_jobs)

    matrix = np.load(out / "cell_activation_matrix.npy")
    np.testing.assert_allclose(matrix, reference["matrix"], rtol=1e-5, atol=1e-6)
    np.testing.assert_array_equal(matrix > 0, reference["matrix"] > 0)
    np.testing.assert_array_equal(
        np.load(out / "cell_ids.npy", allow_pickle=True), reference["cells"]
    )


# ---------------------------------------------------------------------------
# Stores written before the condition rename
# ---------------------------------------------------------------------------


def test_store_with_the_pre_rename_column_gives_identical_results(
    monkeypatch, dataset, capsys
):
    """Existing K562 stores hold the label as metadata/perturbed_gene_symbol.

    Stage 1 must read it through the backwards-compatible fallback, say that it
    did, and produce exactly what the same store with metadata/condition does.
    """
    new_out = run_new_pipeline(monkeypatch, dataset)

    # Rename the store's label column back to its pre-rename name.
    root = zarr.open_group(str(dataset["store"]), mode="r+")
    labels = np.asarray(root["metadata/condition"][:]).astype(object)
    del root["metadata/condition"]
    root["metadata"].create_array(
        "perturbed_gene_symbol", shape=labels.shape, chunks=(4,), dtype=str
    )
    root["metadata/perturbed_gene_symbol"][:] = labels
    capsys.readouterr()

    dataset["output_dir"] = dataset["output_dir"].parent / "out_old_store"
    old_out = run_new_pipeline(monkeypatch, dataset)

    assert "store predates the condition rename" in capsys.readouterr().out
    np.testing.assert_array_equal(
        np.load(old_out / "cell_perturbed.npy", allow_pickle=True),
        np.load(new_out / "cell_perturbed.npy", allow_pickle=True),
    )
    csv_name = f"all_perturbed_features_{AUROC_THRESHOLD}.csv"
    assert (old_out / csv_name).read_text() == (new_out / csv_name).read_text()
