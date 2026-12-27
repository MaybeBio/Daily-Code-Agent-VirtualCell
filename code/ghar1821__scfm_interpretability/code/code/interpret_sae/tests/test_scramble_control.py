"""Tests for the scrambled control implemented inside Stage 1.

The control shuffles which metadata row each activation is labelled with, across the
whole dataset. Every task builds the same shuffled order from the seed alone, then takes
its own slice of it.

The load-bearing test here is convergence: the same seed at different task counts must
give an identical matrix. That single assertion covers three things at once -- the order
depending on the seed and nothing else, the tasks agreeing without coordinating, and the
merge being keyed by cell id rather than position. A scrambled run scatters nearly every
cell across every task, so it exercises the non-contiguity handling far harder than a
normal run, where a cell splits across at most two adjacent tasks.

The last test checks the control actually controls for something: a scrambled run must
destroy discrimination that the same data unscrambled clearly shows. Without it every
structural test could pass while the control was vacuous.
"""

import json
import sys

import numpy as np
import pandas as pd
import pytest
import torch
import zarr
from dictionary_learning.trainers.batch_top_k import BatchTopKSAE

from interpret_sae import aggregate_activations, merge_and_score
from interpret_sae.aggregate_activations import (
    extract_labels,
    infer_row_range,
    shuffled_row_order,
)

ACTIVATION_DIM = 8
DICT_SIZE = 6
SAE_K = 3
SEED = 7


# ---------------------------------------------------------------------------
# The shuffled row order
# ---------------------------------------------------------------------------


def test_order_depends_on_the_seed_and_nothing_else():
    """Every task must build the identical order, so it cannot depend on the task.

    If this were derived per task, the output would silently change with the task
    count -- which is exactly what the convergence test below would then catch.
    """
    assert np.array_equal(shuffled_row_order(SEED, 500), shuffled_row_order(SEED, 500))
    assert not np.array_equal(
        shuffled_row_order(SEED, 500), shuffled_row_order(SEED + 1, 500)
    )


def test_order_is_a_permutation():
    order = shuffled_row_order(SEED, 1000)
    assert sorted(order.tolist()) == list(range(1000))


def test_order_is_int32_while_it_fits():
    """One entry per token, so the dtype is worth 4.3GB at layer 17's scale."""
    assert shuffled_row_order(SEED, 1000).dtype == np.int32


@pytest.mark.parametrize("n_rows, n_jobs", [(1000, 1), (1000, 3), (137, 5), (100, 7)])
def test_every_metadata_row_is_used_exactly_once(n_rows, n_jobs):
    """Slicing the shared order across tasks must consume every row once.

    Includes task counts that divide the row count unevenly, since that is where an
    off-by-one would hide.
    """
    order = shuffled_row_order(SEED, n_rows)
    used = []
    for job in range(n_jobs):
        start, end = infer_row_range(n_rows, job, n_jobs)
        used.extend(order[start:end].tolist())

    assert sorted(used) == list(range(n_rows))


def test_extract_labels_matches_a_direct_index(tmp_path):
    values = np.array([f"v{i}" for i in range(137)], dtype=object)
    root = zarr.open_group(str(tmp_path / "s.zarr"), mode="w")
    column = root.create_array("col", shape=(137,), chunks=(7,), dtype=str)
    column[:] = values

    rows = shuffled_row_order(SEED, 137)[10:50]
    # The read block size is an I/O detail and must not change what comes back.
    for rows_per_read in (1, 5, 13, 10_000):
        got = extract_labels(root["col"], rows, rows_per_read=rows_per_read)
        assert list(got) == list(values[rows])


def test_extract_labels_rejects_out_of_range_rows(tmp_path):
    root = zarr.open_group(str(tmp_path / "s.zarr"), mode="w")
    column = root.create_array("col", shape=(3,), chunks=(3,), dtype=str)
    column[:] = np.array(["a", "b", "c"], dtype=object)

    with pytest.raises(ValueError, match="beyond the column"):
        extract_labels(root["col"], np.array([0, 99]))


# ---------------------------------------------------------------------------
# End-to-end fixture
# ---------------------------------------------------------------------------


def _build_dataset(tmp_path, n_cells=6, tokens_per_cell=5, separating=True):
    """A small store whose treatment cells are separable, so scrambling has an effect.

    Cells are laid out contiguously, as the real extractor writes them.
    """
    rng = np.random.default_rng(3)
    cell_ids, perturbed, gene_ids = [], [], []
    for cell in range(n_cells):
        treatment = cell < n_cells // 2
        for token in range(tokens_per_cell):
            cell_ids.append(f"cell{cell}")
            perturbed.append("GENE1" if treatment else "non-targeting")
            gene_ids.append(f"ENSG{token % 3}")

    n_tokens = len(cell_ids)
    embeddings = rng.normal(0, 1, (n_tokens, ACTIVATION_DIM)).astype(np.float32)
    if separating:
        # Push treatment cells' embeddings apart so at least one feature discriminates.
        is_treatment = np.array([p != "non-targeting" for p in perturbed])
        embeddings[is_treatment] += 3.0

    store = tmp_path / "embeddings.zarr"
    root = zarr.open_group(str(store), mode="w")
    root.require_group("layer_1").create_array(
        "embeddings",
        shape=embeddings.shape,
        chunks=(4, ACTIVATION_DIM),
        dtype=np.float32,
    )
    root["layer_1/embeddings"][:] = embeddings
    meta = root.require_group("metadata")
    for name, values in (
        ("cell_id", cell_ids),
        ("condition", perturbed),
        ("token_ensembl_id", gene_ids),
    ):
        meta.create_array(name, shape=(n_tokens,), chunks=(4,), dtype=str)
        meta[name][:] = np.array(values, dtype=object)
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
            "gene_symbol": ["GENE1", "non-targeting"],
            "group": ["groupX", "non-targeting"],
        }
    ).to_csv(gene_list, index=False)

    return {
        "store": store,
        "ae_dir": ae_dir,
        "gene_list": gene_list,
        "n_tokens": n_tokens,
    }


def _run_chain(monkeypatch, data, out_dir, n_jobs, scramble_seed=None):
    """Stage 1 across n_jobs tasks, then Stage 2. Returns the output directory."""
    for job in range(n_jobs):
        argv = [
            "--zarr_store",
            str(data["store"]),
            "--layer",
            "1",
            "--ae_path",
            str(data["ae_dir"]),
            "--output_dir",
            str(out_dir),
            "--job_index",
            str(job),
            "--n_jobs",
            str(n_jobs),
            "--batch_size",
            "3",
            "--device",
            "cpu",
        ]
        if scramble_seed is not None:
            argv += ["--scramble_seed", str(scramble_seed)]
        monkeypatch.setattr(sys, "argv", ["prog", *argv])
        aggregate_activations.main()

    monkeypatch.setattr(
        sys,
        "argv",
        [
            "prog",
            "--output_dir",
            str(out_dir),
            "--n_jobs",
            str(n_jobs),
            "--gene_list",
            str(data["gene_list"]),
            "--control_label",
            "non-targeting",
            "--auroc_threshold",
            "0.6",
            "--min_cells",
            "1",
        ],
    )
    merge_and_score.main()
    return out_dir


# ---------------------------------------------------------------------------
# Convergence -- the load-bearing test
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("n_jobs", [1, 2, 3, 5])
def test_same_seed_different_task_counts_give_identical_results(
    monkeypatch, tmp_path, n_jobs
):
    """A scrambled run must not depend on how the rows were split across tasks.

    This covers, in one assertion: the shuffled order coming from the seed alone, every
    task agreeing on it without coordinating, and the merge being keyed by cell id
    rather than position. A scrambled run spreads nearly every cell over every task, so
    a position-based merge would produce visibly different numbers here.
    """
    data = _build_dataset(tmp_path)

    baseline = _run_chain(
        monkeypatch, data, tmp_path / "out_1", n_jobs=1, scramble_seed=SEED
    )
    actual = _run_chain(
        monkeypatch, data, tmp_path / f"out_{n_jobs}", n_jobs=n_jobs, scramble_seed=SEED
    )

    np.testing.assert_array_equal(
        np.load(baseline / "cell_ids.npy", allow_pickle=True),
        np.load(actual / "cell_ids.npy", allow_pickle=True),
    )
    np.testing.assert_allclose(
        np.load(baseline / "cell_activation_matrix.npy"),
        np.load(actual / "cell_activation_matrix.npy"),
        rtol=1e-6,
        atol=1e-7,
    )


def test_a_cell_really_does_span_several_tasks_when_scrambled(tmp_path):
    """Assert the premise of the convergence test rather than trusting it.

    If the shuffle happened to keep each cell's rows inside one task, the test above
    would pass without ever exercising the case it exists for.
    """
    data = _build_dataset(tmp_path)
    n_rows, n_jobs = data["n_tokens"], 3
    order = shuffled_row_order(SEED, n_rows)

    root = zarr.open_group(str(data["store"]), mode="r")
    cell_ids = np.asarray(root["metadata/cell_id"]).astype(object)

    tasks_per_cell = {}
    for job in range(n_jobs):
        start, end = infer_row_range(n_rows, job, n_jobs)
        for cell in set(cell_ids[order[start:end]].tolist()):
            tasks_per_cell.setdefault(cell, set()).add(job)

    spanning = [cell for cell, tasks in tasks_per_cell.items() if len(tasks) > 1]
    assert spanning, "no cell spanned multiple tasks — the convergence test is vacuous"


# ---------------------------------------------------------------------------
# Labels stay together, and the control actually controls
# ---------------------------------------------------------------------------


def test_the_three_label_columns_are_shuffled_together(monkeypatch, tmp_path):
    """A cell must keep one perturbation label after shuffling.

    All three columns share the shuffled order, so a token's labels travel together.
    Each cell should therefore keep its own condition from the unscrambled data.
    """
    data = _build_dataset(tmp_path)
    out = _run_chain(monkeypatch, data, tmp_path / "out", n_jobs=2, scramble_seed=SEED)

    cell_ids = np.load(out / "cell_ids.npy", allow_pickle=True)
    perturbed = np.load(out / "cell_perturbed.npy", allow_pickle=True)
    # _build_dataset labels the first half of the cells GENE1 and the rest non-targeting.
    n_cells = len(cell_ids)
    for cell_id, label in zip(cell_ids, perturbed):
        cell_number = int(cell_id.removeprefix("cell"))
        expected = "GENE1" if cell_number < n_cells // 2 else "non-targeting"
        assert label == expected, f"{cell_id} was labelled {label}, expected {expected}"


def test_scrambling_is_reproducible_and_seed_dependent(monkeypatch, tmp_path):
    data = _build_dataset(tmp_path)

    first = _run_chain(monkeypatch, data, tmp_path / "a", 2, scramble_seed=SEED)
    again = _run_chain(monkeypatch, data, tmp_path / "b", 2, scramble_seed=SEED)
    other = _run_chain(monkeypatch, data, tmp_path / "c", 2, scramble_seed=SEED + 1)

    matrix = lambda p: np.load(p / "cell_activation_matrix.npy")  # noqa: E731
    np.testing.assert_array_equal(matrix(first), matrix(again))
    assert not np.array_equal(matrix(first), matrix(other))


def test_provenance_is_recorded(monkeypatch, tmp_path):
    data = _build_dataset(tmp_path)
    out = _run_chain(monkeypatch, data, tmp_path / "out", 2, scramble_seed=SEED)

    manifest = json.loads(
        (out / "activation_parts" / "part_0" / "scramble.json").read_text()
    )
    assert manifest["scramble_seed"] == SEED
    assert manifest["n_jobs"] == 2
    assert manifest["n_rows_total"] == data["n_tokens"]


def test_an_unscrambled_run_writes_no_scramble_manifest(monkeypatch, tmp_path):
    data = _build_dataset(tmp_path)
    out = _run_chain(monkeypatch, data, tmp_path / "out", 2)

    assert not (out / "activation_parts" / "part_0" / "scramble.json").exists()


def test_scrambling_destroys_the_discrimination_the_real_run_finds(
    monkeypatch, tmp_path
):
    """The control must actually control for something.

    Built so the unscrambled run separates treatment from control cleanly. Scrambling
    reassigns activations to random cells, so that separation must collapse. Every other
    test in this file could pass while the control was vacuous; this is the one that
    would notice.
    """
    data = _build_dataset(tmp_path, n_cells=8, tokens_per_cell=6, separating=True)

    real = _run_chain(monkeypatch, data, tmp_path / "real", n_jobs=2)
    scrambled = _run_chain(
        monkeypatch, data, tmp_path / "scrambled", n_jobs=2, scramble_seed=SEED
    )

    def best_auroc(out):
        scores = np.load(out / "analysis_per_group" / "0" / "auroc_scores.npy")
        # Distance from chance in either direction: a feature that perfectly
        # anti-correlates is just as discriminative as one that correlates.
        return np.nanmax(np.abs(scores - 0.5))

    assert best_auroc(real) > best_auroc(scrambled), (
        f"scrambling did not weaken discrimination: real={best_auroc(real):.3f} "
        f"scrambled={best_auroc(scrambled):.3f}"
    )
