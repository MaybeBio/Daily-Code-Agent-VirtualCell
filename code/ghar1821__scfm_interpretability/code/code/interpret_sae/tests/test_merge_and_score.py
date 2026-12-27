"""Tests for Stage 2: merging partials by cell ID, and normalising.

The merge is where the redesign's key property lives: because partials are keyed by
cell ID rather than row position, Stage 1 can split rows anywhere and a cell may
appear in several tasks. These tests pin that, plus the normalisation order.
"""

import numpy as np
import pandas as pd
import pytest

from interpret_sae.merge_and_score import (
    compute_mean_activation_per_cell,
    load_compare_within_labels,
    merge_stage1_tasks_output,
    score_groups,
)

DICT_SIZE = 3


def _write_part(
    parts_dir,
    index,
    cell_ids,
    perturbed,
    activation_sum_per_cell,
    n_active_tokens_per_cell,
    feature_max,
):
    part = parts_dir / f"part_{index}"
    part.mkdir(parents=True, exist_ok=True)
    np.save(part / "cell_ids.npy", np.array(cell_ids, dtype=object))
    np.save(part / "cell_perturbed.npy", np.array(perturbed, dtype=object))
    np.save(
        part / "cell_sum.npy", np.asarray(activation_sum_per_cell, dtype=np.float32)
    )
    np.save(
        part / "cell_count.npy", np.asarray(n_active_tokens_per_cell, dtype=np.int32)
    )
    np.save(part / "feature_max.npy", np.asarray(feature_max, dtype=np.float32))


# ---------------------------------------------------------------------------
# Merging is keyed by cell ID, not position
# ---------------------------------------------------------------------------


def test_a_cell_seen_by_two_tasks_has_its_partials_summed(tmp_path):
    # cellB appears in both tasks -- exactly what happens when its rows straddle a
    # Stage 1 row boundary. Its sums and counts must add up.
    _write_part(
        tmp_path, 0,
        cell_ids=["cellA", "cellB"],
        perturbed=["GENE1", "GENE2"],
        activation_sum_per_cell=[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
        n_active_tokens_per_cell=[[1, 0, 0], [1, 0, 0]],
        feature_max=[2.0, 0.0, 0.0],
    )
    _write_part(
        tmp_path, 1,
        cell_ids=["cellB", "cellC"],
        perturbed=["GENE2", "GENE3"],
        activation_sum_per_cell=[[5.0, 0.0, 0.0], [7.0, 0.0, 0.0]],
        n_active_tokens_per_cell=[[2, 0, 0], [1, 0, 0]],
        feature_max=[7.0, 0.0, 0.0],
    )

    (
        cell_ids,
        perturbed,
        activation_sum_per_cell,
        n_active_tokens_per_cell,
        feature_max,
    ) = merge_stage1_tasks_output(activation_parts_dir=tmp_path, n_jobs=2)

    assert cell_ids.tolist() == ["cellA", "cellB", "cellC"]
    row = {c: i for i, c in enumerate(cell_ids.tolist())}
    assert activation_sum_per_cell[row["cellB"], 0] == pytest.approx(2.0 + 5.0)
    assert n_active_tokens_per_cell[row["cellB"], 0] == 1 + 2
    assert activation_sum_per_cell[row["cellA"], 0] == pytest.approx(1.0)
    assert perturbed[row["cellB"]] == "GENE2"


def test_parts_listing_cells_in_different_orders_still_land_correctly(tmp_path):
    # Task 1 lists its cells in the opposite order. Position-based merging would
    # swap their values; ID-based merging must not.
    _write_part(
        tmp_path, 0,
        cell_ids=["cellA", "cellB"],
        perturbed=["GENE1", "GENE2"],
        activation_sum_per_cell=[[10.0, 0, 0], [20.0, 0, 0]],
        n_active_tokens_per_cell=[[1, 0, 0], [1, 0, 0]],
        feature_max=[20.0, 0, 0],
    )
    _write_part(
        tmp_path, 1,
        cell_ids=["cellB", "cellA"],
        perturbed=["GENE2", "GENE1"],
        activation_sum_per_cell=[[200.0, 0, 0], [100.0, 0, 0]],
        n_active_tokens_per_cell=[[1, 0, 0], [1, 0, 0]],
        feature_max=[200.0, 0, 0],
    )

    cell_ids, _, activation_sum_per_cell, _, _ = merge_stage1_tasks_output(activation_parts_dir=tmp_path, n_jobs=2)
    row = {c: i for i, c in enumerate(cell_ids.tolist())}

    assert activation_sum_per_cell[row["cellA"], 0] == pytest.approx(110.0)
    assert activation_sum_per_cell[row["cellB"], 0] == pytest.approx(220.0)


def test_feature_max_is_reduced_as_a_max_not_a_sum(tmp_path):
    _write_part(tmp_path, 0, ["cellA"], ["G"], [[1.0, 0, 0]], [[1, 0, 0]], [3.0, 9.0, 0.0])
    _write_part(tmp_path, 1, ["cellB"], ["G"], [[1.0, 0, 0]], [[1, 0, 0]], [7.0, 2.0, 0.0])

    *_, feature_max = merge_stage1_tasks_output(activation_parts_dir=tmp_path, n_jobs=2)

    np.testing.assert_allclose(feature_max, [7.0, 9.0, 0.0])


def test_missing_stage1_output_raises(tmp_path):
    _write_part(tmp_path, 0, ["cellA"], ["G"], [[1.0, 0, 0]], [[1, 0, 0]], [1.0, 0, 0])
    with pytest.raises(FileNotFoundError, match="Stage 1 output missing"):
        merge_stage1_tasks_output(activation_parts_dir=tmp_path, n_jobs=2)


# ---------------------------------------------------------------------------
# Normalisation
# ---------------------------------------------------------------------------


def test_mean_activation_divides_by_max_then_count():
    # feature 0: sum 8 over 2 firing tokens, max 4 -> (8/4)/2 = 1.0
    activation_sum_per_cell = np.array([[8.0, 6.0, 0.0]])
    n_active_tokens_per_cell = np.array([[2, 3, 0]])
    feature_max = np.array([4.0, 2.0, 0.0], dtype=np.float32)

    result = compute_mean_activation_per_cell(
        activation_sum_per_cell, n_active_tokens_per_cell, feature_max, batch_size=10
    )

    assert result[0, 0] == pytest.approx(1.0)
    assert result[0, 1] == pytest.approx((6.0 / 2.0) / 3.0)


def test_mean_activation_order_matches_dividing_count_first():
    # The two orders are algebraically equal; this pins that we did not change the
    # value by choosing one.
    activation_sum_per_cell = np.array([[7.0, 5.0, 1.0]])
    n_active_tokens_per_cell = np.array([[3, 2, 1]])
    feature_max = np.array([2.0, 4.0, 8.0], dtype=np.float32)

    ours = compute_mean_activation_per_cell(
        activation_sum_per_cell, n_active_tokens_per_cell, feature_max, batch_size=10
    )
    other_order = (activation_sum_per_cell / n_active_tokens_per_cell) / feature_max

    np.testing.assert_allclose(ours[0], other_order[0], rtol=1e-6)


def test_zero_count_pairs_become_zero_not_nan():
    activation_sum_per_cell = np.array([[0.0, 5.0]])
    n_active_tokens_per_cell = np.array([[0, 1]])
    feature_max = np.array([1.0, 5.0], dtype=np.float32)

    result = compute_mean_activation_per_cell(
        activation_sum_per_cell, n_active_tokens_per_cell, feature_max, batch_size=10
    )

    assert result[0, 0] == 0.0
    assert np.isfinite(result).all()


def test_feature_that_never_fired_anywhere_stays_finite():
    # max 0 and count 0 for a dead feature: must not divide by zero.
    result = compute_mean_activation_per_cell(
        np.zeros((2, 2)), np.zeros((2, 2), dtype=np.int64),
        np.zeros(2, dtype=np.float32), batch_size=10,
    )
    assert np.isfinite(result).all()
    assert (result == 0).all()


def test_batching_does_not_change_the_result():
    rng = np.random.default_rng(0)
    activation_sum_per_cell = rng.random((17, DICT_SIZE)) * 10
    n_active_tokens_per_cell = rng.integers(0, 4, (17, DICT_SIZE))
    feature_max = np.array([2.0, 5.0, 1.0], dtype=np.float32)

    whole = compute_mean_activation_per_cell(
        activation_sum_per_cell, n_active_tokens_per_cell, feature_max, batch_size=1000
    )
    for batch in (1, 2, 5, 16):
        np.testing.assert_allclose(
            compute_mean_activation_per_cell(
                activation_sum_per_cell,
                n_active_tokens_per_cell,
                feature_max,
                batch_size=batch,
            ),
            whole,
        )


# ---------------------------------------------------------------------------
# Group scoring
# ---------------------------------------------------------------------------


def _gene_list(tmp_path, mapping):
    path = tmp_path / "perturbation_map.csv"
    pd.DataFrame(
        {"gene_symbol": list(mapping.keys()), "group": list(mapping.values())}
    ).to_csv(path, index=False)
    return path


def test_score_groups_writes_the_existing_per_group_layout(tmp_path):
    # Feature 0 separates GENE1 cells from controls; feature 1 does not.
    activations = np.array(
        [[0.9, 0.5, 0.0],
         [0.8, 0.5, 0.0],
         [0.7, 0.5, 0.0],
         [0.1, 0.5, 0.0],
         [0.0, 0.5, 0.0],
         [0.2, 0.5, 0.0]]
    )
    cell_ids = np.array([f"c{i}" for i in range(6)], dtype=object)
    perturbed = np.array(
        ["GENE1", "GENE1", "GENE1", "non-targeting", "non-targeting", "non-targeting"],
        dtype=object,
    )

    score_groups(
        normalised_mean_activation_per_cell=activations,
        cell_ids=cell_ids,
        condition_per_cell=perturbed,
        gene_list_path=_gene_list(
            tmp_path, {"GENE1": "groupX", "non-targeting": "non-targeting"}
        ),
        output_dir=tmp_path,
        auroc_threshold=0.7,
        min_cells=1,
        control_label="non-targeting",
    )

    group_dir = tmp_path / "analysis_per_group" / "0"
    assert (group_dir / "group.txt").read_text().strip() == "groupX"
    assert np.load(group_dir / "auroc_scores.npy").shape == (DICT_SIZE,)
    assert len(np.load(group_dir / "unique_cells.npy", allow_pickle=True)) == 6
    passing = pd.read_csv(group_dir / "features_passing_auroc_and_min_cells_0.7.csv")
    # Feature 0 fully separates the groups, so it must be retained.
    assert 0 in passing["feature"].tolist()

    # The combined CSV is written in the same process, from the same per-group
    # results.
    combined = pd.read_csv(tmp_path / "all_perturbed_features_0.7.csv")
    assert combined["group"].tolist() == ["groupX"] * len(passing)
    assert set(passing["feature"]) == set(combined["feature"])


def test_all_perturbed_features_has_one_group_column_per_source_group(tmp_path):
    """Two groups' passing features must land in one file, correctly labelled."""
    activations = np.array(
        [[0.9, 0.0], [0.8, 0.0], [0.1, 0.9], [0.0, 0.8], [0.5, 0.5], [0.5, 0.5]]
    )
    cell_ids = np.array([f"c{i}" for i in range(6)], dtype=object)
    perturbed = np.array(
        ["GENE1", "GENE1", "GENE2", "GENE2", "non-targeting", "non-targeting"],
        dtype=object,
    )

    score_groups(
        normalised_mean_activation_per_cell=activations,
        cell_ids=cell_ids,
        condition_per_cell=perturbed,
        gene_list_path=_gene_list(
            tmp_path,
            {"GENE1": "groupX", "GENE2": "groupY", "non-targeting": "non-targeting"},
        ),
        output_dir=tmp_path,
        auroc_threshold=0.6,
        min_cells=1,
        control_label="non-targeting",
    )

    combined = pd.read_csv(tmp_path / "all_perturbed_features_0.6.csv")
    assert set(combined["group"]) == {"groupX", "groupY"}
    # groupX's row must credit feature 0 (its separating feature), groupY's feature 1.
    assert set(combined.loc[combined["group"] == "groupX", "feature"]) == {0}
    assert set(combined.loc[combined["group"] == "groupY", "feature"]) == {1}


def test_all_auroc_scores_holds_every_feature_of_every_group(tmp_path):
    """all_auroc_scores.parquet: one row per (group, feature), group names sanitised."""
    activations = np.array(
        [[0.9, 0.0], [0.8, 0.0], [0.1, 0.9], [0.0, 0.8], [0.5, 0.5], [0.5, 0.5]]
    )
    cell_ids = np.array([f"c{i}" for i in range(6)], dtype=object)
    perturbed = np.array(
        ["GENE1", "GENE1", "GENE2", "GENE2", "non-targeting", "non-targeting"],
        dtype=object,
    )

    score_groups(
        normalised_mean_activation_per_cell=activations,
        cell_ids=cell_ids,
        condition_per_cell=perturbed,
        gene_list_path=_gene_list(
            tmp_path,
            {"GENE1": "group X", "GENE2": "group-Y", "non-targeting": "non-targeting"},
        ),
        output_dir=tmp_path,
        auroc_threshold=0.7,
        min_cells=1,
        control_label="non-targeting",
    )

    all_auroc = pd.read_parquet(tmp_path / "all_auroc_scores.parquet")
    assert list(all_auroc.columns) == ["group", "feature_idx", "auroc_score"]
    assert all_auroc["feature_idx"].dtype == np.int32
    assert all_auroc["auroc_score"].dtype == np.float32
    # Every feature of every group, not just the passing ones, and the same values
    # as the per-group auroc_scores.npy files.
    assert all_auroc["group"].tolist() == ["group_X", "group_X", "group_Y", "group_Y"]
    for index, group in enumerate(["group_X", "group_Y"]):
        group_auroc = np.load(tmp_path / "analysis_per_group" / str(index) / "auroc_scores.npy")
        np.testing.assert_allclose(
            all_auroc.loc[all_auroc["group"] == group, "auroc_score"], group_auroc, rtol=1e-6
        )


def test_all_auroc_scores_has_cell_subset_when_comparing_within(tmp_path):
    activations = np.array([[0.9], [0.1], [0.9], [0.1]])
    cell_ids = np.array(["c0", "c1", "c2", "c3"], dtype=object)
    labels = np.array(["stim", "ctrl", "stim", "ctrl"], dtype=object)
    cell_types = np.array(["B", "B", "T", "T"], dtype=object)

    score_groups(
        normalised_mean_activation_per_cell=activations,
        cell_ids=cell_ids,
        condition_per_cell=labels,
        output_dir=tmp_path,
        auroc_threshold=0.7,
        min_cells=1,
        control_label="ctrl",
        compare_within_label_per_cell=cell_types,
    )

    all_auroc = pd.read_parquet(tmp_path / "all_auroc_scores.parquet")
    assert list(all_auroc.columns) == ["group", "cell_subset", "feature_idx", "auroc_score"]
    assert all_auroc[["group", "cell_subset"]].values.tolist() == [["stim", "B"], ["stim", "T"]]


def test_group_with_no_cells_is_reported_not_silently_written(tmp_path, capsys):
    activations = np.array([[0.5], [0.5], [0.9]])
    cell_ids = np.array(["c0", "c1", "c2"], dtype=object)
    perturbed = np.array(["non-targeting", "non-targeting", "GENE1"], dtype=object)

    score_groups(
        normalised_mean_activation_per_cell=activations,
        cell_ids=cell_ids,
        condition_per_cell=perturbed,
        gene_list_path=_gene_list(
            tmp_path,
            {"GENE1": "groupX", "ABSENT": "groupY", "non-targeting": "non-targeting"},
        ),
        output_dir=tmp_path,
        auroc_threshold=0.7,
        min_cells=1,
        control_label="non-targeting",
    )

    # groupY (folder 1) has no cells, so it is reported and gets no results file.
    assert "[1] groupY: skipped, because there are no groupY cells to compare with the 2 control cells." in capsys.readouterr().out
    assert not (
        tmp_path / "analysis_per_group" / "1"
        / "features_passing_auroc_and_min_cells_0.7.csv"
    ).exists()
    # Only groupX goes into the combined file.
    combined = pd.read_csv(tmp_path / "all_perturbed_features_0.7.csv")
    assert set(combined["group"]) == {"groupX"}


# ---------------------------------------------------------------------------
# Group vs control designs without a gene list, and comparing within subsets
# ---------------------------------------------------------------------------


def test_without_gene_list_each_label_is_its_own_group(tmp_path):
    """Kang-style design: labels are ctrl/stim, no gene list, control is 'ctrl'."""
    activations = np.array(
        [[0.9, 0.5], [0.8, 0.5], [0.7, 0.5], [0.1, 0.5], [0.0, 0.5], [0.2, 0.5]]
    )
    cell_ids = np.array([f"c{i}" for i in range(6)], dtype=object)
    labels = np.array(["stim", "stim", "stim", "ctrl", "ctrl", "ctrl"], dtype=object)

    score_groups(
        normalised_mean_activation_per_cell=activations,
        cell_ids=cell_ids,
        condition_per_cell=labels,
        output_dir=tmp_path,
        auroc_threshold=0.7,
        min_cells=1,
        control_label="ctrl",
    )

    # Exactly one comparison, stim vs ctrl, and nothing for the control itself.
    group_dirs = sorted((tmp_path / "analysis_per_group").iterdir())
    assert [d.name for d in group_dirs] == ["0"]
    assert (group_dirs[0] / "group.txt").read_text().strip() == "stim"
    assert not (group_dirs[0] / "cell_subset.txt").exists()
    np.testing.assert_allclose(np.load(group_dirs[0] / "auroc_scores.npy")[0], 1.0)

    combined = pd.read_csv(tmp_path / "all_perturbed_features_0.7.csv")
    assert list(combined.columns) == ["group", "feature", "n_non_nt_cells_active"]
    assert set(combined["feature"]) == {0}


def test_compare_within_scores_each_subset_against_its_own_controls(tmp_path):
    """Each (group, subset) comparison uses only that subset's cells.

    Feature 0 is high in every B cell and low in every T cell, whatever the
    condition, so pooled over cell types it would look like a stim marker simply
    because stim has more B cells. Within each cell type it separates nothing.
    Feature 1 is high in stim cells of both cell types, so it separates stim from
    ctrl inside each one.
    """
    rows = [
        # (label, cell type, feature 0, feature 1)
        ("stim", "B", 0.9, 0.9),
        ("stim", "B", 0.9, 0.8),
        ("stim", "B", 0.9, 0.7),
        ("ctrl", "B", 0.9, 0.1),
        ("stim", "T", 0.1, 0.9),
        ("ctrl", "T", 0.1, 0.1),
        ("ctrl", "T", 0.1, 0.2),
        ("ctrl", "T", 0.1, 0.0),
    ]
    labels = np.array([row[0] for row in rows], dtype=object)
    cell_types = np.array([row[1] for row in rows], dtype=object)
    activations = np.array([[row[2], row[3]] for row in rows])
    cell_ids = np.array([f"c{i}" for i in range(len(rows))], dtype=object)

    score_groups(
        normalised_mean_activation_per_cell=activations,
        cell_ids=cell_ids,
        condition_per_cell=labels,
        output_dir=tmp_path,
        auroc_threshold=0.7,
        min_cells=1,
        control_label="ctrl",
        compare_within_label_per_cell=cell_types,
    )

    for index, cell_type in enumerate(["B", "T"]):
        group_dir = tmp_path / "analysis_per_group" / str(index)
        assert (group_dir / "group.txt").read_text().strip() == "stim"
        assert (group_dir / "cell_subset.txt").read_text().strip() == cell_type
        # Only this cell type's cells took part.
        used_cells = np.load(group_dir / "unique_cells.npy", allow_pickle=True)
        assert set(used_cells) == set(cell_ids[cell_types == cell_type])
        auroc = np.load(group_dir / "auroc_scores.npy")
        np.testing.assert_allclose(auroc, [0.5, 1.0])

    combined = pd.read_csv(tmp_path / "all_perturbed_features_0.7.csv")
    assert list(combined.columns) == [
        "group", "cell_subset", "feature", "n_non_nt_cells_active",
    ]
    assert combined[["cell_subset", "feature"]].values.tolist() == [["B", 1], ["T", 1]]


def test_subset_without_control_cells_is_skipped_loudly(tmp_path, capsys):
    activations = np.array([[0.9], [0.1], [0.9], [0.5]])
    cell_ids = np.array(["c0", "c1", "c2", "c3"], dtype=object)
    labels = np.array(["stim", "ctrl", "stim", "stim"], dtype=object)
    cell_types = np.array(["B", "B", "pDC", "pDC"], dtype=object)

    score_groups(
        normalised_mean_activation_per_cell=activations,
        cell_ids=cell_ids,
        condition_per_cell=labels,
        output_dir=tmp_path,
        auroc_threshold=0.7,
        min_cells=1,
        control_label="ctrl",
        compare_within_label_per_cell=cell_types,
    )

    assert "stim within pDC: skipped, because there are no control cells to compare the 2 stim cells with." in capsys.readouterr().out
    pdc_dir = tmp_path / "analysis_per_group" / "1"
    assert (pdc_dir / "cell_subset.txt").read_text().strip() == "pDC"
    assert not (pdc_dir / "auroc_scores.npy").exists()


def test_load_compare_within_labels_follows_cell_id_order(tmp_path):
    path = tmp_path / "cell_metadata.csv"
    # "NA" must stay the string "NA", not become a missing value.
    pd.DataFrame(
        {"cell_id": ["c1", "NA", "c0"], "cell_type": ["T", "B", "B"]}
    ).to_csv(path, index=False)

    subsets = load_compare_within_labels(cell_metadata_path=path, compare_within="cell_type", cell_ids=np.array(["c0", "NA", "c1"], dtype=object))

    assert subsets.tolist() == ["B", "B", "T"]


def test_load_compare_within_labels_raises_on_a_cell_missing_from_the_csv(tmp_path):
    path = tmp_path / "cell_metadata.csv"
    pd.DataFrame({"cell_id": ["c0"], "cell_type": ["B"]}).to_csv(path, index=False)

    with pytest.raises(KeyError, match="c1"):
        load_compare_within_labels(cell_metadata_path=path, compare_within="cell_type", cell_ids=np.array(["c0", "c1"], dtype=object))


def test_load_compare_within_labels_raises_on_a_duplicated_cell_id(tmp_path):
    path = tmp_path / "cell_metadata.csv"
    pd.DataFrame({"cell_id": ["c0", "c0"], "cell_type": ["B", "T"]}).to_csv(path, index=False)

    with pytest.raises(ValueError, match="more than once"):
        load_compare_within_labels(cell_metadata_path=path, compare_within="cell_type", cell_ids=np.array(["c0"], dtype=object))
