"""Tests for Stage 1 aggregation.

These pin the properties the redesign rests on, rather than just exercising code:

- Splitting rows across tasks gives the same totals as one task, in any order.
  This is what replaces the old assumption that a cell's rows are contiguous.
- Gene credit on the firing mask alone matches the two-condition form the current
  pipeline uses (token fires AND cell activates).
- A running per-feature max equals the max taken over everything at once.
"""

import numpy as np
import pytest
import torch

from interpret_sae.aggregate_activations import (
    add_batch_to_cell_totals,
    add_batch_to_gene_totals,
    infer_row_range,
)

DICT_SIZE = 4


def _accumulate(
    activations, cell_index_per_token, gene_index_per_token, n_cells, n_genes
):
    """Add one batch to fresh totals, as main() does, and return the totals."""
    activation_sum_per_cell = torch.zeros((n_cells, DICT_SIZE), dtype=torch.float32)
    n_active_tokens_per_cell = torch.zeros((n_cells, DICT_SIZE), dtype=torch.float32)
    feature_max = torch.zeros(DICT_SIZE, dtype=torch.float32)
    n_active_tokens_per_gene = np.zeros((DICT_SIZE, n_genes), dtype=np.int32)
    activation_sum_per_gene = np.zeros((DICT_SIZE, n_genes), dtype=np.float32)

    batch_activations = torch.tensor(activations, dtype=torch.float32)
    torch.maximum(
        input=feature_max, other=batch_activations.max(dim=0).values, out=feature_max
    )
    add_batch_to_cell_totals(
        batch_activations=batch_activations,
        cell_index_per_token=np.asarray(cell_index_per_token),
        activation_sum_per_cell=activation_sum_per_cell,
        n_active_tokens_per_cell=n_active_tokens_per_cell,
    )
    add_batch_to_gene_totals(
        batch_activations=batch_activations,
        gene_index_per_token=np.asarray(gene_index_per_token),
        activation_sum_per_gene=activation_sum_per_gene,
        n_active_tokens_per_gene=n_active_tokens_per_gene,
    )
    return (
        activation_sum_per_cell.numpy(),
        n_active_tokens_per_cell.numpy(),
        feature_max.numpy(),
        n_active_tokens_per_gene,
    )


# ---------------------------------------------------------------------------
# Row splitting
# ---------------------------------------------------------------------------


def test_row_ranges_tile_the_axis_exactly():
    n_rows, n_jobs = 100, 8
    ranges = [infer_row_range(n_rows, i, n_jobs) for i in range(n_jobs)]
    assert ranges[0][0] == 0
    assert ranges[-1][1] == n_rows
    for (_, earlier_end), (later_start, _) in zip(ranges, ranges[1:]):
        assert earlier_end == later_start  # no gap, no overlap
    assert sum(end - start for start, end in ranges) == n_rows


@pytest.mark.parametrize("n_rows, n_jobs", [(10, 3), (16, 5), (1000, 7), (8, 8)])
def test_no_task_is_ever_empty_and_the_axis_is_fully_covered(n_rows, n_jobs):
    """Indivisible totals must spread the remainder, not leave a trailing empty task.

    Ceiling division gives every task the same size and starves the last one, which
    then fails at submission time for job counts that don't divide evenly.
    """
    ranges = [infer_row_range(n_rows, i, n_jobs) for i in range(n_jobs)]

    assert all(end > start for start, end in ranges)
    assert sum(end - start for start, end in ranges) == n_rows
    assert ranges[0][0] == 0 and ranges[-1][1] == n_rows
    # Sizes differ by at most one, so the work is evenly spread.
    sizes = [end - start for start, end in ranges]
    assert max(sizes) - min(sizes) <= 1


def test_row_range_rejects_bad_job_index():
    with pytest.raises(ValueError, match="out of range"):
        infer_row_range(100, 8, 8)


def test_row_range_rejects_more_jobs_than_rows():
    with pytest.raises(ValueError, match="exceeds the"):
        infer_row_range(5, 0, 10)


# ---------------------------------------------------------------------------
# The property that replaces contiguity
# ---------------------------------------------------------------------------


def test_splitting_a_cell_across_tasks_gives_the_same_totals():
    # One cell's four tokens, processed whole vs split 2+2. Stage 2 adds the
    # partials, so the sums and counts must agree either way.
    activations = np.array(
        [
            [1.0, 0.0, 2.0, 0.0],
            [0.0, 3.0, 0.0, 0.0],
            [4.0, 0.0, 0.0, 5.0],
            [0.0, 0.0, 6.0, 0.0],
        ]
    )
    cell_index_per_token = [0, 0, 0, 0]
    gene_index_per_token = [0, 1, 0, 2]

    whole_sum, whole_count, whole_max, whole_genes = _accumulate(
        activations, cell_index_per_token, gene_index_per_token, n_cells=1, n_genes=3
    )

    first = _accumulate(
        activations[:2], cell_index_per_token[:2], gene_index_per_token[:2], 1, 3
    )
    second = _accumulate(
        activations[2:], cell_index_per_token[2:], gene_index_per_token[2:], 1, 3
    )

    np.testing.assert_allclose(first[0] + second[0], whole_sum)
    np.testing.assert_array_equal(first[1] + second[1], whole_count)
    np.testing.assert_array_equal(first[3] + second[3], whole_genes)
    # The max is reduced across tasks rather than summed.
    np.testing.assert_allclose(np.maximum(first[2], second[2]), whole_max)


def test_interleaved_cells_aggregate_correctly():
    # Two cells whose rows alternate -- the worst case for any design that assumed
    # a cell's rows sit together.
    activations = np.array(
        [
            [1.0, 0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0, 0.0],
            [3.0, 0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0, 0.0],
        ]
    )
    cell_index_per_token = [0, 1, 0, 1]  # cellA, cellB, cellA, cellB
    activation_sum_per_cell, n_active_tokens_per_cell, _, _ = _accumulate(
        activations, cell_index_per_token, [0] * 4, 2, 1
    )

    np.testing.assert_allclose(activation_sum_per_cell[0, 0], 1.0 + 3.0)
    np.testing.assert_allclose(activation_sum_per_cell[1, 0], 2.0 + 4.0)
    np.testing.assert_array_equal(n_active_tokens_per_cell[:, 0], [2, 2])


def test_partial_merge_order_does_not_matter():
    activations = np.array([[1.0, 2.0, 0.0, 0.0], [0.0, 3.0, 4.0, 0.0]])
    a = _accumulate(activations[:1], [0], [0], 1, 1)
    b = _accumulate(activations[1:], [0], [0], 1, 1)
    np.testing.assert_allclose(a[0] + b[0], b[0] + a[0])
    np.testing.assert_allclose(np.maximum(a[2], b[2]), np.maximum(b[2], a[2]))


# ---------------------------------------------------------------------------
# Only firing tokens contribute
# ---------------------------------------------------------------------------


def test_non_firing_tokens_contribute_to_neither_sum_nor_count():
    # Feature 3 never fires, so its mean must be undefined (count 0), not 0/n.
    activations = np.array([[5.0, 0.0, 0.0, 0.0], [0.0, 7.0, 0.0, 0.0]])
    activation_sum_per_cell, n_active_tokens_per_cell, _, _ = _accumulate(
        activations, [0, 0], [0, 0], 1, 1
    )

    np.testing.assert_allclose(activation_sum_per_cell[0], [5.0, 7.0, 0.0, 0.0])
    np.testing.assert_array_equal(n_active_tokens_per_cell[0], [1, 1, 0, 0])


def test_mean_is_over_firing_tokens_only():
    # Feature 0 fires in one of two tokens. Its mean must be 6.0, not 3.0.
    activations = np.array([[6.0, 1.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]])
    activation_sum_per_cell, n_active_tokens_per_cell, _, _ = _accumulate(
        activations, [0, 0], [0, 0], 1, 1
    )

    mean = np.where(
        n_active_tokens_per_cell > 0,
        activation_sum_per_cell / np.maximum(n_active_tokens_per_cell, 1),
        0.0,
    )
    assert mean[0, 0] == pytest.approx(6.0)
    assert mean[0, 1] == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# Gene credit: firing mask alone must match the two-condition form
# ---------------------------------------------------------------------------


def _gene_counts_two_condition(
    activations, cell_index_per_token, gene_index_per_token, n_cells, n_genes
):
    """The current pipeline's rule: token fires the feature AND its cell activates it.

    cell_activates is derived from the cell's complete summed activation, exactly as
    Stage 2 -> Stage 3 does today.
    """
    activations = np.asarray(activations)
    cell_index_per_token = np.asarray(cell_index_per_token)
    fired = activations > 0

    activation_sum_per_cell = np.zeros((n_cells, activations.shape[1]))
    np.add.at(activation_sum_per_cell, cell_index_per_token, activations * fired)
    cell_activates = activation_sum_per_cell > 0

    counts = np.zeros((activations.shape[1], n_genes), dtype=np.int32)
    for token, (row, gene) in enumerate(
        zip(cell_index_per_token, gene_index_per_token)
    ):
        for feature in range(activations.shape[1]):
            if fired[token, feature] and cell_activates[row, feature]:
                counts[feature, gene] += 1
    return counts


@pytest.mark.parametrize(
    "activations, cell_index_per_token, gene_index_per_token, n_cells, n_genes",
    [
        # A cell with a firing token, and features it never fires.
        ([[1.0, 0.0, 0.0, 0.0], [0.0, 2.0, 0.0, 0.0]], [0, 0], [0, 1], 1, 2),
        # Two cells, one silent on a feature the other fires.
        ([[1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 3.0, 0.0]], [0, 1], [0, 0], 2, 1),
        # Interleaved rows.
        (
            [[1.0, 1.0, 0.0, 0.0], [2.0, 0.0, 0.0, 0.0], [0.0, 5.0, 0.0, 1.0]],
            [0, 1, 0],
            [0, 1, 2],
            2,
            3,
        ),
        # Nothing fires at all.
        ([[0.0, 0.0, 0.0, 0.0]], [0], [0], 1, 1),
    ],
)
def test_firing_mask_alone_matches_the_two_condition_gate(
    activations, cell_index_per_token, gene_index_per_token, n_cells, n_genes
):
    """The cell-level condition never excludes a firing token, so it can be dropped.

    If this ever fails, counting every active token in add_batch_to_gene_totals is
    wrong, and the cell-level condition has to be applied from the finished cell
    matrix instead.
    """
    _, _, _, ours = _accumulate(
        activations, cell_index_per_token, gene_index_per_token, n_cells, n_genes
    )
    theirs = _gene_counts_two_condition(
        activations, cell_index_per_token, gene_index_per_token, n_cells, n_genes
    )
    np.testing.assert_array_equal(ours, theirs)


def test_gene_credit_counts_repeats_of_the_same_gene():
    # Two tokens of the same gene both firing feature 0 -> a count of 2, not 1.
    activations = np.array([[1.0, 0.0, 0.0, 0.0], [2.0, 0.0, 0.0, 0.0]])
    _, _, _, n_active_tokens_per_gene = _accumulate(activations, [0, 0], [0, 0], 1, 1)
    assert n_active_tokens_per_gene[0, 0] == 2


# ---------------------------------------------------------------------------
# Running max
# ---------------------------------------------------------------------------


def test_running_max_equals_the_global_max():
    activations = np.array(
        [[1.0, 9.0, 0.0, 0.0], [5.0, 2.0, 0.0, 0.0], [3.0, 4.0, 7.0, 0.0]]
    )
    expected = activations.max(axis=0)

    for split in (1, 2):
        first = _accumulate(activations[:split], [0] * split, [0] * split, 1, 1)
        rest = len(activations) - split
        second = _accumulate(activations[split:], [0] * rest, [0] * rest, 1, 1)
        np.testing.assert_allclose(np.maximum(first[2], second[2]), expected)


# ---------------------------------------------------------------------------
# Gene count serialisation
# ---------------------------------------------------------------------------


def test_gene_activation_sum_adds_only_active_tokens_per_gene():
    # Tokens 0 and 2 are gene 0, token 1 is gene 1. Feature 0 fires on all three;
    # feature 1 fires only on token 2.
    activations = torch.tensor(
        [[1.0, 0.0, 0.0, 0.0], [2.0, 0.0, 0.0, 0.0], [3.0, 4.0, 0.0, 0.0]]
    )
    n_active_tokens_per_gene = np.zeros((DICT_SIZE, 2), dtype=np.int32)
    activation_sum_per_gene = np.zeros((DICT_SIZE, 2), dtype=np.float32)

    add_batch_to_gene_totals(
        batch_activations=activations,
        gene_index_per_token=np.array([0, 1, 0]),
        activation_sum_per_gene=activation_sum_per_gene,
        n_active_tokens_per_gene=n_active_tokens_per_gene,
    )

    expected_sum = np.zeros((DICT_SIZE, 2), dtype=np.float32)
    expected_sum[0] = [1.0 + 3.0, 2.0]
    expected_sum[1] = [4.0, 0.0]
    np.testing.assert_allclose(activation_sum_per_gene, expected_sum)
    # Counts and sums are filled from the same active tokens.
    np.testing.assert_array_equal(
        n_active_tokens_per_gene > 0, activation_sum_per_gene > 0
    )
