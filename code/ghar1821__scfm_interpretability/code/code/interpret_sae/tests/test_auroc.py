"""Unit tests for interpret_sae.auroc.

These pin the scoring behaviour every reported AUROC depends on.
"""

import numpy as np

from interpret_sae.auroc import (
    compute_auroc_per_feature,
    count_group_cells_activating_each_feature,
    filter_features_by_auroc,
)

# ---------------------------------------------------------------------------
# compute_auroc_per_feature
# ---------------------------------------------------------------------------


def test_compute_auroc_perfect_separation():
    """Feature 0 perfectly separates groups → AUROC 1.0; feature 1 is constant → AUROC 0.5."""
    # 4 cells: 2 group, 2 control
    cell_activations = np.array([
        [1.0, 0.5],  # group
        [1.0, 0.5],  # group
        [0.0, 0.5],  # control
        [0.0, 0.5],  # control
    ], dtype=np.float32)
    in_group = np.array([True, True, False, False])

    auroc = compute_auroc_per_feature(cell_activations, in_group)

    np.testing.assert_allclose(auroc[0], 1.0, atol=1e-6)
    np.testing.assert_allclose(auroc[1], 0.5, atol=1e-6)


# ---------------------------------------------------------------------------
# filter_features_by_auroc
# ---------------------------------------------------------------------------


def test_filter_features_by_auroc_threshold():
    """Features with AUROC >= threshold are returned; others excluded."""
    auroc_scores = np.array([0.6, 0.8, 0.9, 0.75])
    result = filter_features_by_auroc(auroc_scores, threshold=0.8)

    np.testing.assert_array_equal(result, [1, 2])


# ---------------------------------------------------------------------------
# count_group_cells_activating_each_feature
# ---------------------------------------------------------------------------


def test_count_group_cells_activating_each_feature_counts_only_group_cells():
    """Only group cells (control cells excluded) with activation > 0 are counted."""
    # 4 cells: 2 group, 2 control
    # feature 0 local index is 0
    cell_activations = np.array([
        [1.0, 0.0],   # group, active on feat 0
        [0.0, 0.0],   # group, silent on all
        [0.9, 0.0],   # control — excluded
        [0.8, 0.0],   # control — excluded
    ], dtype=np.float32)
    in_group = np.array([True, True, False, False])
    feature_indices = np.array([0])

    result = count_group_cells_activating_each_feature(
        cell_activations=cell_activations, in_group=in_group, feature_indices=feature_indices
    )

    assert result.iloc[0]["feature"] == 0
    assert result.iloc[0]["n_non_nt_cells_active"] == 1  # only row 0 (group, active)
