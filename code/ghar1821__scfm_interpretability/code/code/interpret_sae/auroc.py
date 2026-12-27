"""Per-feature AUROC scoring, shared by the group-vs-control analysis.

merge_and_score.py is the only caller.

Every function here takes a boolean `in_group` mask, one entry per cell: True for
a cell in the biological group being scored, False for a control cell. Which
label counts as the control is decided by the caller (merge_and_score's
--control_label), so nothing here assumes a particular control spelling.
"""

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.metrics import roc_auc_score


def compute_auroc_per_feature(
    cell_activations: np.ndarray, in_group: np.ndarray
) -> np.ndarray:
    """Compute each feature's AUROC of the group's cells against the control cells.

    Each feature's activations are the scores, and in_group gives the labels.
    The features are scored in parallel across all CPU cores with joblib.

    Args:
        cell_activations: (cells in this comparison, SAE features) normalised mean
            activation scores of the group's cells and the control cells they are
            compared against.
        in_group: (cells in this comparison,) True for a cell in the group,
            False for a control cell.

    Returns:
        (SAE features,) float64 AUROC scores.
    """
    auroc_per_feature = Parallel(n_jobs=-1)(
        delayed(roc_auc_score)(
            y_true=in_group, y_score=cell_activations[:, feature_index]
        )
        for feature_index in range(cell_activations.shape[1])
    )
    return np.array(auroc_per_feature, dtype=np.float64)


def filter_features_by_auroc(auroc_scores: np.ndarray, threshold: float) -> np.ndarray:
    """Return the features whose AUROC reaches the threshold.

    Args:
        auroc_scores: (n_features,) scores from compute_auroc_per_feature.
        threshold: minimum AUROC to keep a feature, e.g. 0.7.

    Returns:
        Positions in auroc_scores, which are also the SAE feature indices, of the
        features with AUROC >= threshold.
    """
    return np.where(auroc_scores >= threshold)[0]


def count_group_cells_activating_each_feature(
    cell_activations: np.ndarray,
    in_group: np.ndarray,
    feature_indices: np.ndarray,
) -> pd.DataFrame:
    """Count, per feature, the cells in the biological group (not the control
    group) whose activation is > 0.

    Args:
        cell_activations: (n_cells, n_features) per-cell mean activations, the same
            rows passed to compute_auroc_per_feature.
        in_group: (n_cells,) boolean mask, row-aligned with cell_activations. True
            for a cell in the biological group, False for a control cell. Only the
            True rows are counted.
        feature_indices: SAE feature indices to count, e.g. the ones that passed
            filter_features_by_auroc.

    Returns:
        DataFrame with one row per entry of feature_indices and two columns:
        feature, and n_non_nt_cells_active (how many group cells have activation
        > 0). The column keeps its old "non-targeting" name so existing outputs
        and their readers still work; it counts group cells whatever the control is.
    """
    group_act = cell_activations[np.asarray(in_group, dtype=bool)][:, feature_indices]
    n_active = (group_act > 0).sum(axis=0)
    return pd.DataFrame({"feature": feature_indices, "n_non_nt_cells_active": n_active})
