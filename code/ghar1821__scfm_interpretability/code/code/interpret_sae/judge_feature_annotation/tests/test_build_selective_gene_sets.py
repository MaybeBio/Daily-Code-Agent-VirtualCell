"""Tests for build_selective_gene_sets: which features count as selective."""

import pandas as pd

from interpret_sae.judge_feature_annotation.build_selective_gene_sets import selective_features


def test_selective_features_pass_the_threshold_for_some_group(tmp_path):
    pd.DataFrame(
        {
            "group": ["A", "B", "A", "B", "A"],
            "feature_idx": [0, 0, 1, 1, 2],
            "auroc_score": [0.8, 0.75, 0.6, 0.9, 0.5],
        }
    ).to_parquet(tmp_path / "all_auroc_scores.parquet")

    assert selective_features(tmp_path / "all_auroc_scores.parquet", auroc_threshold=0.7) == [0, 1]
