"""Tests for Stage 3: merging gene statistics and writing the per-gene tables."""

import numpy as np
import pandas as pd
import pytest

from interpret_sae.build_gene_sets import merge_gene_stats, write_gene_stats


def _write_gene_stats(parts_dir, index, gene_ids, gene_token_count, entries):
    """Write one task's gene_stats.npz. entries: (feature, gene_col, n_active, sum)."""
    part = parts_dir / f"part_{index}"
    part.mkdir(parents=True, exist_ok=True)
    feature, gene, n_active, activation_sum = (np.array(column) for column in zip(*entries))
    np.savez(
        part / "gene_stats.npz",
        gene_ids=np.array(gene_ids, dtype=str),
        gene_token_count=np.array(gene_token_count),
        feature=feature.astype(np.int32),
        gene=gene.astype(np.int32),
        n_active_tokens=n_active.astype(np.int32),
        activation_sum=activation_sum.astype(np.float32),
    )


def test_tasks_are_aligned_on_gene_id_before_adding(tmp_path):
    # The two tasks saw different genes, in different column orders.
    _write_gene_stats(tmp_path, 0, ["G1", "G2"], [5, 3], [(0, 0, 2, 1.0), (1, 1, 1, 0.5)])
    _write_gene_stats(tmp_path, 1, ["G3", "G1"], [4, 1], [(0, 1, 1, 2.0), (1, 0, 3, 3.0)])

    gene_ids, gene_token_count, n_active, activation_sum = merge_gene_stats(
        tmp_path, 2, dict_size=2
    )

    assert gene_ids.tolist() == ["G1", "G2", "G3"]
    assert gene_token_count.tolist() == [6, 3, 4]
    np.testing.assert_array_equal(n_active, [[3, 0, 0], [0, 1, 3]])
    np.testing.assert_allclose(activation_sum, [[3.0, 0, 0], [0, 0.5, 3.0]])


def test_missing_part_raises(tmp_path):
    _write_gene_stats(tmp_path, 0, ["G1"], [1], [(0, 0, 1, 1.0)])
    with pytest.raises(FileNotFoundError, match="gene stats missing"):
        merge_gene_stats(tmp_path, 2, dict_size=1)


def test_a_feature_beyond_dict_size_raises(tmp_path):
    # A task holding a feature the SAE doesn't have used a different SAE; adding it
    # would misalign every feature.
    _write_gene_stats(tmp_path, 0, ["G1"], [1], [(3, 0, 1, 1.0)])
    with pytest.raises(ValueError, match="different SAEs"):
        merge_gene_stats(tmp_path, 1, dict_size=2)


def test_gene_stats_means_and_density(tmp_path):
    gene_ids = np.array(["G1", "G2"])
    gene_token_count = np.array([4, 6])  # 10 tokens in the dataset
    # Feature 0: G1 active on 2 tokens summing to 3.0; G2 active on 1 token, 1.0.
    # Feature 1: never active.
    n_active = np.array([[2, 1], [0, 0]], dtype=np.int32)
    activation_sum = np.array([[3.0, 1.0], [0.0, 0.0]], dtype=np.float32)
    feature_max = np.array([2.0, 0.0], dtype=np.float32)

    write_gene_stats(
        tmp_path, gene_ids, gene_token_count, n_active, activation_sum, feature_max
    )

    stats = pd.read_parquet(tmp_path / "feature_gene_stats.parquet")
    stats["gene_ensembl_id"] = stats["gene_ensembl_id"].astype(str)
    assert stats["feature"].tolist() == [0, 0]
    assert stats["gene_ensembl_id"].tolist() == ["G1", "G2"]
    assert stats["n_active_tokens"].tolist() == [2, 1]
    # Normalised by the feature max (2.0) before averaging.
    np.testing.assert_allclose(stats["mean_activation_active"], [3.0 / 2 / 2, 1.0 / 2 / 1])
    np.testing.assert_allclose(stats["mean_activation_all"], [3.0 / 2 / 4, 1.0 / 2 / 6])

    activity = pd.read_csv(tmp_path / "feature_activity.csv")
    # Dead features are listed too, with no active tokens.
    assert activity["feature"].tolist() == [0, 1]
    assert activity["n_active_tokens"].tolist() == [3, 0]
    np.testing.assert_allclose(activity["prop_active_tokens"], [3 / 10, 0.0])
