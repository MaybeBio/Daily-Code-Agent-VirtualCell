"""Tests for run_pathway_analysis: ORA at several top_k, end to end with real gseapy."""

import json

import numpy as np
import pandas as pd
import pytest

from interpret_sae.judge_feature_annotation.ora import GENE_SETS, NOT_ENOUGH_GENES
from interpret_sae.judge_feature_annotation.run_pathway_analysis import (
    MIN_ACTIVE_TOKENS,
    run_pathway_analysis,
    split_by_feature,
    top_gene_sets,
)

GENES = [f"ENSG{i:05d}" for i in range(300)]


def _write_inputs(tmp_path, gene_stats: pd.DataFrame):
    """Write the gene stats, the background and a GO/KEGG library with one planted term."""
    gene_stats["gene_ensembl_id"] = gene_stats["gene_ensembl_id"].astype("category")
    gene_stats.to_parquet(tmp_path / "feature_gene_stats.parquet")
    pd.DataFrame({"gene_ensembl_id": GENES}).to_csv(tmp_path / "background.csv", index=False)

    rng = np.random.default_rng(0)
    library = {"Planted": GENES[:20]}
    for i in range(20):
        library[f"Random {i}"] = list(rng.choice(GENES[20:], size=20, replace=False))
    library_dir = tmp_path / "libraries"
    library_dir.mkdir()
    for gene_set in GENE_SETS.values():
        (library_dir / f"{gene_set}.json").write_text(json.dumps(library))


def _gene_stats(
    feature: int, genes: list[str], n_active_tokens: int = MIN_ACTIVE_TOKENS
) -> pd.DataFrame:
    """One feature active on genes, scored from highest (first gene) to lowest.

    Every gene gets the same n_active_tokens, by default just enough to be kept.
    """
    return pd.DataFrame(
        {
            "feature": feature,
            "gene_ensembl_id": genes,
            "mean_activation_active": np.linspace(0.9, 0.1, len(genes)),
            "n_active_tokens": n_active_tokens,
        }
    )


def test_ora_folders_for_every_feature(tmp_path):
    # Feature 0 is active on 30 genes, its top 20 being the planted term.
    # Feature 1 is active on 10 genes, too few for top 20.
    gene_stats = pd.concat([_gene_stats(0, GENES[:30]), _gene_stats(1, GENES[100:110])])
    _write_inputs(tmp_path, gene_stats)

    run_pathway_analysis(
        gene_stats_path=tmp_path / "feature_gene_stats.parquet",
        background_csv_path=tmp_path / "background.csv",
        library_dir=tmp_path / "libraries",
        output_dir=tmp_path / "out",
        top_ks=[5, 20],
        n_workers=2,
    )

    top20 = pd.read_csv(tmp_path / "out" / "ora_top20" / "annotations.csv")
    assert set(top20["method"]) == set(GENE_SETS)
    assert (top20.loc[top20["feature"] == 0, "annotation"] == "Planted").all()
    assert (top20.loc[top20["feature"] == 1, "annotation"] == NOT_ENOUGH_GENES).all()

    # Feature 1 has enough genes for top 5, so it is tested.
    top5 = pd.read_csv(tmp_path / "out" / "ora_top5" / "annotations.csv")
    assert NOT_ENOUGH_GENES not in set(top5["annotation"])
    assert sorted(top5["feature"].unique()) == [0, 1]


def test_genes_with_too_few_active_tokens_are_not_ranked(tmp_path):
    # Feature 0's highest-scoring genes fired on one token too few. Dropping them
    # leaves the planted genes, scored lower, as its top 20.
    few_token_genes = _gene_stats(0, GENES[200:230], n_active_tokens=MIN_ACTIVE_TOKENS - 1)
    planted_genes = _gene_stats(0, GENES[:20])
    planted_genes["mean_activation_active"] -= 0.5
    # Feature 1 is active on 30 genes, none on enough tokens, so it is left with none.
    gene_stats = pd.concat(
        [few_token_genes, planted_genes, _gene_stats(1, GENES[100:130], n_active_tokens=1)]
    )
    _write_inputs(tmp_path, gene_stats)

    run_pathway_analysis(
        gene_stats_path=tmp_path / "feature_gene_stats.parquet",
        background_csv_path=tmp_path / "background.csv",
        library_dir=tmp_path / "libraries",
        output_dir=tmp_path / "out",
        top_ks=[20],
        n_workers=2,
    )

    top20 = pd.read_csv(tmp_path / "out" / "ora_top20" / "annotations.csv")
    assert (top20.loc[top20["feature"] == 0, "annotation"] == "Planted").all()
    assert (top20.loc[top20["feature"] == 1, "annotation"] == NOT_ENOUGH_GENES).all()


def test_gene_missing_from_background_raises():
    gene_stats = _gene_stats(0, ["ENSG00000", "NOT_IN_BACKGROUND"])
    gene_stats["gene_ensembl_id"] = gene_stats["gene_ensembl_id"].astype("category")

    with pytest.raises(ValueError, match="not in the background"):
        split_by_feature(gene_stats, np.array(GENES))


def test_top_gene_sets_use_ora_ranking_and_leave_out_short_ones(tmp_path):
    # Feature 0 has 5 genes; its highest-scoring gene is active on too few tokens, so
    # its top 3 are its 2nd, 3rd and 4th genes. Feature 1 has only 2 genes.
    gene_stats = pd.DataFrame(
        {
            "feature": [0] * 5 + [1] * 2,
            "gene_ensembl_id": GENES[0:5] + GENES[10:12],
            "mean_activation_active": np.concatenate([np.linspace(0.9, 0.1, 5), np.linspace(0.9, 0.1, 2)]),
            "n_active_tokens": [MIN_ACTIVE_TOKENS - 1] + [MIN_ACTIVE_TOKENS] * 6,
        }
    )
    gene_stats["gene_ensembl_id"] = gene_stats["gene_ensembl_id"].astype("category")
    gene_stats.to_parquet(tmp_path / "feature_gene_stats.parquet")
    pd.DataFrame({"gene_ensembl_id": GENES}).to_csv(tmp_path / "background.csv", index=False)
    pd.DataFrame({"ensembl_id": GENES, "gene_symbol": [f"SYM{i}" for i in range(len(GENES))]}).to_csv(
        tmp_path / "ensembl_map.csv", index=False
    )

    gene_sets = top_gene_sets(
        [0, 1],
        gene_stats_path=tmp_path / "feature_gene_stats.parquet",
        background_csv_path=tmp_path / "background.csv",
        ensembl_map_path=tmp_path / "ensembl_map.csv",
        top_k=3,
    )

    expected = pd.DataFrame({"feature": [0], "genes": ["SYM1, SYM2, SYM3"]})
    pd.testing.assert_frame_equal(gene_sets, expected)
