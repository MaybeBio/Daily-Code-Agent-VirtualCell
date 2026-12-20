import json
import sys

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.stats import pearsonr, spearmanr

from scripts.model_result_comparison.helpers import (
    dspin_lodo_ctrl_ref_rescore_tail_correlations as tail,
)


def test_tail_correlations_match_scipy_and_use_the_requested_mask():
    test_truth = np.array([-3.0, -2.0, -1.5, 1.5, 2.0, 3.0, 0.2])
    shared_truth = np.array([-2.8, -0.5, -1.4, 1.2, 2.3, 2.7, 1.6])
    pred = np.array(
        [[0.4, -1.2, -0.5, 2.1, 0.6, 3.1, -2.0], [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]
    )
    fixed, fixed_counts = tail.score_group(pred, shared_truth, test_truth, 1.0)
    own, own_counts = tail.score_group(pred, shared_truth, shared_truth, 1.0)
    for label, mask in {
        "": np.abs(test_truth) > 1,
        "_up": test_truth > 1,
        "_down": test_truth < -1,
    }.items():
        np.testing.assert_allclose(
            fixed[f"changed_pearson{label}"][0],
            pearsonr(pred[0, mask], shared_truth[mask]).statistic,
        )
        np.testing.assert_allclose(
            fixed[f"changed_spearman{label}"][0],
            spearmanr(pred[0, mask], shared_truth[mask]).statistic,
        )
        assert np.isnan(fixed[f"changed_pearson{label}"][1])
        assert np.isnan(fixed[f"changed_spearman{label}"][1])
    assert fixed_counts == {"n_genes_changed": 6, "n_genes_up": 3, "n_genes_down": 3}
    assert own_counts == {"n_genes_changed": 6, "n_genes_up": 4, "n_genes_down": 2}
    assert np.isnan(own["changed_pearson_down"]).all()  # fewer than three genes


def make_saved_rescore(tmp_path):
    """Build a tiny saved rescore with two cell types and three control pools."""
    genes = np.array([f"g{i}" for i in range(9)])
    pert = np.array([1, 2, 3, 5, 30, 40, 50, 10, 22], dtype=np.float32)
    controls = {"train": 10.0, "val": 8.0, "test": 12.0}
    records, matrix = [], []
    for cell_type in ("A", "B"):
        for split, level in controls.items():
            records.append(
                {
                    "condition_merged": "CONTROL",
                    "sample_batch": f"{split}_batch",
                    "cell_type_coarse": cell_type,
                }
            )
            matrix.append(np.full(len(genes), level, dtype=np.float32))
        for _ in range(2):
            records.append(
                {
                    "condition_merged": "Drug",
                    "sample_batch": "drug_batch",
                    "cell_type_coarse": cell_type,
                }
            )
            matrix.append(pert)
    obs = pd.DataFrame(records, index=[f"cell{i}" for i in range(len(records))])
    adata = ad.AnnData(np.asarray(matrix), obs=obs, var=pd.DataFrame(index=genes))
    h5ad = tmp_path / "data.h5ad"
    adata.write_h5ad(h5ad)

    eps = 1e-6
    train_y = np.log2((pert + eps) / (controls["train"] + eps)).astype(np.float32)
    test_y = np.log2((pert + eps) / (controls["test"] + eps)).astype(np.float32)
    root = tmp_path / "rescore"
    targets = root / "target_vectors"
    targets.mkdir(parents=True)
    np.savez(
        targets / "Drug.npz",
        genes=genes,
        cell_types=np.array(["A", "B"]),
        train_y=np.tile(train_y, (2, 1)),
        test_y=np.tile(test_y, (2, 1)),
    )

    gene_dir = tmp_path / "gene_tables"
    gene_dir.mkdir()
    for method in ("eppt", "no_change"):
        rows = []
        for cell_type in ("A", "B"):
            for i in range(2 if cell_type == "A" else 3):
                pred = np.arange(len(genes), dtype=np.float32) - 3.0 + i * 0.05
                if method == "no_change":
                    pred[:] = 0
                row = {"method": method, "perturbation": "Drug", "cell_line": cell_type}
                row.update(
                    {f"true_LFC_{gene}": value for gene, value in zip(genes, train_y)}
                )
                row.update(
                    {f"pred_LFC_{gene}": value for gene, value in zip(genes, pred)}
                )
                rows.append(row)
        pd.DataFrame(rows).to_parquet(gene_dir / f"Drug__{method}.parquet", index=False)
    manifest = {
        "finished": "2026-11-18T00:00:00",
        "input_h5ad": str(h5ad),
        "gene_tables": str(gene_dir),
        "target_eps": eps,
        "target_floor": 0.0324,
        "target_cap": 2.5887,
        "methods": ["eppt", "no_change"],
        "folds": [
            {
                "fold": "Drug",
                "heldout_drug": "Drug",
                "train_batches": ["train_batch"],
                "val_batches": ["val_batch"],
                "test_batches": ["test_batch"],
            }
        ],
    }
    (root / "run_manifest.json").write_text(json.dumps(manifest))
    return root, manifest, pert, controls


def test_full_rescore_uses_three_references_and_pairs_cells(tmp_path, monkeypatch):
    root, manifest, pert, controls = make_saved_rescore(tmp_path)
    output = tmp_path / "results"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "tail_rescore",
            "--rescore-dir",
            str(root),
            "--output-dir",
            str(output),
            "--save-per-cell",
        ],
    )
    tail.main()
    cells = pd.read_parquet(output / "per_file_cells" / "Drug__eppt.parquet")
    groups = pd.read_csv(output / "per_cell_type_metrics.csv")
    gaps = pd.read_csv(output / "per_cell_type_reference_gaps.csv")
    summary = pd.read_csv(output / "summary_by_reference.csv")
    rankings = pd.read_csv(output / "rankings.csv")
    coverage = pd.read_csv(output / "validation_control_coverage.csv")
    run_info = json.loads((output / "run_manifest.json").read_text())
    assert set(groups.reference) == {"shared", "val_control", "test_control"}
    assert set(groups.mask_mode) == {"per_reference", "fixed_test"}
    assert coverage.val_target_available.all()
    assert set(coverage.n_val_control_batches) == {1}
    assert coverage.max_test_target_difference.max() < 1e-4
    assert run_info["lfc_parameters"] == {"eps": 1e-6, "floor": 0.0324, "cap": 2.5887}
    assert len(summary) == 2 * 3 * 2
    assert (
        groups.loc[groups.method == "no_change", list(tail.METRICS)].isna().all().all()
    )
    assert rankings.loc[rankings.method == "no_change", "rank"].isna().all()
    assert (
        rankings.query(
            "method == 'eppt' and metric == 'changed_pearson' and "
            "reference == 'shared' and mask_mode == 'fixed_test'"
        ).iloc[0]["rank"]
        == 1
    )

    # Validation comes from the validation pool, using the same recorded LFC
    # transform. It is not copied from either saved train or test target.
    loaded = {"Drug": tail.load_targets(root / "target_vectors" / "Drug.npz")}
    tail.validation_targets(manifest, manifest["folds"], loaded, manifest["input_h5ad"])
    expected_val = np.log2(
        (pert + manifest["target_eps"]) / (controls["val"] + manifest["target_eps"])
    )
    np.testing.assert_allclose(
        loaded["Drug"]["val_control"][0], expected_val, atol=1e-6
    )

    # A fixed mask has the same gene counts across reference conditions.
    fixed = groups.query(
        "method == 'eppt' and cell_type == 'A' and mask_mode == 'fixed_test'"
    )
    assert fixed.n_genes_changed.nunique() == 1
    assert fixed.n_genes_up.nunique() == 1
    assert fixed.n_genes_down.nunique() == 1

    # Compare each reference on the same saved rows before averaging.
    relevant = cells.query("cell_type == 'A' and mask_mode == 'fixed_test'")
    shared = relevant.query("reference == 'shared'").set_index("row_in_saved_table")
    test = relevant.query("reference == 'test_control'").set_index("row_in_saved_table")
    expected_gap = (test.changed_pearson - shared.changed_pearson).mean()
    recorded = gaps.query(
        "method == 'eppt' and cell_type == 'A' and "
        "mask_mode == 'fixed_test' and comparison == 'test_control_minus_shared'"
    )
    np.testing.assert_allclose(recorded.changed_pearson.iloc[0], expected_gap)
    assert recorded.n_paired_cells_changed_pearson.iloc[0] == 2


def test_mismatched_saved_gene_order_is_rejected(tmp_path):
    root, manifest, _, _ = make_saved_rescore(tmp_path)
    targets = tail.load_targets(root / "target_vectors" / "Drug.npz")
    targets["genes"] = targets["genes"][::-1]
    with pytest.raises(ValueError, match="Gene order"):
        tail.score_table(
            manifest["folds"][0],
            "eppt",
            tmp_path / "gene_tables/Drug__eppt.parquet",
            targets,
            ["shared", "test_control"],
            ["fixed_test"],
            1.0,
        )


def test_validation_reference_rejects_a_dataset_with_changed_test_controls(tmp_path):
    root, manifest, _, _ = make_saved_rescore(tmp_path)
    adata = ad.read_h5ad(manifest["input_h5ad"])
    mask = adata.obs["sample_batch"] == "test_batch"
    adata.X[mask] *= 2
    adata.write_h5ad(manifest["input_h5ad"])
    targets = {"Drug": tail.load_targets(root / "target_vectors" / "Drug.npz")}
    with pytest.raises(ValueError, match="does not reproduce the saved test target"):
        tail.validation_targets(
            manifest, manifest["folds"], targets, manifest["input_h5ad"]
        )


def test_missing_validation_control_keeps_train_and_test_results(tmp_path, monkeypatch):
    root, manifest, _, _ = make_saved_rescore(tmp_path)
    adata = ad.read_h5ad(manifest["input_h5ad"])
    keep = ~(
        (adata.obs["sample_batch"] == "val_batch")
        & (adata.obs["cell_type_coarse"] == "B")
    )
    adata[keep].copy().write_h5ad(manifest["input_h5ad"])
    output = tmp_path / "missing_val"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "tail_rescore",
            "--rescore-dir",
            str(root),
            "--output-dir",
            str(output),
            "--methods",
            "eppt",
        ],
    )
    tail.main()
    groups = pd.read_csv(output / "per_cell_type_metrics.csv")
    selected = groups.query(
        "cell_type == 'B' and mask_mode == 'per_reference'"
    ).set_index("reference")
    assert not selected.loc["val_control", "reference_available"]
    assert np.isnan(selected.loc["val_control", "changed_pearson"])
    assert selected.loc["shared", "reference_available"]
    assert selected.loc["test_control", "reference_available"]
    assert np.isfinite(selected.loc["test_control", "changed_pearson"])


def test_overlapping_control_batches_are_rejected(tmp_path):
    root, manifest, _, _ = make_saved_rescore(tmp_path)
    manifest["folds"][0]["val_batches"].append("test_batch")
    targets = {"Drug": tail.load_targets(root / "target_vectors" / "Drug.npz")}
    with pytest.raises(ValueError, match="overlapping control sample_batch"):
        tail.validation_targets(
            manifest, manifest["folds"], targets, manifest["input_h5ad"]
        )


def test_summary_weights_cell_types_equally_and_tracks_undefined_scores():
    rows = []
    for cell_type, value in (("A", 0.2), ("B", 0.8)):
        row = {
            "fold": "Drug",
            "heldout_drug": "Drug",
            "method": "eppt",
            "reference": "shared",
            "mask_mode": "per_reference",
            "cell_type": cell_type,
            "n_cells": 1 if cell_type == "A" else 100,
            **{metric: value for metric in tail.METRICS},
            "n_genes_changed": 4,
            "n_genes_up": 2,
            "n_genes_down": 2,
        }
        rows.append(row)
    rows[1]["changed_pearson_up"] = np.nan
    per_drug, summary = tail.summarize_groups(pd.DataFrame(rows), "scores")
    assert per_drug.changed_pearson.iloc[0] == pytest.approx(0.5)
    assert per_drug.n_valid_cell_types_changed_pearson_up.iloc[0] == 1
    assert summary.changed_pearson.iloc[0] == pytest.approx(0.5)
    assert summary.total_n_test_cells.iloc[0] == 101
