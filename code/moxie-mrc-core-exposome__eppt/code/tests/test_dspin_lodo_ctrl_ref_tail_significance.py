import json
import sys

import numpy as np
import pandas as pd
import pytest

from scripts.changed_metrics import dspin_lodo_ctrl_ref_tail_significance as sig


def make_rescore(tmp_path):
    """Four drugs, two cell types and three methods with known paired values."""
    source = tmp_path / "source"
    (source / "target_vectors").mkdir(parents=True)
    gene_dir = tmp_path / "gene_tables"
    gene_dir.mkdir()
    inputs = tmp_path / "tail_rescore"
    inputs.mkdir()
    methods = ["eppt", "baseline", "no_change"]
    folds = [f"fold{i}" for i in range(4)]
    source_folds = []
    rows = []
    for i, fold in enumerate(folds):
        drug = f"drug{i}"
        source_folds.append({"fold": fold, "heldout_drug": drug})
        genes = np.array([f"g{j}" for j in range(9)])
        true = np.array(
            [-3.0, -2.0, -1.5, 1.5, 2.0, 3.0, 0.2, 0.3, 0.5], dtype=np.float32
        )
        np.savez(
            source / "target_vectors" / f"{fold}.npz",
            genes=genes,
            cell_types=np.array(["A", "B"]),
            test_y=np.tile(true, (2, 1)),
        )
        for method in methods:
            prediction_rows = []
            for cell_type in ("A", "B"):
                for _ in range(5):
                    row = {
                        "method": method,
                        "perturbation": drug,
                        "cell_line": cell_type,
                    }
                    row.update(
                        {f"true_LFC_{gene}": value for gene, value in zip(genes, true)}
                    )
                    row.update(
                        {f"pred_LFC_{gene}": value for gene, value in zip(genes, true)}
                    )
                    prediction_rows.append(row)
            pd.DataFrame(prediction_rows).to_parquet(
                gene_dir / f"{fold}__{method}.parquet", index=False
            )
        for cell_type in ("A", "B"):
            for method in methods:
                row = {
                    "fold": fold,
                    "heldout_drug": drug,
                    "cell_type": cell_type,
                    "method": method,
                    "reference": "test_control",
                    "mask_mode": "fixed_test",
                    "n_cells": 5,
                    "n_genes_changed": 6,
                    "n_genes_up": 3,
                    "n_genes_down": 3,
                }
                for j, metric in enumerate(sig.METRICS):
                    value = (
                        0.25 + i * 0.06 + j * 0.01 + (0.12 if method == "eppt" else 0)
                    )
                    value += 0.07 if cell_type == "B" else 0
                    if method == "no_change" or (
                        i == 1
                        and cell_type == "B"
                        and method == "baseline"
                        and metric == "changed_pearson"
                    ):
                        value = np.nan
                    row[metric] = value
                    row[f"n_valid_cells_{metric}"] = (
                        0
                        if np.isnan(value)
                        else (
                            3
                            if i == 2 and method == "baseline" and cell_type == "A"
                            else 5
                        )
                    )
                rows.append(row)
    pd.DataFrame(rows).to_csv(inputs / "per_cell_type_metrics.csv", index=False)
    groups = pd.DataFrame(rows)
    per_drug = (
        groups.groupby(["fold", "method"], sort=True)[list(sig.METRICS)]
        .mean()
        .reset_index()
    )
    per_drug["reference"] = "test_control"
    per_drug["mask_mode"] = "fixed_test"
    per_drug.to_csv(inputs / "per_drug_metrics.csv", index=False)
    summaries = []
    for method, group in per_drug.groupby("method"):
        row = {"method": method, "reference": "test_control", "mask_mode": "fixed_test"}
        for metric in sig.METRICS:
            row[metric] = group[metric].mean()
            row[f"{metric}_std"] = group[metric].std(ddof=0)
        summaries.append(row)
    pd.DataFrame(summaries).to_csv(inputs / "summary_by_reference.csv", index=False)
    (source / "run_manifest.json").write_text(json.dumps({"folds": source_folds}))
    (inputs / "run_manifest.json").write_text(
        json.dumps(
            {
                "references": ["shared", "test_control"],
                "mask_modes": ["per_reference", "fixed_test"],
                "methods": methods,
                "folds": folds,
                "threshold": 1.0,
                "source_rescore": str(source),
                "gene_tables": str(gene_dir),
            }
        )
    )
    return inputs, source


def test_significance_pairs_common_cell_types_and_uses_drugs(tmp_path, monkeypatch):
    inputs, _ = make_rescore(tmp_path)
    # Additional conditions must not enter the requested tests.
    groups = pd.read_csv(inputs / "per_cell_type_metrics.csv")
    other = groups.copy()
    other["reference"] = "shared"
    other["changed_pearson"] = 0.99
    pd.concat([groups, other]).to_csv(inputs / "per_cell_type_metrics.csv", index=False)
    output = tmp_path / "significance"
    monkeypatch.setattr(
        sys,
        "argv",
        ["significance", "--input-dir", str(inputs), "--output-dir", str(output)],
    )
    sig.main()
    results = pd.read_csv(output / "pairwise_significance.csv")
    pairs = pd.read_csv(output / "paired_drug_differences.csv")
    checks = pd.read_csv(output / "score_verification.csv")
    manifest = json.loads((output / "run_manifest.json").read_text())
    assert len(results) == 3 * 6
    assert checks.matches.all()
    assert set(results.reference) == {"test_control"}
    assert set(results.mask_mode) == {"fixed_test"}
    assert set(results.metric) == set(sig.METRICS)
    assert manifest["n_folds"] == 4
    comparison = results.query(
        "metric == 'changed_pearson' and method_a == 'eppt' and method_b == 'baseline'"
    ).iloc[0]
    assert comparison.n_pairs == 4
    assert comparison.n_matched_groups == 7  # one baseline/cell-type value is undefined
    assert comparison.n_groups_different_valid_cell_counts >= 1
    assert np.isfinite(comparison.p_value)
    assert comparison.p_holm_all_tests >= comparison.p_value
    drug1 = pairs.query(
        "metric == 'changed_pearson' and method_a == 'eppt' and "
        "method_b == 'baseline' and fold == 'fold1'"
    ).iloc[0]
    assert drug1.n_matched_cell_types == 1
    assert drug1.mean_a == pytest.approx(
        0.25 + 0.06 + 0.12
    )  # A only, no B contribution
    no_change = results[
        (results.method_a == "no_change") | (results.method_b == "no_change")
    ]
    assert no_change.p_value.isna().all()
    assert set(no_change.test) == {"not_performed"}


def test_mismatched_tail_sizes_are_rejected(tmp_path):
    inputs, _ = make_rescore(tmp_path)
    args = type(
        "Args", (), {"input_dir": inputs, "methods": None, "source_rescore_dir": None}
    )()
    manifest, methods, groups, _, _, source = sig.read_inputs(args)
    groups.loc[groups.index[0], "n_genes_up"] = 2
    with pytest.raises(ValueError, match="differs from the saved test mask"):
        sig.validate_groups(groups, methods, manifest, source)


def test_missing_method_group_is_rejected(tmp_path):
    inputs, _ = make_rescore(tmp_path)
    args = type(
        "Args", (), {"input_dir": inputs, "methods": None, "source_rescore_dir": None}
    )()
    manifest, methods, groups, _, _, source = sig.read_inputs(args)
    groups = groups.iloc[1:].copy()
    with pytest.raises(ValueError, match="missing one or more methods"):
        sig.validate_groups(groups, methods, manifest, source)


def test_mismatched_cell_counts_are_rejected(tmp_path):
    inputs, _ = make_rescore(tmp_path)
    args = type(
        "Args", (), {"input_dir": inputs, "methods": None, "source_rescore_dir": None}
    )()
    manifest, methods, groups, _, _, source = sig.read_inputs(args)
    groups.loc[groups.index[0], "n_cells"] = 4
    with pytest.raises(ValueError, match="different or invalid cell counts"):
        sig.validate_groups(groups, methods, manifest, source)


def test_prediction_gene_order_is_checked_for_every_method(tmp_path):
    inputs, _ = make_rescore(tmp_path)
    path = tmp_path / "gene_tables/fold0__baseline.parquet"
    prediction = pd.read_parquet(path).rename(columns={"pred_LFC_g0": "pred_LFC_wrong"})
    prediction.to_parquet(path, index=False)
    args = type(
        "Args", (), {"input_dir": inputs, "methods": None, "source_rescore_dir": None}
    )()
    manifest, methods, groups, _, _, source = sig.read_inputs(args)
    with pytest.raises(ValueError, match="prediction gene order"):
        sig.validate_groups(groups, methods, manifest, source)


def test_prediction_cell_type_counts_are_checked_for_every_method(tmp_path):
    inputs, _ = make_rescore(tmp_path)
    path = tmp_path / "gene_tables/fold0__baseline.parquet"
    prediction = pd.read_parquet(path)
    prediction.loc[0, "cell_line"] = "B"
    prediction.to_parquet(path, index=False)
    args = type(
        "Args", (), {"input_dir": inputs, "methods": None, "source_rescore_dir": None}
    )()
    manifest, methods, groups, _, _, source = sig.read_inputs(args)
    with pytest.raises(ValueError, match="cell-type counts differ"):
        sig.validate_groups(groups, methods, manifest, source)


def test_altered_per_drug_score_is_rejected(tmp_path):
    inputs, _ = make_rescore(tmp_path)
    args = type(
        "Args", (), {"input_dir": inputs, "methods": None, "source_rescore_dir": None}
    )()
    manifest, methods, groups, drug_scores, summary, source = sig.read_inputs(args)
    groups, _ = sig.validate_groups(groups, methods, manifest, source)
    drug_scores.loc[drug_scores.index[0], "changed_spearman"] += 0.2
    with pytest.raises(ValueError, match="no tests run"):
        sig.check_score_tables(groups, drug_scores, summary, methods, 1e-6)


def test_reference_change_is_not_an_additional_comparison(tmp_path):
    inputs, _ = make_rescore(tmp_path)
    args = type(
        "Args", (), {"input_dir": inputs, "methods": None, "source_rescore_dir": None}
    )()
    manifest, methods, groups, _, _, source = sig.read_inputs(args)
    groups, _ = sig.validate_groups(groups, methods, manifest, source)
    results, paired = sig.compare_methods(groups, methods, 0.05)
    assert set(results.reference) == {"test_control"}
    assert set(results.mask_mode) == {"fixed_test"}
    assert "reference" not in paired.columns
    assert len(results) == len(sig.METRICS) * 3


def test_unfinished_rescore_is_rejected(tmp_path):
    args = type(
        "Args", (), {"input_dir": tmp_path, "methods": None, "source_rescore_dir": None}
    )()
    with pytest.raises(FileNotFoundError, match="Finish the tail rescore"):
        sig.read_inputs(args)
