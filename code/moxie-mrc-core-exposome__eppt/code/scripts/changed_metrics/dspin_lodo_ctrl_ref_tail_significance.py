#!/usr/bin/env python3
"""Compare methods on d-spin test-control, fixed-test tail correlations.

Reads the completed output of dspin_lodo_ctrl_ref_rescore_tail_correlations.py.
Only rows with reference=test_control and mask_mode=fixed_test are used. For
each Pearson or Spearman metric (both tails, up tail, down tail), compare all
pairs of methods. The fixed test mask is defined by |observed LFC| > 1 by
default; the threshold is taken from the input run manifest.

As in lodo_tail_metric_significance.py, pair methods on common drug/cell-type
groups, average the matched cell types equally within each drug, and test the
paired drug differences. Shapiro-Wilk selects a two-sided paired t-test when
normality is not rejected; otherwise use a two-sided Wilcoxon signed-rank test.
Wilcoxon assumes symmetric differences. Holm adjustment is reported across all
performed method-pair/metric tests in this run and within each metric.

No-change predictions have undefined correlations and yield no correlation
significance test. The original prediction tables lack unique cell IDs. This
script checks group labels, cell counts, gene order and tail sizes against the
saved targets, but those checks cannot prove cell identity across methods.
The drug-level tests also assume the paired drug differences are independent;
the saved split's broader sample/batch labels overlap across controls. The
rescore CSV does not record target or prediction-file fingerprints at scoring
time, so these checks cannot prove that values were unchanged since then.

Run the tail rescore first, then from the repository root::

    python scripts/post_train_tests/dspin_lodo_ctrl_ref_tail_significance.py

    # Compare a subset of methods:
    python scripts/post_train_tests/dspin_lodo_ctrl_ref_tail_significance.py \\
        --methods eppt context_mean scgpt_knn

Input defaults to model_output/baseline_comparison/dspin_control_tail_correlations.
The input's completed run_manifest.json, per_cell_type_metrics.csv,
per_drug_metrics.csv and summary_by_reference.csv are required. Saved target
vectors are read from the source rescore recorded in that manifest; override
--source-rescore-dir if those artifacts were moved. Prediction-table schemas
and cell-type counts are checked without loading the gene-value matrices.
"""

import argparse
import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.changed_metrics.lodo_tail_metric_significance import (  # noqa: E402
    holm,
    paired_test,
)


DEFAULT_INPUT_DIR = (
    ROOT / "model_output/baseline_comparison/dspin_control_tail_correlations"
)
DEFAULT_OUTPUT_DIR = (
    ROOT / "model_output/lodo_significance/dspin_test_control_fixed_test"
)
REFERENCE = "test_control"
MASK_MODE = "fixed_test"
METRICS = (
    "changed_pearson",
    "changed_pearson_down",
    "changed_pearson_up",
    "changed_spearman",
    "changed_spearman_down",
    "changed_spearman_up",
)


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT_DIR)
    parser.add_argument(
        "--source-rescore-dir",
        type=Path,
        default=None,
        help="Directory containing the original target_vectors and run_manifest.json",
    )
    parser.add_argument(
        "--gene-dir",
        type=Path,
        default=None,
        help="Prediction tables; default: gene_tables in the tail rescore manifest",
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--methods",
        nargs="+",
        default=None,
        help="Methods to compare; default: every method in the rescore",
    )
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--summary-tolerance", type=float, default=1e-6)
    args = parser.parse_args()
    if not 0 < args.alpha < 1:
        parser.error("--alpha must be between 0 and 1")
    if not np.isfinite(args.summary_tolerance) or args.summary_tolerance < 0:
        parser.error("--summary-tolerance must be finite and nonnegative")
    if args.methods is not None and (
        len(args.methods) < 2 or len(set(args.methods)) != len(args.methods)
    ):
        parser.error("--methods must contain at least two distinct methods")
    if args.input_dir.resolve() == args.output_dir.resolve():
        parser.error("--output-dir must differ from --input-dir")
    return args


def read_inputs(args):
    """Select the requested condition from a completed tail rescore."""
    manifest_path = args.input_dir / "run_manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(
            f"Completed tail-rescore manifest not found: {manifest_path}. "
            "Finish the tail rescore before running significance tests."
        )
    with manifest_path.open() as handle:
        manifest = json.load(handle)
    if (
        REFERENCE not in manifest["references"]
        or MASK_MODE not in manifest["mask_modes"]
    ):
        raise ValueError(
            "The input rescore does not contain test_control with fixed_test masks"
        )
    available = manifest["methods"]
    methods = args.methods if args.methods is not None else available
    if len(methods) < 2 or len(set(methods)) != len(methods):
        raise ValueError("At least two distinct methods are required")
    missing = set(methods) - set(available)
    if missing:
        raise ValueError(f"Methods not present in the rescore: {sorted(missing)}")

    groups = pd.read_csv(args.input_dir / "per_cell_type_metrics.csv")
    drug_scores = pd.read_csv(args.input_dir / "per_drug_metrics.csv")
    summary = pd.read_csv(args.input_dir / "summary_by_reference.csv")
    for name, frame in (
        ("groups", groups),
        ("per-drug metrics", drug_scores),
        ("summary", summary),
    ):
        if not {"reference", "mask_mode", "method"}.issubset(frame.columns):
            raise ValueError(f"{name} is missing reference, mask_mode or method")

    def select(frame):
        return frame.loc[
            (frame["reference"] == REFERENCE)
            & (frame["mask_mode"] == MASK_MODE)
            & frame["method"].isin(methods)
        ].copy()

    groups, drug_scores, summary = (
        select(frame) for frame in (groups, drug_scores, summary)
    )
    if groups.empty or drug_scores.empty or summary.empty:
        raise ValueError(
            "No rows found for the selected test-control / fixed-test condition"
        )
    source_dir = args.source_rescore_dir or Path(manifest["source_rescore"])
    return manifest, methods, groups, drug_scores, summary, source_dir


def target_fingerprints(target_path, threshold):
    """Describe the test-control targets and their fixed, signed gene masks."""
    with np.load(target_path, allow_pickle=False) as data:
        genes = np.asarray(data["genes"], dtype=str)
        cell_types = np.asarray(data["cell_types"], dtype=str)
        test = np.asarray(data["test_y"], dtype=np.float32)
    if len(set(genes)) != len(genes) or len(set(cell_types)) != len(cell_types):
        raise ValueError(f"Duplicate gene or cell type in {target_path}")
    if (
        not len(genes)
        or test.shape != (len(cell_types), len(genes))
        or not np.isfinite(test).all()
    ):
        raise ValueError(f"Invalid test-control target in {target_path}")
    gene_hash = hashlib.sha256("\0".join(genes).encode()).hexdigest()
    result = {}
    for i, name in enumerate(cell_types):
        true = test[i]
        up, down = true > threshold, true < -threshold
        masks = np.concatenate([up, down]).astype(np.uint8)
        result[name] = {
            "gene_hash": gene_hash,
            "target_hash": hashlib.sha256(
                np.ascontiguousarray(true).tobytes()
            ).hexdigest(),
            "mask_hash": hashlib.sha256(np.packbits(masks).tobytes()).hexdigest(),
            "n_genes_up": int(up.sum()),
            "n_genes_down": int(down.sum()),
            "n_genes_changed": int((up | down).sum()),
        }
    return genes, result


def validate_prediction_metadata(fold, drug, methods, group_rows, genes, gene_dir):
    """Check gene order and per-method metadata without reading gene matrices."""
    for method in methods:
        path = gene_dir / f"{fold}__{method}.parquet"
        if not path.is_file():
            raise FileNotFoundError(path)
        parquet = pq.ParquetFile(path)
        try:
            names = parquet.schema_arrow.names
            true_genes = [
                name[len("true_LFC_") :]
                for name in names
                if name.startswith("true_LFC_")
            ]
            pred_genes = [
                name[len("pred_LFC_") :]
                for name in names
                if name.startswith("pred_LFC_")
            ]
            if not np.array_equal(true_genes, genes) or not np.array_equal(
                pred_genes, genes
            ):
                raise ValueError(
                    f"{fold}/{method}: prediction gene order differs from saved target"
                )
            required = {"method", "perturbation", "cell_line"}
            if not required.issubset(names):
                raise ValueError(
                    f"{fold}/{method}: prediction table metadata is incomplete"
                )
            metadata = parquet.read(columns=sorted(required)).to_pandas()
        finally:
            parquet.close()
        if metadata[list(required)].isna().any().any():
            raise ValueError(f"{fold}/{method}: missing prediction metadata")
        if set(metadata["method"].astype(str)) != {method} or set(
            metadata["perturbation"].astype(str)
        ) != {drug}:
            raise ValueError(
                f"{fold}/{method}: prediction method or drug label differs"
            )
        actual = metadata["cell_line"].astype(str).value_counts().to_dict()
        expected_rows = group_rows[group_rows["method"] == method]
        expected = {
            str(row.cell_type): int(row.n_cells)
            for row in expected_rows.itertuples(index=False)
        }
        if actual != expected:
            raise ValueError(
                f"{fold}/{method}: prediction cell-type counts differ from rescore"
            )


def validate_groups(groups, methods, manifest, source_dir, gene_dir=None):
    """Check the paired group rows against the recorded test targets.

    Fingerprints are recomputed from the saved target vectors. Older rescore
    outputs do not include per-method hashes, so they cannot independently
    prove that individual cells or target vectors were unchanged after scoring.
    """
    required = {"fold", "heldout_drug", "cell_type", "method", "n_cells", *METRICS}
    required.update(f"n_genes_{tail}" for tail in ("changed", "up", "down"))
    required.update(f"n_valid_cells_{metric}" for metric in METRICS)
    missing = required - set(groups.columns)
    if missing:
        raise ValueError(f"Rescore group metrics are missing: {sorted(missing)}")
    if (
        groups[["fold", "heldout_drug", "cell_type", "method", "n_cells"]]
        .isna()
        .any()
        .any()
    ):
        raise ValueError("Missing fold, drug, cell type, method or cell count")
    keys = ["fold", "cell_type", "method"]
    if groups.duplicated(keys).any():
        raise ValueError("Duplicate fold/cell-type/method rows")
    if set(groups["method"]) != set(methods):
        raise ValueError("Selected method rows do not match the rescore manifest")
    if set(groups["fold"]) != set(manifest["folds"]):
        raise ValueError("Fold rows do not match the completed rescore manifest")
    threshold = float(manifest["threshold"])
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError("Invalid threshold in rescore manifest")

    if gene_dir is None:
        gene_dir = Path(manifest["gene_tables"])
    with (source_dir / "run_manifest.json").open() as handle:
        source_manifest = json.load(handle)
    source_folds = {
        fold["fold"]: fold["heldout_drug"] for fold in source_manifest["folds"]
    }
    if not set(manifest["folds"]).issubset(source_folds):
        raise ValueError("Source rescore does not contain all selected folds")

    enriched = []
    for fold, items in groups.groupby("fold", sort=False):
        if set(items["heldout_drug"].astype(str)) != {source_folds[fold]}:
            raise ValueError(
                f"{fold}: held-out drug does not match the source manifest"
            )
        genes, fingerprints = target_fingerprints(
            source_dir / "target_vectors" / f"{fold}.npz", threshold
        )
        if set(items["cell_type"].astype(str)) != set(fingerprints):
            raise ValueError(
                f"{fold}: cell types do not match the saved target vectors"
            )
        for cell_type, group in items.groupby("cell_type", sort=False):
            if set(group["method"]) != set(methods):
                raise ValueError(f"{fold}/{cell_type}: missing one or more methods")
            cell_counts = pd.to_numeric(group["n_cells"], errors="raise").to_numpy(
                dtype=float
            )
            if (
                not np.isfinite(cell_counts).all()
                or (cell_counts < 1).any()
                or (cell_counts != np.floor(cell_counts)).any()
                or len(set(cell_counts)) != 1
            ):
                raise ValueError(
                    f"{fold}/{cell_type}: methods have different or invalid cell counts"
                )
            if (
                "reference_available" in group
                and not group["reference_available"]
                .astype(str)
                .str.lower()
                .eq("true")
                .all()
            ):
                raise ValueError(
                    f"{fold}/{cell_type}: test-control reference is unavailable"
                )
            fingerprint = fingerprints[str(cell_type)]
            for tail in ("changed", "up", "down"):
                column = f"n_genes_{tail}"
                if (
                    group[column].isna().any()
                    or not (group[column] == fingerprint[column]).all()
                ):
                    raise ValueError(
                        f"{fold}/{cell_type}: {column} differs from the saved test mask"
                    )
            checked = group.copy()
            for key, value in fingerprint.items():
                if key.endswith("_hash"):
                    if key in group and not (group[key].astype(str) == value).all():
                        raise ValueError(
                            f"{fold}/{cell_type}: recorded {key} differs from the saved target"
                        )
                    checked[key] = value
            for metric in METRICS:
                values = pd.to_numeric(group[metric], errors="raise").to_numpy(
                    dtype=float
                )
                valid_count = pd.to_numeric(
                    group[f"n_valid_cells_{metric}"], errors="raise"
                ).to_numpy(dtype=float)
                cell_count = group["n_cells"].to_numpy(dtype=float)
                if (
                    np.isinf(values).any()
                    or (np.abs(values[np.isfinite(values)]) > 1 + 1e-6).any()
                ):
                    raise ValueError(f"{fold}/{cell_type}: invalid {metric} values")
                if (
                    not np.isfinite(valid_count).all()
                    or (valid_count < 0).any()
                    or (valid_count > cell_count).any()
                    or (valid_count != np.floor(valid_count)).any()
                    or not np.array_equal(np.isfinite(values), valid_count > 0)
                ):
                    raise ValueError(
                        f"{fold}/{cell_type}: invalid defined-cell counts for {metric}"
                    )
            enriched.append(checked)
        validate_prediction_metadata(
            fold, source_folds[fold], methods, items, genes, gene_dir
        )
    return pd.concat(enriched, ignore_index=True), source_manifest


def check_score_tables(groups, drug_scores, summary, methods, tolerance):
    """Reproduce each drug mean and the mean/SD across drugs from group rows."""
    needed = {"fold", "method", *METRICS}
    if not needed.issubset(drug_scores.columns) or not {"method", *METRICS}.issubset(
        summary.columns
    ):
        raise ValueError(
            "Per-drug or summary table is missing a required correlation column"
        )
    if (
        drug_scores.duplicated(["fold", "method"]).any()
        or summary.duplicated(["method"]).any()
    ):
        raise ValueError("Duplicate selected per-drug or summary rows")
    if set(summary["method"]) != set(methods):
        raise ValueError("Selected methods do not match the summary table")
    expected = groups.groupby(["fold", "method"], sort=True)[list(METRICS)].mean()
    saved = drug_scores.set_index(["fold", "method"]).sort_index()
    if not expected.index.equals(saved.index):
        raise ValueError("Per-drug metric rows do not match paired group rows")

    rows = []
    for (fold, method), values in expected.iterrows():
        for metric in METRICS:
            actual, stored = (
                float(values[metric]),
                float(saved.loc[(fold, method), metric]),
            )
            rows.append(
                {
                    "scope": "drug",
                    "fold": fold,
                    "method": method,
                    "metric": metric,
                    "recomputed": actual,
                    "saved": stored,
                    "matches": bool(
                        np.isclose(
                            actual,
                            stored,
                            atol=tolerance,
                            rtol=tolerance,
                            equal_nan=True,
                        )
                    ),
                }
            )
    summary = summary.set_index("method")
    for method in methods:
        method_values = expected.xs(method, level="method")
        for metric in METRICS:
            for suffix, actual in (
                ("", method_values[metric].mean()),
                ("_std", method_values[metric].std(ddof=0)),
            ):
                column = metric + suffix
                if column not in summary:
                    raise ValueError(f"Summary missing {column}")
                stored = float(summary.loc[method, column])
                rows.append(
                    {
                        "scope": "summary",
                        "fold": "",
                        "method": method,
                        "metric": column,
                        "recomputed": float(actual),
                        "saved": stored,
                        "matches": bool(
                            np.isclose(
                                actual,
                                stored,
                                atol=tolerance,
                                rtol=tolerance,
                                equal_nan=True,
                            )
                        ),
                    }
                )
    result = pd.DataFrame(rows)
    if not result["matches"].all():
        failures = result.loc[
            ~result["matches"],
            ["scope", "fold", "method", "metric", "saved", "recomputed"],
        ]
        raise ValueError(
            "Rescore values do not match the input groups; no tests run:\n"
            + failures.to_string(index=False)
        )
    return result


def compare_methods(groups, methods, alpha):
    """Pair common cell types, average by drug, then apply the existing tests."""
    n_drugs = groups["fold"].nunique()
    records, paired_rows = [], []
    drug_labels = groups.groupby("fold")["heldout_drug"].first().to_dict()
    for metric in METRICS:
        table = groups.pivot(
            index=["fold", "cell_type"], columns="method", values=metric
        )
        valid_cells = groups.pivot(
            index=["fold", "cell_type"],
            columns="method",
            values=f"n_valid_cells_{metric}",
        )
        for first, second in combinations(methods, 2):
            matched = table[[first, second]].replace([np.inf, -np.inf], np.nan).dropna()
            counts = valid_cells.loc[matched.index, [first, second]]
            uneven = counts[first] != counts[second]
            drug = matched.groupby(level="fold").mean()
            group_counts = matched.groupby(level="fold").size()
            uneven_counts = uneven.groupby(level="fold").sum()
            a, b = drug[first].to_numpy(dtype=float), drug[second].to_numpy(dtype=float)
            difference = a - b
            for position, fold in enumerate(drug.index):
                paired_rows.append(
                    {
                        "metric": metric,
                        "method_a": first,
                        "method_b": second,
                        "fold": fold,
                        "heldout_drug": drug_labels[fold],
                        "n_matched_cell_types": int(group_counts.loc[fold]),
                        "n_groups_different_valid_cell_counts": int(
                            uneven_counts.loc[fold]
                        ),
                        "mean_a": float(a[position]),
                        "mean_b": float(b[position]),
                        "difference_a_minus_b": float(difference[position]),
                    }
                )
            row = {
                "metric": metric,
                "method_a": first,
                "method_b": second,
                "n_total_drugs": n_drugs,
                "n_pairs": len(a),
                "n_excluded_drugs": n_drugs - len(a),
                "n_matched_groups": len(matched),
                "min_groups_per_paired_drug": int(group_counts.min())
                if len(group_counts)
                else 0,
                "n_groups_different_valid_cell_counts": int(uneven.sum()),
                "mean_a": float(a.mean()) if len(a) else np.nan,
                "mean_b": float(b.mean()) if len(b) else np.nan,
                "mean_difference_a_minus_b": float(difference.mean())
                if len(a)
                else np.nan,
                "median_difference_a_minus_b": float(np.median(difference))
                if len(a)
                else np.nan,
            }
            row.update(paired_test(a, b, alpha))
            records.append(row)

    results = pd.DataFrame(records)
    results["p_holm_all_tests"] = holm(results["p_value"])
    results["p_holm_within_metric"] = np.nan
    for _, index in results.groupby("metric", sort=False).groups.items():
        results.loc[index, "p_holm_within_metric"] = holm(results.loc[index, "p_value"])
    for column, adjusted in (
        ("significant_holm_all", "p_holm_all_tests"),
        ("significant_holm_within_metric", "p_holm_within_metric"),
    ):
        results[column] = pd.array(
            [p < alpha if np.isfinite(p) else pd.NA for p in results[adjusted]],
            dtype="boolean",
        )
    results.insert(0, "reference", REFERENCE)
    results.insert(1, "mask_mode", MASK_MODE)
    results["alpha"] = alpha
    paired_columns = [
        "metric",
        "method_a",
        "method_b",
        "fold",
        "heldout_drug",
        "n_matched_cell_types",
        "n_groups_different_valid_cell_counts",
        "mean_a",
        "mean_b",
        "difference_a_minus_b",
    ]
    return results, pd.DataFrame(paired_rows, columns=paired_columns)


def main():
    args = parse_args()
    manifest, methods, groups, drug_scores, summary, source_dir = read_inputs(args)
    if args.output_dir.resolve() == source_dir.resolve():
        raise ValueError("--output-dir must differ from the source rescore directory")
    gene_dir = args.gene_dir or Path(manifest["gene_tables"])
    groups, source_manifest = validate_groups(
        groups, methods, manifest, source_dir, gene_dir
    )
    verification = check_score_tables(
        groups, drug_scores, summary, methods, args.summary_tolerance
    )
    results, paired = compare_methods(groups, methods, args.alpha)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    groups.to_csv(args.output_dir / "validated_group_metrics.csv", index=False)
    verification.to_csv(args.output_dir / "score_verification.csv", index=False)
    paired.to_csv(args.output_dir / "paired_drug_differences.csv", index=False)
    results.to_csv(args.output_dir / "pairwise_significance.csv", index=False)
    info = {
        "input_dir": str(args.input_dir.resolve()),
        "source_rescore_dir": str(source_dir.resolve()),
        "gene_tables": str(gene_dir.resolve()),
        "reference": REFERENCE,
        "mask_mode": MASK_MODE,
        "threshold": manifest["threshold"],
        "metrics": list(METRICS),
        "methods": methods,
        "alpha": args.alpha,
        "test_unit": "Paired drug differences after equal averaging over matched cell-type groups",
        "test_selection": "Shapiro-Wilk on paired drug differences; paired t-test if not rejected, otherwise Wilcoxon signed-rank",
        "multiple_testing": "Holm across all performed method-pair/correlation tests and separately within each metric",
        "fingerprints": "Derived from saved test targets at significance time; prediction schemas and group counts checked, but score-time hashes were not recorded",
        "cell_identity": "Saved prediction rows lack unique cell IDs; matching cell counts and labels cannot prove identity",
        "independence_note": source_manifest.get(
            "different_sample_batch_but_sample_id_or_batch_overlap"
        ),
        "n_folds": int(groups["fold"].nunique()),
        "n_comparisons": len(results),
        "n_tests_performed": int(results["p_value"].notna().sum()),
    }
    with (args.output_dir / "run_manifest.json").open("w") as handle:
        json.dump(info, handle, indent=2)
        handle.write("\n")
    print(
        f"Validated rescore and wrote {len(results)} comparisons to {args.output_dir}",
        flush=True,
    )
    print(
        f"Performed {info['n_tests_performed']} paired tests across {info['n_folds']} drugs.",
        flush=True,
    )


if __name__ == "__main__":
    main()
