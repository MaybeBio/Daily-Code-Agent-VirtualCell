#!/usr/bin/env python3
"""Rescore saved d-spin LODO predictions on the observed LFC tails.

Calculates Pearson r and Spearman rho per cell over the same three gene sets
as changed_metrics_by_tail.py: both tails (|true LFC| > 1), the positive tail
(true LFC > 1), and the negative tail (true LFC < -1). The cutoff is
configurable. Correlations need at least three genes and nonconstant vectors;
otherwise the result is NaN, including for the no-change predictor.

The input is a completed dspin_lodo_ctrl_ref_rescore.py run. Its saved train-
and test-control targets and the original per-cell prediction tables are
reused. Predictions do not change. The validation-control targets are rebuilt
from the saved validation sample_batch groups, using the same pseudobulk and
LFC transformation as the rescore. Validation controls were involved in
checkpoint selection and their results are diagnostic.

Two mask definitions are reported:

* per_reference: each reference defines its own observed-LFC tails, matching
  changed_metrics_by_tail.py.
* fixed_test: the test-control target defines the tails once per drug and
  cell type, and those genes are used for every reference and every method.
  This keeps the gene set fixed when comparing train and test references.

Per-cell correlations are averaged within each drug/cell type, then equally
across cell types for each drug and equally across drugs for the summary,
matching changed_metrics_by_tail.py. Paired reference gaps are calculated
from the same cells before these averages. Tail sizes, mask overlap and valid
correlation counts are saved alongside the scores. A rankings CSV orders the
methods separately for each metric, reference and mask definition.

The input rescore checks that sample_batch groups do not overlap, but its
manifest reports overlaps in broader sample_id/batch labels. Thus separation
of those groups does not establish independent noise at every level. Saved
prediction rows also lack unique cell IDs; their identity is positional.

Run from the repository root::

    python scripts/model_result_comparison/dspin_lodo_ctrl_ref_tail_correlations.py

    # Smaller example; use the exact drug label from the rescore manifest:
    python scripts/model_result_comparison/dspin_lodo_ctrl_ref_tail_correlations.py \\
        --drugs '(-)Epicatechin' --methods eppt context_mean no_change

    # Reuse the two saved references without constructing validation targets:
    python scripts/model_result_comparison/dspin_lodo_ctrl_ref_tail_correlations.py \\
        --references shared test_control
"""

import argparse
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))

from eppt.utils import compress_lfc_tail  # noqa: E402
from scripts.changed_metrics.changed_metrics_by_tail import _tail_corr  # noqa: E402
from scripts.model_result_comparison.helpers.dspin_lodo_ctrl_ref_rescore import (  # noqa: E402
    CONDITION_COL,
    CONTROL_VALUE,
    DEFAULT_RUN_DIR,
    SAMPLE_COL,
    SHARED_TARGET_TOLERANCE,
    load_observation_columns,
    pseudobulk_profiles,
)


DEFAULT_RESCORE_DIR = DEFAULT_RUN_DIR / "model_outputs/lodo_control_rescore"
DEFAULT_OUTPUT_DIR = (
    ROOT / "model_output/baseline_comparison/dspin_control_tail_correlations"
)
REFERENCES = ("shared", "val_control", "test_control")
MASK_MODES = ("per_reference", "fixed_test")
TAILS = ("changed", "up", "down")
METRICS = (
    "changed_pearson",
    "changed_spearman",
    "changed_pearson_up",
    "changed_spearman_up",
    "changed_pearson_down",
    "changed_spearman_down",
)


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--rescore-dir", type=Path, default=DEFAULT_RESCORE_DIR)
    parser.add_argument(
        "--gene-dir",
        type=Path,
        default=None,
        help="Prediction tables; default: gene_tables in the rescore manifest",
    )
    parser.add_argument(
        "--h5ad",
        type=Path,
        default=None,
        help="Dataset used for validation controls; default: input_h5ad in the manifest",
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--drugs", nargs="+", default=None, help="Exact held-out drug labels"
    )
    parser.add_argument(
        "--methods",
        nargs="+",
        default=None,
        help="Methods in the rescore manifest; default: all",
    )
    parser.add_argument(
        "--references", nargs="+", choices=REFERENCES, default=list(REFERENCES)
    )
    parser.add_argument("--mask-mode", choices=("both", *MASK_MODES), default="both")
    parser.add_argument("--threshold", type=float, default=1.0)
    parser.add_argument(
        "--save-per-cell",
        action="store_true",
        help="Also save per-cell scores per fold/method as Parquet",
    )
    args = parser.parse_args()
    if not np.isfinite(args.threshold) or args.threshold < 0:
        parser.error("--threshold must be finite and nonnegative")
    if len(set(args.references)) != len(args.references):
        parser.error("--references contains duplicates")
    if args.methods is not None and len(set(args.methods)) != len(args.methods):
        parser.error("--methods contains duplicates")
    return args


def load_run(args):
    """Read the completed rescore manifest and validate the requested inputs."""
    manifest_path = args.rescore_dir / "run_manifest.json"
    with manifest_path.open() as handle:
        manifest = json.load(handle)
    if "finished" not in manifest:
        raise ValueError(f"Rescore is not marked complete: {manifest_path}")

    folds = manifest["folds"]
    if args.drugs is not None:
        wanted = set(args.drugs)
        available = {fold["heldout_drug"] for fold in folds}
        if wanted - available:
            raise ValueError(f"Drugs not in rescore: {sorted(wanted - available)}")
        folds = [fold for fold in folds if fold["heldout_drug"] in wanted]
    methods = args.methods if args.methods is not None else manifest["methods"]
    unknown = set(methods) - set(manifest["methods"])
    if unknown:
        raise ValueError(f"Methods not in rescore: {sorted(unknown)}")
    if not folds or not methods:
        raise ValueError("No folds or methods selected")

    gene_dir = args.gene_dir or Path(manifest["gene_tables"])
    for fold in folds:
        target_path = args.rescore_dir / "target_vectors" / f"{fold['fold']}.npz"
        if not target_path.is_file():
            raise FileNotFoundError(target_path)
        for method in methods:
            table = gene_dir / f"{fold['fold']}__{method}.parquet"
            if not table.is_file():
                raise FileNotFoundError(table)
    return manifest, folds, methods, gene_dir


def load_targets(path):
    """Load train/test targets in the saved gene and cell-type order."""
    with np.load(path, allow_pickle=False) as data:
        genes = np.asarray(data["genes"], dtype=str)
        types = np.asarray(data["cell_types"], dtype=str)
        train_y = np.asarray(data["train_y"], dtype=np.float32)
        test_y = np.asarray(data["test_y"], dtype=np.float32)
    if len(set(genes)) != len(genes) or len(set(types)) != len(types):
        raise ValueError(f"Duplicate genes or cell types in {path}")
    if train_y.shape != (len(types), len(genes)) or test_y.shape != train_y.shape:
        raise ValueError(f"Unexpected target dimensions in {path}")
    if not np.isfinite(train_y).all() or not np.isfinite(test_y).all():
        raise ValueError(f"Nonfinite targets in {path}")
    return {
        "genes": genes,
        "cell_types": types,
        "shared": train_y,
        "test_control": test_y,
    }


def validation_targets(manifest, folds, targets, h5ad_path):
    """Rebuild held-out LFCs using only the manifest's validation controls.

    The rescore manifest lists disjoint control sample_batch groups. We reuse
    the rescore's per-sample pseudobulk helper and its recorded LFC parameters.
    Missing validation coverage for a cell type produces NaNs, not dropped
    train/test results.
    """
    all_validation_batches = set()
    all_test_batches = set()
    for fold in folds:
        pools = {
            name: set(fold[f"{name}_batches"]) for name in ("train", "val", "test")
        }
        if any(
            pools[a] & pools[b]
            for a, b in (("train", "val"), ("train", "test"), ("val", "test"))
        ):
            raise ValueError(
                f"{fold['fold']}: overlapping control sample_batch groups cannot "
                "be reconstructed from batch lists; use cell-level assignments"
            )
        all_validation_batches.update(pools["val"])
        all_test_batches.update(pools["test"])
    if not all_validation_batches:
        raise ValueError("The rescore manifest has no validation control batches")

    adata = ad.read_h5ad(h5ad_path, backed="r")
    try:
        obs = load_observation_columns(adata)
        for fold in folds:
            if not np.array_equal(
                np.asarray(adata.var_names, dtype=str), targets[fold["fold"]]["genes"]
            ):
                raise ValueError(
                    f"Dataset genes do not match saved targets for {fold['fold']}"
                )

        # Read validation and test controls. Reconstructing the saved test
        # target also verifies that this h5ad matches the source rescore.
        selected_obs = dict(obs)
        selected_obs[CONDITION_COL] = obs[CONDITION_COL].astype(object).copy()
        exclude = (obs[CONDITION_COL] == CONTROL_VALUE) & ~np.isin(
            obs[SAMPLE_COL], list(all_validation_batches | all_test_batches)
        )
        excluded_label = "__excluded_control__"
        if excluded_label in {fold["heldout_drug"] for fold in folds}:
            raise ValueError("Excluded-control marker conflicts with a held-out drug")
        selected_obs[CONDITION_COL][exclude] = excluded_label
        means, lookup = pseudobulk_profiles(adata, selected_obs, folds)
    finally:
        adata.file.close()

    eps = float(manifest["target_eps"])
    floor = float(manifest["target_floor"])
    cap = float(manifest["target_cap"])
    coverage = []
    for fold in folds:
        name = fold["fold"]
        drug = fold["heldout_drug"]
        result = np.full_like(targets[name]["shared"], np.nan)
        for i, cell_type in enumerate(targets[name]["cell_types"]):
            controls = [
                lookup[(CONTROL_VALUE, batch, cell_type)]
                for batch in fold["val_batches"]
                if (CONTROL_VALUE, batch, cell_type) in lookup
            ]
            test_controls = [
                lookup[(CONTROL_VALUE, batch, cell_type)]
                for batch in fold["test_batches"]
                if (CONTROL_VALUE, batch, cell_type) in lookup
            ]
            perturbed = [
                index
                for (condition, _, kind), index in lookup.items()
                if condition == drug and kind == cell_type
            ]
            if not perturbed:
                raise ValueError(f"No held-out pseudobulk for {drug}/{cell_type}")
            if not test_controls:
                raise ValueError(
                    f"No test controls to verify the saved target for {drug}/{cell_type}"
                )
            pert_mean = means[perturbed].mean(axis=0)
            test_ctrl_mean = means[test_controls].mean(axis=0)
            with np.errstate(invalid="ignore", divide="ignore"):
                test_raw = np.log2((pert_mean + eps) / (test_ctrl_mean + eps))
                reconstructed_test = compress_lfc_tail(
                    test_raw, test_ctrl_mean, pert_mean, floor=floor, cap=cap
                )
            test_difference = float(
                np.max(np.abs(reconstructed_test - targets[name]["test_control"][i]))
            )
            if (
                not np.isfinite(test_difference)
                or test_difference > SHARED_TARGET_TOLERANCE
            ):
                raise ValueError(
                    f"Dataset does not reproduce the saved test target for {drug}/{cell_type}: "
                    f"maximum difference {test_difference:.6g}"
                )
            if controls:
                ctrl_mean = means[controls].mean(axis=0)
                with np.errstate(invalid="ignore", divide="ignore"):
                    raw = np.log2((pert_mean + eps) / (ctrl_mean + eps))
                    value = compress_lfc_tail(
                        raw, ctrl_mean, pert_mean, floor=floor, cap=cap
                    )
                if not np.isfinite(value).all():
                    raise ValueError(
                        f"Nonfinite validation target for {drug}/{cell_type}"
                    )
                result[i] = value
            coverage.append(
                {
                    "fold": name,
                    "heldout_drug": drug,
                    "cell_type": cell_type,
                    "n_val_control_batches": len(controls),
                    "val_target_available": bool(controls),
                    "n_test_control_batches": len(test_controls),
                    "max_test_target_difference": test_difference,
                }
            )
        targets[name]["val_control"] = result
    return pd.DataFrame(coverage)


def masks_from_target(target, threshold):
    up = target > threshold
    down = target < -threshold
    return {"changed": up | down, "up": up, "down": down}


def score_group(predictions, truth, mask_target, threshold):
    """Apply the original tail-correlation function to one cell-type group."""
    masks = masks_from_target(mask_target, threshold)
    result = {}
    for tail, mask in masks.items():
        suffix = "" if tail == "changed" else f"_{tail}"
        rho, pearson = _tail_corr(predictions, truth, mask)
        result[f"changed_pearson{suffix}"] = pearson
        result[f"changed_spearman{suffix}"] = rho
    return result, {f"n_genes_{tail}": int(mask.sum()) for tail, mask in masks.items()}


def finite_mean(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return float(values.mean()) if len(values) else np.nan


def score_table(fold, method, table_path, targets, references, mask_modes, threshold):
    """Check a prediction table, then score and pair its cells by cell type."""
    frame = pd.read_parquet(table_path)
    true_cols = [col for col in frame if col.startswith("true_LFC_")]
    pred_cols = [col for col in frame if col.startswith("pred_LFC_")]
    true_genes = [col[len("true_LFC_") :] for col in true_cols]
    pred_genes = [col[len("pred_LFC_") :] for col in pred_cols]
    if (
        not true_genes
        or true_genes != pred_genes
        or not np.array_equal(true_genes, targets["genes"])
    ):
        raise ValueError(f"Gene order does not match saved targets: {table_path}")
    required = {"method", "perturbation", "cell_line"}
    if not required.issubset(frame.columns) or frame[list(required)].isna().any().any():
        raise ValueError(f"Missing prediction metadata: {table_path}")
    if set(frame["method"].astype(str)) != {method}:
        raise ValueError(f"Method labels do not match {table_path}")
    if set(frame["perturbation"].astype(str)) != {fold["heldout_drug"]}:
        raise ValueError(f"Drug labels do not match {table_path}")
    cell_types = frame["cell_line"].astype(str).to_numpy()
    if set(cell_types) != set(targets["cell_types"]):
        raise ValueError(f"Cell types do not match saved targets: {table_path}")
    shared = frame[true_cols].to_numpy(dtype=np.float32)
    predictions = frame[pred_cols].to_numpy(dtype=np.float32)
    if not np.isfinite(shared).all() or not np.isfinite(predictions).all():
        raise ValueError(f"Nonfinite values in {table_path}")
    del frame

    group_rows, gap_rows, per_cell = [], [], []
    for i, cell_type in enumerate(targets["cell_types"]):
        indices = np.flatnonzero(cell_types == cell_type)
        actual = shared[indices]
        expected = targets["shared"][i]
        max_difference = float(np.max(np.abs(actual - expected)))
        threshold_differs = np.any(
            (np.abs(actual) > threshold) != (np.abs(expected) > threshold)
        )
        if max_difference > SHARED_TARGET_TOLERANCE or threshold_differs:
            raise ValueError(
                f"Shared targets do not match for {fold['fold']}/{method}/{cell_type}"
            )
        predicted = predictions[indices]
        test_target = targets["test_control"][i]
        for mode in mask_modes:
            results = {}
            for reference in references:
                truth = targets[reference][i]
                available = bool(np.isfinite(truth).all())
                mask_target = test_target if mode == "fixed_test" else truth
                if available:
                    values, counts = score_group(
                        predicted, truth, mask_target, threshold
                    )
                else:
                    values = {name: np.full(len(indices), np.nan) for name in METRICS}
                    counts = (
                        {
                            f"n_genes_{key}": int(mask.sum())
                            for key, mask in masks_from_target(
                                test_target, threshold
                            ).items()
                        }
                        if mode == "fixed_test"
                        else {f"n_genes_{key}": np.nan for key in TAILS}
                    )
                results[reference] = values
                row = {
                    "fold": fold["fold"],
                    "heldout_drug": fold["heldout_drug"],
                    "method": method,
                    "cell_type": cell_type,
                    "reference": reference,
                    "mask_mode": mode,
                    "n_cells": len(indices),
                    "reference_available": available,
                    **counts,
                }
                for metric in METRICS:
                    row[metric] = finite_mean(values[metric])
                    row[f"n_valid_cells_{metric}"] = int(
                        np.isfinite(values[metric]).sum()
                    )
                group_rows.append(row)
                cell_block = pd.DataFrame(
                    {
                        "row_in_saved_table": indices,
                        "cell_type": cell_type,
                        "reference": reference,
                        "mask_mode": mode,
                        **values,
                    }
                )
                per_cell.append(cell_block)

            if "shared" in results:
                for other in ("val_control", "test_control"):
                    if other not in results:
                        continue
                    row = {
                        "fold": fold["fold"],
                        "heldout_drug": fold["heldout_drug"],
                        "method": method,
                        "cell_type": cell_type,
                        "comparison": f"{other}_minus_shared",
                        "mask_mode": mode,
                    }
                    for metric in METRICS:
                        first, second = (
                            results["shared"][metric],
                            results[other][metric],
                        )
                        valid = np.isfinite(first) & np.isfinite(second)
                        row[metric] = finite_mean(second[valid] - first[valid])
                        row[f"n_paired_cells_{metric}"] = int(valid.sum())
                    gap_rows.append(row)
    cells = pd.concat(per_cell, ignore_index=True)
    cells.insert(0, "method", method)
    cells.insert(0, "heldout_drug", fold["heldout_drug"])
    cells.insert(0, "fold", fold["fold"])
    return group_rows, gap_rows, cells


def mask_overlap_rows(folds, targets, references, threshold):
    """Compare reference-specific masks with the test-control mask."""
    rows = []
    for fold in folds:
        target = targets[fold["fold"]]
        for i, cell_type in enumerate(target["cell_types"]):
            test_masks = masks_from_target(target["test_control"][i], threshold)
            for reference in references:
                reference_target = target[reference][i]
                available = bool(np.isfinite(reference_target).all())
                ref_masks = (
                    masks_from_target(reference_target, threshold)
                    if available
                    else None
                )
                for tail in TAILS:
                    test_mask = test_masks[tail]
                    row = {
                        "fold": fold["fold"],
                        "heldout_drug": fold["heldout_drug"],
                        "cell_type": cell_type,
                        "reference": reference,
                        "tail": tail,
                        "n_test_genes": int(test_mask.sum()),
                        "reference_available": available,
                    }
                    if available:
                        ref_mask = ref_masks[tail]
                        row.update(
                            {
                                "n_reference_genes": int(ref_mask.sum()),
                                "n_in_both": int((test_mask & ref_mask).sum()),
                                "n_only_test": int((test_mask & ~ref_mask).sum()),
                                "n_only_reference": int((ref_mask & ~test_mask).sum()),
                            }
                        )
                    else:
                        row.update(
                            {
                                key: np.nan
                                for key in (
                                    "n_reference_genes",
                                    "n_in_both",
                                    "n_only_test",
                                    "n_only_reference",
                                )
                            }
                        )
                    rows.append(row)
    return pd.DataFrame(rows)


def summarize_groups(groups, kind):
    """Mean over cell types per drug, then mean and population SD over drugs."""
    category = "reference" if kind == "scores" else "comparison"
    group_keys = ["fold", "heldout_drug", "method", category, "mask_mode"]
    values = list(METRICS)
    if kind == "scores":
        values += [f"n_genes_{tail}" for tail in TAILS]
    by_drug = groups.groupby(group_keys, dropna=False)[values].mean().reset_index()
    n_types = (
        groups.groupby(group_keys, dropna=False)
        .size()
        .rename("n_cell_types")
        .reset_index()
    )
    by_drug = by_drug.merge(n_types, on=group_keys, validate="one_to_one")
    if kind == "scores":
        n_cells = (
            groups.groupby(group_keys, dropna=False)["n_cells"].sum().reset_index()
        )
        by_drug = by_drug.merge(n_cells, on=group_keys, validate="one_to_one")
    for metric in METRICS:
        n_valid = (
            groups.groupby(group_keys, dropna=False)[metric]
            .count()
            .rename(f"n_valid_cell_types_{metric}")
            .reset_index()
        )
        by_drug = by_drug.merge(n_valid, on=group_keys, validate="one_to_one")

    summary_keys = ["method", category, "mask_mode"]
    aggregate = by_drug.groupby(summary_keys, dropna=False)
    summary = aggregate.size().rename("n_drugs").reset_index()
    if kind == "scores":
        n_cells = aggregate["n_cells"].sum().rename("total_n_test_cells").reset_index()
        summary = summary.merge(n_cells, on=summary_keys, validate="one_to_one")
    for metric in values:
        stats = (
            aggregate[metric]
            .agg(["mean", lambda x: x.std(ddof=0), "count"])
            .reset_index()
        )
        stats = stats.rename(
            columns={
                "mean": metric,
                "<lambda_0>": f"{metric}_std",
                "count": f"n_valid_drugs_{metric}",
            }
        )
        summary = summary.merge(stats, on=summary_keys, validate="one_to_one")
    return by_drug, summary


def rank_summary(summary):
    """Rank mean correlations, retaining NaN when a method is undefined."""
    rows = []
    for record in summary.to_dict("records"):
        for metric in METRICS:
            rows.append(
                {
                    "method": record["method"],
                    "reference": record["reference"],
                    "mask_mode": record["mask_mode"],
                    "metric": metric,
                    "mean_correlation": record[metric],
                    "n_valid_drugs": record[f"n_valid_drugs_{metric}"],
                    "n_drugs": record["n_drugs"],
                }
            )
    rankings = pd.DataFrame(rows)
    rankings["rank"] = (
        rankings.groupby(["reference", "mask_mode", "metric"])["mean_correlation"]
        .rank(method="min", ascending=False)
        .astype("Int64")
    )
    return rankings.sort_values(["reference", "mask_mode", "metric", "rank", "method"])


def main():
    args = parse_args()
    manifest, folds, methods, gene_dir = load_run(args)
    modes = list(MASK_MODES) if args.mask_mode == "both" else [args.mask_mode]
    target_map = {
        fold["fold"]: load_targets(
            args.rescore_dir / "target_vectors" / f"{fold['fold']}.npz"
        )
        for fold in folds
    }
    coverage = None
    if "val_control" in args.references:
        h5ad_path = args.h5ad or Path(manifest["input_h5ad"])
        print(f"Building validation-control targets from {h5ad_path}", flush=True)
        coverage = validation_targets(manifest, folds, target_map, h5ad_path)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.save_per_cell:
        (args.output_dir / "per_file_cells").mkdir(exist_ok=True)
    if coverage is not None:
        coverage.to_csv(
            args.output_dir / "validation_control_coverage.csv", index=False
        )
    mask_overlap_rows(folds, target_map, args.references, args.threshold).to_csv(
        args.output_dir / "tail_mask_overlap.csv", index=False
    )

    groups, gaps = [], []
    total = len(folds) * len(methods)
    count = 0
    for fold in folds:
        for method in methods:
            table_path = gene_dir / f"{fold['fold']}__{method}.parquet"
            rows, paired, cells = score_table(
                fold,
                method,
                table_path,
                target_map[fold["fold"]],
                args.references,
                modes,
                args.threshold,
            )
            groups.extend(rows)
            gaps.extend(paired)
            if args.save_per_cell:
                cells.to_parquet(
                    args.output_dir
                    / "per_file_cells"
                    / f"{fold['fold']}__{method}.parquet",
                    index=False,
                )
            count += 1
            print(
                f"Scored {count}/{total}: {fold['heldout_drug']} / {method}", flush=True
            )

    group_frame = pd.DataFrame(groups)
    group_frame.to_csv(args.output_dir / "per_cell_type_metrics.csv", index=False)
    drug_scores, summary = summarize_groups(group_frame, "scores")
    drug_scores.to_csv(args.output_dir / "per_drug_metrics.csv", index=False)
    summary.to_csv(args.output_dir / "summary_by_reference.csv", index=False)
    rank_summary(summary).to_csv(args.output_dir / "rankings.csv", index=False)
    if gaps:
        gap_frame = pd.DataFrame(gaps)
        gap_frame.to_csv(
            args.output_dir / "per_cell_type_reference_gaps.csv", index=False
        )
        drug_gaps, gap_summary = summarize_groups(gap_frame, "gaps")
        drug_gaps.to_csv(args.output_dir / "per_drug_reference_gaps.csv", index=False)
        gap_summary.to_csv(args.output_dir / "summary_reference_gaps.csv", index=False)

    run_info = {
        "source_rescore": str(args.rescore_dir.resolve()),
        "source_manifest": str((args.rescore_dir / "run_manifest.json").resolve()),
        "gene_tables": str(gene_dir.resolve()),
        "h5ad_for_validation": str(
            (args.h5ad or Path(manifest["input_h5ad"])).resolve()
        )
        if "val_control" in args.references
        else None,
        "methods": methods,
        "folds": [fold["fold"] for fold in folds],
        "references": args.references,
        "mask_modes": modes,
        "threshold": args.threshold,
        "lfc_parameters": {
            "eps": manifest["target_eps"],
            "floor": manifest["target_floor"],
            "cap": manifest["target_cap"],
        },
        "aggregation": "Mean per cell type, then equal mean across cell types per drug, then equal mean across drugs",
        "paired_gaps": "Other reference minus shared; finite paired per-cell correlations averaged by cell type and drug",
        "per_reference_mask": "Observed LFC from each reference defines its own tails",
        "fixed_test_mask": "Test-control observed LFC defines the same tails for all references and methods",
        "undefined_correlations": "NaN for fewer than three selected genes or zero variance",
        "validation_reference": "Diagnostic; validation controls may have influenced checkpoint selection",
        "independence_note": manifest.get(
            "different_sample_batch_but_sample_id_or_batch_overlap"
        ),
        "cell_identity": "Prediction rows lack unique cell IDs; pairing uses their positional rows within each saved table",
        "save_per_cell": args.save_per_cell,
    }
    with (args.output_dir / "run_manifest.json").open("w") as handle:
        json.dump(run_info, handle, indent=2)
        handle.write("\n")
    print(f"Saved tail correlations to {args.output_dir}", flush=True)


if __name__ == "__main__":
    main()
