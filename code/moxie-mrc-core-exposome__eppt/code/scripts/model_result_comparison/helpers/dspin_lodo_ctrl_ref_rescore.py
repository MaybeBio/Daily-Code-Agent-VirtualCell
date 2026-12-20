#!/usr/bin/env python3
"""Rescore saved d-spin LODO predictions using held-out control samples.

Each prediction table is scored twice, without changing the predictions:

* ``shared`` uses the saved target referenced to the fold's training controls.
* ``test_control`` uses the same held-out drug cells referenced to the fold's
  test-split controls. Validation controls are not used for this reference.

The train and test ``sample_batch`` groups must be disjoint. The script also
reports overlaps in the broader ``sample_id`` and ``batch`` columns; different
``sample_batch`` values do not establish independence at those levels.

Control and held-out profiles are pseudobulked by sample and cell type, then
averaged over samples, matching ``compute_split_lfc_targets``. The shared
targets reconstructed this way are checked against every saved prediction
table before it is scored. Original per-drug scores are also checked against
``lodo_per_drug_metrics.csv``.

The LFC compression settings below reproduce the saved d-spin targets. They
are the existing target function defaults, rather than the values in the
separate d-spin compression JSON. Changing them would change both answer keys.

Score differences can reflect control-reference noise or composition as well
as shared-reference effects; they are not direct estimates of inflation. The
changed-gene and tail gene sets are selected separately for each reference.

Outputs include per-drug scores, reference gaps, EPPT-versus-baseline margins,
per-cell scores, control overlap counts, reference diagnostics and validation
results. Per-cell row numbers are positional: the prediction tables do not
contain unique cell IDs. AUPRC is not calculated by this script.

Examples, from the repository root::

    python scripts/model_result_comparison/dspin_lodo_ctrl_ref_rescore.py

    python scripts/model_result_comparison/dspin_lodo_ctrl_ref_rescore.py \\
        --drugs '(-)Epicatechin' --output-dir /tmp/dspin_ref_example

    python scripts/model_result_comparison/dspin_lodo_ctrl_ref_rescore.py \\
        --output-dir model_output/baseline_comparison/dspin_control_rescore \\
        --resume
"""

import argparse
import hashlib
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

# A worker processes one prediction table. Keep numerical library threads from
# multiplying across workers, as in the original rescore.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import anndata as ad
import numpy as np
import pandas as pd
import pyarrow as pa
import torch
from scipy.sparse import csr_matrix, issparse

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "src"))

from eppt.utils import compress_lfc_tail  # noqa: E402
from scripts.model_result_comparison.compare_lodo_baselines import (  # noqa: E402
    DEFAULT_LFC_CAP,
    DEFAULT_LFC_FLOOR,
    H5AD_PATH,
    LODO_DIR,
    METHODS,
    REPORT_TO_DATASET_DRUG,
    SPLIT_JSON,
    discover_folds,
    load_drug_split,
    resolve_lfc_params,
    safe_name,
)
from scripts.model_result_comparison.compare_loso_baselines import (  # noqa: E402
    evaluate_predictions,
)


DEFAULT_RUN_DIR = Path(LODO_DIR).parent.parent
DEFAULT_GENE_DIR = DEFAULT_RUN_DIR / "model_outputs" / "metrics_csvs" / "per_cell_gene_lfc"
DEFAULT_ORIGINAL_METRICS = DEFAULT_RUN_DIR / "model_outputs" / "metrics_csvs" / "lodo_per_drug_metrics.csv"
DEFAULT_OUTPUT_DIR = REPO_ROOT / "model_output" / "baseline_comparison" / "dspin_control_rescore"

CONDITION_COL = "condition_merged"
CONTROL_VALUE = "CONTROL"
SAMPLE_COL = "sample_batch"
CELLTYPE_COL = "cell_type_coarse"

LFC_EPS = 1e-6
LFC_FLOOR = DEFAULT_LFC_FLOOR
LFC_CAP = DEFAULT_LFC_CAP
CHANGED_THRESHOLD = 1.0
SHARED_TARGET_TOLERANCE = 1e-4
SCORE_TOLERANCE = 5e-4

CELL_METRICS = (
    "mse",
    "huber",
    "pearson",
    "spearman",
    "changed_n",
    "changed_huber",
    "changed_spearman",
)

DEG_METRICS = (
    "deg_pearson",
    "deg_spearman",
    "deg_precision",
    "deg_recall",
    "deg_f1",
    "n_true_deg",
    "n_pred_deg",
)

SUMMARY_METRICS = (
    "mse",
    "huber",
    "changed_huber",
    "pearson",
    "spearman",
    "changed_spearman",
    "huber_up",
    "huber_down",
    *DEG_METRICS[:5],
    "changed_n",
    *DEG_METRICS[5:],
)

MARGIN_METRICS = (
    "mse",
    "huber",
    "changed_huber",
    "pearson",
    "spearman",
    "deg_pearson",
    "deg_f1",
)

LOWER_IS_BETTER = {"mse", "huber", "changed_huber"}
ORIGINAL_METRICS = ("huber", "changed_huber", "pearson", "spearman")


# ── Input paths, fold assignments and control splits ────────────────────
def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--h5ad", type=Path, default=Path(H5AD_PATH))
    parser.add_argument("--split-json", type=Path, default=Path(SPLIT_JSON))
    parser.add_argument("--lodo-dir", type=Path, default=Path(LODO_DIR))
    parser.add_argument("--gene-dir", type=Path, default=DEFAULT_GENE_DIR)
    parser.add_argument("--original-metrics", type=Path, default=DEFAULT_ORIGINAL_METRICS)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--drugs",
        nargs="+",
        default=None,
        help="Held-out drug names to rescore; defaults to all completed folds.",
    )
    parser.add_argument(
        "--methods",
        nargs="+",
        choices=METHODS,
        default=list(METHODS),
        help="Models to rescore; defaults to all comparator methods.",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Number of prediction tables to score concurrently (default: 4).",
    )
    parser.add_argument(
        "--deg-lfc-thresh",
        type=float,
        default=1.0,
        help="Threshold for the per-drug DEG metrics (default: 1.0).",
    )
    parser.add_argument(
        "--lfc-params-json",
        type=str,
        default=None,
        help="Path to *_lfc_compression_params.json (default: auto-detected next to --lodo-dir)",
    )
    parser.add_argument(
        "--lfc-floor",
        type=float,
        default=None,
        help=f"Override LFC compression floor (default from JSON or {LFC_FLOOR:.6f})",
    )
    parser.add_argument(
        "--lfc-cap",
        type=float,
        default=None,
        help=f"Override LFC compression cap (default from JSON or {LFC_CAP:.6f})",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Reuse matching completed prediction-table scores in the output directory.",
    )
    args = parser.parse_args()

    if args.workers < 1:
        parser.error("--workers must be at least 1")
    if not np.isfinite(args.deg_lfc_thresh) or args.deg_lfc_thresh < 0:
        parser.error("--deg-lfc-thresh must be finite and nonnegative")
    if len(set(args.methods)) != len(args.methods):
        parser.error("--methods must not contain duplicates")

    return args


def prepare_output_dir(path, resume):
    """Avoid overwriting a previous rescore unless it is being resumed."""
    if path.exists() and any(path.iterdir()) and not resume:
        raise FileExistsError(
            f"Output directory is not empty: {path}. "
            "Choose another directory or use --resume."
        )

    path.mkdir(parents=True, exist_ok=True)
    (path / "target_vectors").mkdir(exist_ok=True)
    (path / "per_file_cells").mkdir(exist_ok=True)
    (path / "per_file_scores").mkdir(exist_ok=True)


def load_observation_columns(adata):
    """Read the metadata needed to reconstruct the saved split assignments."""
    required = [CONDITION_COL, SAMPLE_COL, CELLTYPE_COL]
    missing = [column for column in required if column not in adata.obs]
    if missing:
        raise ValueError(f"Missing h5ad observation columns: {missing}")
    if adata.obs[required].isna().any().any():
        raise ValueError("Condition, sample_batch and cell type must not be missing")

    columns = {}
    for column in required:
        columns[column] = adata.obs[column].astype(str).to_numpy()

    for column in ("sample_id", "batch"):
        if column in adata.obs:
            if adata.obs[column].isna().any():
                raise ValueError(f"Observation column {column!r} contains missing values")
            columns[column] = adata.obs[column].astype(str).to_numpy()

    return columns


def load_original_metrics(path):
    """Index the existing per-drug results for shared-score validation."""
    data = pd.read_csv(path)
    required = {"heldout_drug", "method", "n_cells", *ORIGINAL_METRICS}
    missing = required - set(data.columns)
    if missing:
        raise ValueError(f"Missing columns in {path}: {sorted(missing)}")

    data["heldout_drug"] = data["heldout_drug"].replace(REPORT_TO_DATASET_DRUG)
    if data.duplicated(["heldout_drug", "method"]).any():
        raise ValueError(f"Duplicate drug/method rows in {path}")

    return data.set_index(["heldout_drug", "method"])


def selected_folds(lodo_dir, all_drugs, requested_drugs):
    """Use the same checkpoint and drug-name lookup as the LODO comparison."""
    folds = discover_folds(lodo_dir, all_drugs)

    if requested_drugs is not None:
        requested = set(requested_drugs)
        available = {drug for drug, _, _ in folds}
        missing = sorted(requested - available)
        if missing:
            raise ValueError(f"Requested drugs have no completed fold: {missing}")
        folds = [fold for fold in folds if fold[0] in requested]

    return folds


def record_control_overlap(fold_name, heldout_drug, control_indices, labels, obs):
    """Summarize train/test overlap for each available control metadata field."""
    row = {"fold": fold_name, "heldout_drug": heldout_drug}

    for column in ("sample_id", "batch", SAMPLE_COL):
        if column not in obs:
            continue

        values = obs[column][control_indices]
        train_values = set(values[labels == "train"])
        test_values = set(values[labels == "test"])

        row[f"n_train_{column}"] = len(train_values)
        row[f"n_test_{column}"] = len(test_values)
        row[f"n_shared_{column}"] = len(train_values & test_values)

    return row


def prepare_folds(folds, all_drugs, obs, gene_dir, methods, original_metrics):
    """Validate saved assignments and collect control samples for each fold."""
    conditions = obs[CONDITION_COL]
    cell_types = obs[CELLTYPE_COL]
    sample_batches = obs[SAMPLE_COL]

    prepared = []
    overlap_rows = []

    for heldout_drug, checkpoint, assignments_path in folds:
        fold_name = checkpoint.parent.name
        training_mask = (conditions == CONTROL_VALUE) | (
            np.isin(conditions, all_drugs) & (conditions != heldout_drug)
        )
        training_indices = np.flatnonzero(training_mask)

        report = pd.read_csv(assignments_path)
        required = {"split", "perturbation", CELLTYPE_COL}
        missing = required - set(report.columns)
        if missing:
            raise ValueError(f"{assignments_path} is missing columns: {sorted(missing)}")
        if len(report) != len(training_indices):
            raise ValueError(f"{assignments_path} has the wrong number of rows")

        reported_conditions = (
            report["perturbation"].astype(str).replace(REPORT_TO_DATASET_DRUG).to_numpy()
        )
        reported_types = report[CELLTYPE_COL].astype(str).to_numpy()

        if not np.array_equal(reported_conditions, conditions[training_indices]):
            raise ValueError(f"{assignments_path} does not match dataset conditions")
        if not np.array_equal(reported_types, cell_types[training_indices]):
            raise ValueError(f"{assignments_path} does not match dataset cell types")

        labels = report["split"].astype(str).to_numpy()
        unexpected = set(labels) - {"train", "val", "test"}
        if unexpected:
            raise ValueError(f"Unexpected split labels in {assignments_path}: {unexpected}")

        control_mask = conditions[training_indices] == CONTROL_VALUE
        control_indices = training_indices[control_mask]
        control_labels = labels[control_mask]
        control_batches = sample_batches[control_indices]

        pools = {}
        for split in ("train", "val", "test"):
            pools[split] = sorted(set(control_batches[control_labels == split]))

        if not pools["train"] or not pools["test"]:
            raise ValueError(f"{fold_name}: train and test controls are both required")

        for first, second in (("train", "val"), ("train", "test"), ("val", "test")):
            if set(pools[first]) & set(pools[second]):
                raise ValueError(
                    f"{fold_name}: control sample_batch values overlap between "
                    f"{first} and {second}"
                )

        tables = {}
        for method in methods:
            table = gene_dir / f"{fold_name}__{method}.parquet"
            if not table.exists():
                table = gene_dir / f"{safe_name(heldout_drug)}__{method}.parquet"
            if not table.exists():
                raise FileNotFoundError(f"Missing prediction table for {fold_name}/{method}")
            if (heldout_drug, method) not in original_metrics.index:
                raise ValueError(f"No original metric row for {heldout_drug}/{method}")
            tables[method] = str(table.resolve())

        prepared.append(
            {
                "fold": fold_name,
                "heldout_drug": heldout_drug,
                "train_batches": pools["train"],
                "val_batches": pools["val"],
                "test_batches": pools["test"],
                "n_train_controls": int((control_labels == "train").sum()),
                "n_test_controls": int((control_labels == "test").sum()),
                "tables": tables,
            }
        )
        overlap_rows.append(
            record_control_overlap(fold_name, heldout_drug, control_indices, control_labels, obs)
        )

    return prepared, pd.DataFrame(overlap_rows)


# ── Training- and test-control reference targets ───────────────────────
def pseudobulk_profiles(adata, obs, folds):
    """Mean expression for each condition, sample batch and cell type."""
    conditions = obs[CONDITION_COL]
    samples = obs[SAMPLE_COL]
    cell_types = obs[CELLTYPE_COL]
    heldout_drugs = [fold["heldout_drug"] for fold in folds]

    selected = np.flatnonzero(
        (conditions == CONTROL_VALUE) | np.isin(conditions, heldout_drugs)
    )
    metadata = pd.DataFrame(
        {
            "condition": conditions[selected],
            "sample": samples[selected],
            "cell_type": cell_types[selected],
        }
    )

    group_keys = pd.MultiIndex.from_frame(metadata)
    group_codes, unique_groups = pd.factorize(group_keys, sort=False)
    group_sizes = np.bincount(group_codes)

    print(
        f"Reading {len(selected):,} control and held-out cells for "
        f"{len(unique_groups):,} sample/cell-type pseudobulks.",
        flush=True,
    )

    expression = adata.X[selected, :]
    if not issparse(expression):
        expression = csr_matrix(expression)
    else:
        expression = expression.tocsr()

    weights = csr_matrix(
        (
            1.0 / group_sizes[group_codes],
            (group_codes, np.arange(len(selected))),
        ),
        shape=(len(unique_groups), len(selected)),
    )
    means = (weights @ expression).toarray()
    lookup = {tuple(key): index for index, key in enumerate(unique_groups)}

    return means, lookup


def compute_target(perturbed_mean, control_mean, floor=LFC_FLOOR, cap=LFC_CAP):
    """Use the same LFC and compression settings as the saved targets."""
    lfc = np.log2((perturbed_mean + LFC_EPS) / (control_mean + LFC_EPS))

    # The unused branch of the helper's np.where can trigger invalid-log
    # warnings for values below the cap; the returned values are checked below.
    with np.errstate(invalid="ignore"):
        target = compress_lfc_tail(
            lfc,
            control_mean,
            perturbed_mean,
            floor=floor,
            cap=cap,
        )

    if not np.isfinite(target).all():
        raise ValueError("The reconstructed LFC target contains nonfinite values")

    return target.astype(np.float32)


def save_reference_targets(
    folds, obs, genes, means, lookup, output_dir, lfc_floor=LFC_FLOOR, lfc_cap=LFC_CAP
):
    """Save train- and test-control targets for each drug and cell type."""
    conditions = obs[CONDITION_COL]
    cell_types = obs[CELLTYPE_COL]
    diagnostics = []

    for fold in folds:
        heldout_drug = fold["heldout_drug"]
        heldout_types = sorted(set(cell_types[conditions == heldout_drug]))
        if not heldout_types:
            raise ValueError(f"No held-out cells found for {heldout_drug}")

        train_targets = []
        test_targets = []

        for cell_type in heldout_types:
            control_means = {}
            control_counts = {}

            for split in ("train", "test"):
                indices = [
                    lookup[(CONTROL_VALUE, batch, cell_type)]
                    for batch in fold[f"{split}_batches"]
                    if (CONTROL_VALUE, batch, cell_type) in lookup
                ]
                if not indices:
                    raise ValueError(
                        f"{fold['fold']}/{cell_type}: no {split} control reference"
                    )

                control_means[split] = means[indices].mean(axis=0)
                control_counts[split] = len(indices)

            perturbation_indices = [
                index
                for (condition, _, group_type), index in lookup.items()
                if condition == heldout_drug and group_type == cell_type
            ]
            if not perturbation_indices:
                raise ValueError(f"{heldout_drug}/{cell_type}: no held-out pseudobulk")

            perturbed_mean = means[perturbation_indices].mean(axis=0)
            train_target = compute_target(
                perturbed_mean, control_means["train"], floor=lfc_floor, cap=lfc_cap
            )
            test_target = compute_target(
                perturbed_mean, control_means["test"], floor=lfc_floor, cap=lfc_cap
            )

            train_targets.append(train_target)
            test_targets.append(test_target)

            difference = np.abs(train_target - test_target)
            diagnostics.append(
                {
                    "fold": fold["fold"],
                    "heldout_drug": heldout_drug,
                    "cell_type": cell_type,
                    "n_train_control_batches": control_counts["train"],
                    "n_test_control_batches": control_counts["test"],
                    "n_heldout_cells": int(
                        ((conditions == heldout_drug) & (cell_types == cell_type)).sum()
                    ),
                    "mean_abs_reference_target_difference": float(difference.mean()),
                    "max_abs_reference_target_difference": float(difference.max()),
                }
            )

        target_path = output_dir / "target_vectors" / f"{fold['fold']}.npz"
        np.savez(
            target_path,
            cell_types=np.asarray(heldout_types, dtype=str),
            genes=np.asarray(genes, dtype=str),
            train_y=np.asarray(train_targets),
            test_y=np.asarray(test_targets),
        )

    return pd.DataFrame(diagnostics)


# ── Prediction scoring and resumable cache ─────────────────────────────
def source_digest():
    """Invalidate cached scores when this script or its metric helpers change."""
    files = (
        Path(__file__).resolve(),
        REPO_ROOT / "scripts" / "model_result_comparison" / "compare_loso_baselines.py",
        REPO_ROOT / "src" / "eppt" / "utils.py",
    )
    digest = hashlib.sha256()
    for path in files:
        digest.update(path.read_bytes())
    return digest.hexdigest()


def reference_digest(path):
    """Hash array contents rather than the timestamp of the NPZ container."""
    digest = hashlib.sha256()
    with np.load(path) as data:
        for name in ("cell_types", "genes", "train_y", "test_y"):
            digest.update(data[name].tobytes())
    return digest.hexdigest()


def score_signature(table_path, target_digest, code_digest, deg_lfc_thresh):
    stat = table_path.stat()
    parts = (
        str(table_path.resolve()),
        str(stat.st_size),
        str(stat.st_mtime_ns),
        target_digest,
        code_digest,
        str(deg_lfc_thresh),
    )
    return hashlib.sha256("\n".join(parts).encode()).hexdigest()


def initialize_worker():
    """Limit nested numerical and Arrow threads in each scoring process."""
    pa.set_cpu_count(2)
    pa.set_io_thread_count(2)
    torch.set_num_threads(1)


def finite_mean(values):
    """Return a JSON-compatible mean, or None if no values are defined."""
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    return float(finite.mean()) if len(finite) else None


def tail_huber(predictions, targets, cell_types):
    """Per-cell Huber losses on the positive and negative true-LFC tails."""
    up = np.full(len(targets), np.nan)
    down = np.full(len(targets), np.nan)

    for cell_type in np.unique(cell_types):
        indices = np.flatnonzero(cell_types == cell_type)
        target = targets[indices[0]]
        difference = predictions[indices] - target
        absolute = np.abs(difference)
        losses = np.where(
            absolute <= 1.0,
            0.5 * difference * difference,
            absolute - 0.5,
        )

        up_mask = target > CHANGED_THRESHOLD
        down_mask = target < -CHANGED_THRESHOLD
        if up_mask.any():
            up[indices] = losses[:, up_mask].mean(axis=1)
        if down_mask.any():
            down[indices] = losses[:, down_mask].mean(axis=1)

    return up, down


def score_prediction_table(job):
    """Score one saved prediction table against the two reference targets."""
    fold = job["fold"]
    method = job["method"]
    heldout_drug = job["heldout_drug"]
    table_path = Path(job["table_path"])
    target_path = Path(job["target_path"])
    cell_output = Path(job["cell_output"])

    frame = pd.read_parquet(table_path)
    true_cols = [column for column in frame if column.startswith("true_LFC_")]
    pred_cols = [column for column in frame if column.startswith("pred_LFC_")]
    true_genes = [column[len("true_LFC_") :] for column in true_cols]
    pred_genes = [column[len("pred_LFC_") :] for column in pred_cols]

    if not true_genes or true_genes != pred_genes:
        raise ValueError(f"True and predicted gene order differs in {table_path}")
    if set(frame["method"].astype(str)) != {method}:
        raise ValueError(f"Method labels do not match {table_path}")
    if set(frame["perturbation"].astype(str)) != {heldout_drug}:
        raise ValueError(f"Perturbation labels do not match {table_path}")

    cell_types = frame["cell_line"].astype(str).to_numpy()
    groups = frame["perturbation"].astype(str).to_numpy()
    shared_targets = frame[true_cols].to_numpy(dtype=np.float32)
    predictions = frame[pred_cols].to_numpy(dtype=np.float32)
    del frame

    if not np.isfinite(shared_targets).all() or not np.isfinite(predictions).all():
        raise ValueError(f"Nonfinite targets or predictions in {table_path}")

    test_targets = np.empty_like(shared_targets)
    max_target_difference = 0.0
    threshold_disagreements = 0

    with np.load(target_path) as targets:
        if not np.array_equal(np.asarray(true_genes), targets["genes"]):
            raise ValueError(f"Genes in {table_path} do not match the target vectors")
        if set(cell_types) != set(targets["cell_types"]):
            raise ValueError(f"Cell types in {table_path} do not match the target vectors")

        for index, cell_type in enumerate(targets["cell_types"]):
            rows = np.flatnonzero(cell_types == cell_type)
            first_target = shared_targets[rows[0]]
            expected = np.broadcast_to(first_target, (len(rows), len(first_target)))

            if not np.array_equal(shared_targets[rows], expected):
                raise ValueError(f"Shared targets vary within {cell_type} in {table_path}")

            reconstructed = targets["train_y"][index]
            difference = float(np.max(np.abs(first_target - reconstructed)))
            max_target_difference = max(max_target_difference, difference)
            threshold_disagreements += int(
                np.sum(
                    (np.abs(first_target) > CHANGED_THRESHOLD)
                    != (np.abs(reconstructed) > CHANGED_THRESHOLD)
                )
            )
            test_targets[rows] = targets["test_y"][index]

    if max_target_difference > SHARED_TARGET_TOLERANCE or threshold_disagreements:
        raise ValueError(
            f"Reconstructed shared target differs for {table_path}: "
            f"max difference={max_target_difference}, "
            f"threshold disagreements={threshold_disagreements}"
        )

    result_rows = []
    cell_frames = []

    for reference, truth in (("shared", shared_targets), ("test_control", test_targets)):
        metrics = evaluate_predictions(
            predictions,
            truth,
            groups,
            deg_mode="threshold",
            deg_lfc_thresh=job["deg_lfc_thresh"],
        )
        if len(metrics["drug_rows"]) != 1:
            raise ValueError(f"Expected one held-out drug in {table_path}")

        huber_up, huber_down = tail_huber(predictions, truth, cell_types)
        cells = pd.DataFrame(
            {
                "fold": fold,
                "heldout_drug": heldout_drug,
                "method": method,
                "reference": reference,
                "row_in_saved_table": np.arange(len(truth)),
                "cell_type": cell_types,
            }
        )
        for metric in CELL_METRICS:
            cells[metric] = metrics[metric]
        cells["huber_up"] = huber_up
        cells["huber_down"] = huber_down
        cell_frames.append(cells)

        row = {
            "fold": fold,
            "heldout_drug": heldout_drug,
            "method": method,
            "reference": reference,
            "n_cells": len(truth),
            "max_shared_target_difference": max_target_difference,
            "shared_threshold_disagreements": threshold_disagreements,
        }
        for metric in CELL_METRICS:
            row[metric] = finite_mean(metrics[metric])
        for metric in ("huber_up", "huber_down"):
            row[metric] = finite_mean(cells.groupby("cell_type", sort=False)[metric].mean())
        for metric in DEG_METRICS:
            row[metric] = float(metrics["drug_rows"][0][metric])

        result_rows.append(row)

    temporary = cell_output.with_name(cell_output.name + ".tmp")
    pd.concat(cell_frames, ignore_index=True).to_parquet(temporary, index=False)
    temporary.replace(cell_output)

    return result_rows


def score_all_tables(folds, methods, output_dir, workers, deg_lfc_thresh, resume):
    """Score tables in parallel, keeping a checked cache for interrupted runs."""
    code_digest = source_digest()
    jobs = []
    rows = []

    for fold in folds:
        target_path = output_dir / "target_vectors" / f"{fold['fold']}.npz"
        target_hash = reference_digest(target_path)

        for method in methods:
            table_path = Path(fold["tables"][method])
            filename = f"{fold['fold']}__{method}"
            cell_output = output_dir / "per_file_cells" / f"{filename}.parquet"
            cache_path = output_dir / "per_file_scores" / f"{filename}.json"
            signature = score_signature(
                table_path,
                target_hash,
                code_digest,
                deg_lfc_thresh,
            )

            job = {
                "fold": fold["fold"],
                "heldout_drug": fold["heldout_drug"],
                "method": method,
                "table_path": str(table_path),
                "target_path": str(target_path),
                "cell_output": str(cell_output),
                "cache_path": str(cache_path),
                "signature": signature,
                "deg_lfc_thresh": deg_lfc_thresh,
            }

            if resume and cache_path.exists() and cell_output.exists():
                with cache_path.open() as handle:
                    cached = json.load(handle)
                if cached.get("signature") == signature:
                    rows.extend(cached["rows"])
                    continue

            jobs.append(job)

    print(
        f"Using {len(rows) // 2} cached model-folds; scoring {len(jobs)} "
        f"with {workers} worker(s).",
        flush=True,
    )

    if jobs:
        with ProcessPoolExecutor(max_workers=workers, initializer=initialize_worker) as pool:
            futures = {pool.submit(score_prediction_table, job): job for job in jobs}

            for count, future in enumerate(as_completed(futures), 1):
                job = futures[future]
                try:
                    result = future.result()
                except Exception as exc:
                    raise RuntimeError(
                        f"Failed to score {job['fold']}/{job['method']}"
                    ) from exc

                cache_path = Path(job["cache_path"])
                temporary = cache_path.with_name(cache_path.name + ".tmp")
                temporary.write_text(
                    json.dumps({"signature": job["signature"], "rows": result}, indent=2)
                    + "\n"
                )
                temporary.replace(cache_path)
                rows.extend(result)

                if count == 1 or count % 5 == 0 or count == len(jobs):
                    print(
                        f"Scored {count}/{len(jobs)}: "
                        f"{job['fold']}/{job['method']}",
                        flush=True,
                    )

    return pd.DataFrame(rows)


# ── Validation and output tables ───────────────────────────────────────
def validate_shared_scores(results, original_metrics):
    """Compare the reconstructed shared scores with the original CSV."""
    rows = []
    shared = results[results["reference"] == "shared"]

    for result in shared.itertuples(index=False):
        original = original_metrics.loc[(result.heldout_drug, result.method)]
        if result.n_cells != int(original["n_cells"]):
            raise ValueError(f"Cell count mismatch: {result.heldout_drug}/{result.method}")

        for metric in ORIGINAL_METRICS:
            expected = float(original[metric])
            actual = float(getattr(result, metric))
            difference = actual - expected

            rows.append(
                {
                    "fold": result.fold,
                    "heldout_drug": result.heldout_drug,
                    "method": result.method,
                    "metric": metric,
                    "existing": expected,
                    "recomputed": actual,
                    "difference": difference,
                    "within_5e-4": abs(difference) <= SCORE_TOLERANCE,
                }
            )

    return pd.DataFrame(rows)


def population_std(values):
    """Standard deviation across drugs, matching the original scoreboard."""
    return values.std(ddof=0)


def write_result_tables(results, methods, folds, output_dir):
    """Write per-drug, aggregate, reference-gap, margin and per-cell tables."""
    expected = len(folds) * len(methods) * 2
    keys = ["fold", "method", "reference"]
    if len(results) != expected or results.duplicated(keys).any():
        raise ValueError("The scored results have missing or duplicate model/reference rows")

    results = results.sort_values(["method", "fold", "reference"]).reset_index(drop=True)
    results.to_csv(output_dir / "per_drug_metrics.csv", index=False)

    summary = results.groupby(["method", "reference"])[list(SUMMARY_METRICS)].agg(
        ["mean", population_std]
    )
    summary.columns = [
        f"{metric}_{'std' if statistic == 'population_std' else statistic}"
        for metric, statistic in summary.columns
    ]
    summary.reset_index().to_csv(output_dir / "summary_by_reference.csv", index=False)

    index = ["fold", "heldout_drug", "method"]
    shared = results[results["reference"] == "shared"].set_index(index)
    test = results[results["reference"] == "test_control"].set_index(index)
    if not shared.index.equals(test.index):
        raise ValueError("Training- and test-reference result rows are not paired")

    gaps = shared[list(SUMMARY_METRICS)].add_suffix("_shared").join(
        test[list(SUMMARY_METRICS)].add_suffix("_test")
    )
    for metric in SUMMARY_METRICS:
        gaps[f"{metric}_test_minus_shared"] = test[metric] - shared[metric]
    gaps.reset_index().to_csv(output_dir / "per_drug_reference_gaps.csv", index=False)

    margins = []
    if "eppt" in methods:
        for (fold_name, reference), group in results.groupby(["fold", "reference"]):
            models = group.set_index("method")
            eppt = models.loc["eppt"]

            for method in methods:
                if method == "eppt":
                    continue

                baseline = models.loc[method]
                row = {
                    "fold": fold_name,
                    "heldout_drug": eppt["heldout_drug"],
                    "reference": reference,
                    "baseline": method,
                }
                for metric in MARGIN_METRICS:
                    if metric in LOWER_IS_BETTER:
                        advantage = baseline[metric] - eppt[metric]
                    else:
                        advantage = eppt[metric] - baseline[metric]
                    row[f"{metric}_eppt_advantage"] = advantage
                margins.append(row)

    margin_columns = ["fold", "heldout_drug", "reference", "baseline"]
    margin_columns.extend(f"{metric}_eppt_advantage" for metric in MARGIN_METRICS)
    pd.DataFrame(margins, columns=margin_columns).to_csv(
        output_dir / "eppt_vs_baseline_margins.csv",
        index=False,
    )

    cell_files = [
        output_dir / "per_file_cells" / f"{fold['fold']}__{method}.parquet"
        for fold in folds
        for method in methods
    ]
    cells = pd.concat([pd.read_parquet(path) for path in cell_files], ignore_index=True)
    cells.to_parquet(output_dir / "per_cell_metrics.parquet", index=False)

    return len(cells)


def main():
    args = parse_args()
    lfc_floor, lfc_cap = resolve_lfc_params(args)
    prepare_output_dir(args.output_dir, args.resume)

    all_drugs = load_drug_split(args.split_json)
    folds = selected_folds(args.lodo_dir, all_drugs, args.drugs)
    original_metrics = load_original_metrics(args.original_metrics)

    adata = ad.read_h5ad(args.h5ad, backed="r")
    try:
        obs = load_observation_columns(adata)
        genes = np.asarray(adata.var_names, dtype=str)
        prepared, overlap = prepare_folds(
            folds,
            all_drugs,
            obs,
            args.gene_dir,
            args.methods,
            original_metrics,
        )
        overlap.to_csv(args.output_dir / "control_metadata_overlap.csv", index=False)

        print(
            f"Validated control splits and prediction tables for "
            f"{len(prepared)} folds and {len(args.methods)} methods.",
            flush=True,
        )
        means, lookup = pseudobulk_profiles(adata, obs, prepared)
    finally:
        adata.file.close()

    diagnostics = save_reference_targets(
        prepared,
        obs,
        genes,
        means,
        lookup,
        args.output_dir,
        lfc_floor=lfc_floor,
        lfc_cap=lfc_cap,
    )
    diagnostics.to_csv(args.output_dir / "reference_diagnostics.csv", index=False)
    print(f"Constructed {len(diagnostics)} drug/cell-type references.", flush=True)

    results = score_all_tables(
        prepared,
        args.methods,
        args.output_dir,
        args.workers,
        args.deg_lfc_thresh,
        args.resume,
    )
    validation = validate_shared_scores(results, original_metrics)
    validation.to_csv(args.output_dir / "shared_score_validation.csv", index=False)

    if not validation["within_5e-4"].all():
        failures = int((~validation["within_5e-4"]).sum())
        print(
            f"WARNING: {failures} shared scores differ from the original CSV "
            f"by more than {SCORE_TOLERANCE}; see shared_score_validation.csv.",
            flush=True,
        )

    n_cell_rows = write_result_tables(results, args.methods, prepared, args.output_dir)

    manifest = {
        "finished": datetime.now().isoformat(timespec="seconds"),
        "input_h5ad": str(args.h5ad.resolve()),
        "checkpoint_root": str(args.lodo_dir.resolve()),
        "gene_tables": str(args.gene_dir.resolve()),
        "original_metrics": str(args.original_metrics.resolve()),
        "methods": args.methods,
        "folds": prepared,
        "metric_reference_names": {
            "shared": "saved train-control target",
            "test_control": "test-only sample_batch control target",
        },
        "target_eps": LFC_EPS,
        "target_floor": lfc_floor,
        "target_cap": lfc_cap,
        "changed_threshold": CHANGED_THRESHOLD,
        "deg_lfc_threshold": args.deg_lfc_thresh,
        "averaging": (
            "Whole-gene and pooled changed metrics: mean over cells per drug, "
            "then equal mean over drugs. Tail Huber: mean over cells per cell "
            "type, then equal mean over cell types per drug."
        ),
        "undefined_global_correlations": (
            "The original comparator uses 0.0 when correlation is undefined; "
            "the no-change predictor therefore has placeholder zeros."
        ),
        "per_cell_identity": (
            "row_in_saved_table is positional; the source prediction and split "
            "tables do not contain unique cell IDs."
        ),
        "number_folds": len(prepared),
        "number_methods": len(args.methods),
        "number_reference_rows": len(results),
        "number_per_cell_rows": n_cell_rows,
        "shared_validation_max_abs_difference": float(validation["difference"].abs().max()),
        "shared_validation_failures_over_5e-4": int((~validation["within_5e-4"]).sum()),
        "shared_target_max_abs_difference": float(results["max_shared_target_difference"].max()),
        "control_independence": (
            "sample_batch groups are disjoint; inspect control_metadata_overlap.csv "
            "for overlap in broader sample_id and batch labels."
        ),
    }
    (args.output_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    print(
        f"Wrote {len(results)} paired-reference rows and {n_cell_rows:,} "
        f"per-cell rows to {args.output_dir}.",
        flush=True,
    )
    print(
        f"Maximum difference from original shared scores: "
        f"{manifest['shared_validation_max_abs_difference']:.8g}",
        flush=True,
    )


if __name__ == "__main__":
    main()
