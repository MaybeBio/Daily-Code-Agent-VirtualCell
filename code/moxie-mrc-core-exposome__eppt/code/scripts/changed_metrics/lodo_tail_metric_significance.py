#!/usr/bin/env python3
"""Compare LODO models using paired per-drug changed-gene metrics.

The two summary CSVs have one row per method and do not contain the paired
drug observations required by these tests. Reconstruct them from the same
per-cell gene-level prediction tables and the existing metric implementations.
Within each drug, average cells within each drug/cell-line group, then give
each available group equal weight, matching the input summaries. For a given
comparison, only groups with defined values for both methods are paired.

Shapiro-Wilk is applied to each set of paired drug differences. A two-sided
paired t-test is used when normality is not rejected; otherwise a two-sided
Wilcoxon signed-rank test is used. Wilcoxon assumes symmetric differences.
Holm adjustment is reported both across all performed tests and within each
metric. The global adjustment is the default significance decision.

AUPRC is average precision of |predicted LFC|. Its positive/negative-tail
variants stratify by the true effect and do not assess predicted direction.
Constant predictions have undefined correlations and are reported as such.

Examples:
    python scripts/post_train_tests/lodo_tail_metric_significance.py --resume
    python scripts/post_train_tests/lodo_tail_metric_significance.py \\
        --group-metrics /path/to/per_group_metrics.csv --output-dir /path/to/output
"""

import os

# Avoid multiplying BLAS threads by the number of worker processes.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from itertools import combinations
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path(__file__).resolve().parents[2]
METRIC_DIR = ROOT / "scripts" / "changed_metrics"
HUBER_SOURCE = METRIC_DIR / "changed_metrics_by_tail.py"
AUPRC_SOURCE = METRIC_DIR / "changed_auprc_by_tail.py"
DEFAULT_LODO_DIR = Path("path/to/lodo")
DEFAULT_OUTPUT_DIR = ROOT / "model_output" / "lodo_significance" / "sciplex3"

METRICS = (
    "changed_huber",
    "changed_huber_down",
    "changed_huber_up",
    "changed_auprc",
    "changed_auprc_down",
    "changed_auprc_up",
    "changed_pearson",
    "changed_pearson_down",
    "changed_pearson_up",
    "changed_spearman",
    "changed_spearman_down",
    "changed_spearman_up",
)
HUBER_METRICS = tuple(m for m in METRICS if "auprc" not in m)
AUPRC_METRICS = tuple(m for m in METRICS if "auprc" in m)


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def initialise_worker():
    global tail_metrics, tail_auprc
    import pyarrow as pa

    pa.set_cpu_count(2)
    pa.set_io_thread_count(2)
    tail_metrics = load_module(HUBER_SOURCE, "changed_metrics_by_tail")
    tail_auprc = load_module(AUPRC_SOURCE, "changed_auprc_by_tail")


def source_signature():
    digest = hashlib.sha256()
    for path in (Path(__file__).resolve(), HUBER_SOURCE, AUPRC_SOURCE):
        digest.update(path.read_bytes())
    return digest.hexdigest()


def file_signature(path, thresh, negatives, code_signature):
    stat = path.stat()
    payload = "\n".join(
        (
            str(path.resolve()),
            str(stat.st_size),
            str(stat.st_mtime_ns),
            str(thresh),
            negatives,
            code_signature,
        )
    )
    return hashlib.sha256(payload.encode()).hexdigest()


def nanmean(values):
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values)
    return float(values[finite].mean()) if finite.any() else np.nan


def compute_groups(path, thresh, negatives):
    """Reproduce the source calculations, retaining group-level observations."""
    fold, method = path.stem.split("__", 1)
    frame = pd.read_parquet(path)
    required = {"method", "perturbation", "cell_line"}
    rows = []

    if not required.issubset(frame.columns):
        raise ValueError(
            f"{path}: missing columns {sorted(required - set(frame.columns))}"
        )
    if frame[list(required)].isna().any().any():
        raise ValueError(f"{path}: missing method, perturbation or cell line")
    if set(frame["method"].astype(str)) != {method}:
        raise ValueError(f"{path}: method column does not match the file name")

    true_cols = [col for col in frame if col.startswith("true_LFC_")]
    pred_cols = [col for col in frame if col.startswith("pred_LFC_")]
    genes = [col[len("true_LFC_") :] for col in true_cols]

    if not genes or genes != [col[len("pred_LFC_") :] for col in pred_cols]:
        raise ValueError(f"{path}: true and predicted gene columns do not match")
    gene_hash = hashlib.sha256("\0".join(genes).encode()).hexdigest()

    keys = np.asarray(
        frame["perturbation"].astype(str) + "__" + frame["cell_line"].astype(str),
        dtype=object,
    )
    true = frame[true_cols].to_numpy(dtype=np.float32)
    pred = frame[pred_cols].to_numpy(dtype=np.float32)
    del frame

    computed = tail_metrics.cell_tail_metrics(true, pred, keys, thresh=thresh)
    computed.update(
        tail_auprc.cell_tail_auprc(true, pred, keys, thresh=thresh, negatives=negatives)
    )

    for group in pd.unique(keys):
        idx = np.flatnonzero(keys == group)
        target_hash = hashlib.sha256(
            np.ascontiguousarray(true[idx[0]]).tobytes()
        ).hexdigest()
        row = {
            "fold": fold,
            "method": method,
            "group": group,
            "n_cells": len(idx),
            "gene_hash": gene_hash,
            "target_hash": target_hash,
        }
        for metric in METRICS:
            row[metric] = nanmean(computed[metric][idx])
        rows.append(row)
    return rows


def compute_all(files, output_dir, thresh, negatives, workers, resume):
    cache_dir = output_dir / "per_file_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    code_signature = source_signature()
    by_file = {}
    pending = []

    for path in files:
        signature = file_signature(path, thresh, negatives, code_signature)
        cache = cache_dir / f"{signature}.csv"
        if resume and cache.is_file():
            by_file[path] = pd.read_csv(cache)
        else:
            pending.append((path, cache))
    print(
        f"Using {len(by_file)} cached files; computing {len(pending)} files "
        f"with {workers} worker(s).",
        flush=True,
    )

    if pending:
        with ProcessPoolExecutor(
            max_workers=workers, initializer=initialise_worker
        ) as pool:
            futures = {
                pool.submit(compute_groups, p, thresh, negatives): (p, cache)
                for p, cache in pending
            }
            for count, future in enumerate(as_completed(futures), 1):
                path, cache = futures[future]
                try:
                    frame = pd.DataFrame(future.result())
                except Exception as exc:
                    raise RuntimeError(f"Failed to compute metrics for {path}") from exc
                temporary = cache.with_suffix(".tmp")
                frame.to_csv(temporary, index=False)
                temporary.replace(cache)
                by_file[path] = frame
                if count == 1 or count % 5 == 0 or count == len(pending):
                    print(
                        f"Computed {count}/{len(pending)} files: {path.name}",
                        flush=True,
                    )

    return pd.concat([by_file[path] for path in files], ignore_index=True)


def validate_groups(groups, methods):
    required = {
        "fold",
        "method",
        "group",
        "n_cells",
        "gene_hash",
        "target_hash",
        *METRICS,
    }
    missing = required - set(groups.columns)
    if missing:
        raise ValueError(f"Group metrics are missing columns: {sorted(missing)}")
    if groups.duplicated(["fold", "method", "group"]).any():
        raise ValueError("Duplicate fold/method/group observations")
    if set(groups["method"]) != set(methods):
        raise ValueError(
            "Methods in the group metrics do not match the supplied summaries"
        )
    for (fold, group), item in groups.groupby(["fold", "group"], sort=False):
        if set(item["method"]) != set(methods):
            raise ValueError(f"{fold}/{group}: group is missing one or more methods")
        for column in ("n_cells", "gene_hash", "target_hash"):
            if item[column].nunique(dropna=False) != 1:
                raise ValueError(
                    f"{fold}/{group}: methods have different {column} values"
                )


def per_drug_metrics(groups):
    per_drug = (
        groups.groupby(["fold", "method"], sort=True)[list(METRICS)]
        .mean()
        .reset_index()
    )
    counts = (
        groups.groupby(["fold", "method"], sort=True)
        .agg(n_groups=("group", "size"), n_cells=("n_cells", "sum"))
        .reset_index()
    )
    return counts.merge(per_drug, on=["fold", "method"], validate="one_to_one")


def check_summaries(per_drug, tail_summary, auprc_summary, tolerance):
    """Check reconstructed means and population SDs against both input CSVs."""
    rows = []
    for original, metrics, name in (
        (tail_summary, HUBER_METRICS, "tail"),
        (auprc_summary, AUPRC_METRICS, "auprc"),
    ):
        original = original.set_index("method")
        for method, data in per_drug.groupby("method", sort=False):
            for metric in metrics:
                for suffix, actual in (
                    ("", data[metric].mean()),
                    ("_std", data[metric].std(ddof=0)),
                ):
                    column = metric + suffix
                    expected = float(original.loc[method, column])
                    both_nan = np.isnan(expected) and np.isnan(actual)
                    matches = both_nan or bool(
                        np.isclose(
                            actual,
                            expected,
                            atol=tolerance,
                            rtol=tolerance,
                            equal_nan=False,
                        )
                    )
                    rows.append(
                        {
                            "source": name,
                            "method": method,
                            "column": column,
                            "supplied": expected,
                            "reconstructed": actual,
                            "difference": actual - expected,
                            "matches": matches,
                        }
                    )
    return pd.DataFrame(rows)


def holm(values):
    values = np.asarray(values, dtype=float)
    adjusted = np.full(values.shape, np.nan)
    finite = np.flatnonzero(np.isfinite(values))
    order = finite[np.argsort(values[finite])]
    if len(order):
        adjusted[order] = np.minimum(
            1.0, np.maximum.accumulate(values[order] * np.arange(len(order), 0, -1))
        )
    return adjusted


def paired_test(a, b, alpha):
    differences = a - b
    result = {
        "test": "not_performed",
        "test_statistic": np.nan,
        "p_value": np.nan,
        "shapiro_w": np.nan,
        "shapiro_p": np.nan,
        "note": "",
    }
    if len(differences) < 2:
        result["note"] = "fewer than two drugs with defined paired values"
        return result
    if np.all(differences == 0):
        result.update(
            test="identical_values",
            test_statistic=0.0,
            p_value=1.0,
            note="all paired differences are zero",
        )
        return result

    if len(differences) >= 3 and np.ptp(differences) > 0:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            normality = stats.shapiro(differences)
        result["shapiro_w"] = normality.statistic
        result["shapiro_p"] = normality.pvalue
        result["note"] = "; ".join(str(w.message) for w in caught)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if np.isfinite(result["shapiro_p"]) and result["shapiro_p"] >= alpha:
            test = stats.ttest_rel(a, b, alternative="two-sided")
            result["test"] = "paired_student_t"
        else:
            test = stats.wilcoxon(differences, alternative="two-sided", method="auto")
            result["test"] = "wilcoxon_signed_rank"
            if not np.isfinite(result["shapiro_p"]):
                result["note"] = "normality could not be assessed; Wilcoxon used"

    result["test_statistic"], result["p_value"] = test.statistic, test.pvalue
    notes = [result["note"], *(str(w.message) for w in caught)]
    result["note"] = "; ".join(note for note in notes if note)
    return result


def compare_all(groups, methods, alpha):
    n_drugs = groups["fold"].nunique()
    rows = []
    for metric in METRICS:
        table = groups.pivot(index=["fold", "group"], columns="method", values=metric)
        for method_a, method_b in combinations(methods, 2):
            matched = (
                table[[method_a, method_b]].replace([np.inf, -np.inf], np.nan).dropna()
            )
            # Common groups only, then equal group weight within each held-out drug.
            drug = matched.groupby(level="fold").mean()
            a = drug[method_a].to_numpy(dtype=float)
            b = drug[method_b].to_numpy(dtype=float)
            difference = a - b
            group_counts = matched.groupby(level="fold").size()
            row = {
                "metric": metric,
                "method_a": method_a,
                "method_b": method_b,
                "n_total_drugs": n_drugs,
                "n_pairs": len(a),
                "n_excluded_drugs": n_drugs - len(a),
                "n_matched_groups": len(matched),
                "min_groups_per_paired_drug": int(group_counts.min())
                if len(group_counts)
                else 0,
                "mean_a": nanmean(a),
                "mean_b": nanmean(b),
                "mean_difference_a_minus_b": nanmean(difference),
                "median_difference_a_minus_b": float(np.median(difference))
                if len(a)
                else np.nan,
            }
            row.update(paired_test(a, b, alpha))
            rows.append(row)

    out = pd.DataFrame(rows)
    out["p_holm_all_tests"] = holm(out["p_value"])
    out["p_holm_within_metric"] = np.nan
    for _, index in out.groupby("metric", sort=False).groups.items():
        out.loc[index, "p_holm_within_metric"] = holm(out.loc[index, "p_value"])

    for column, adjusted in (
        ("significant_holm_all", "p_holm_all_tests"),
        ("significant_holm_within_metric", "p_holm_within_metric"),
    ):
        out[column] = pd.array(
            [p < alpha if np.isfinite(p) else pd.NA for p in out[adjusted]],
            dtype="boolean",
        )
    out["alpha"] = alpha
    return out


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--gene-dir", type=Path, default=DEFAULT_LODO_DIR / "per_cell_gene_lfc"
    )
    parser.add_argument(
        "--tail-summary",
        type=Path,
        default=DEFAULT_LODO_DIR / "metrics_csvs" / "changed_tail_metrics.csv",
    )
    parser.add_argument(
        "--auprc-summary",
        type=Path,
        default=DEFAULT_LODO_DIR / "metrics_csvs" / "changed_auprc_tail_metrics.csv",
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--group-metrics",
        type=Path,
        help="Reuse a previously generated per_group_metrics.csv",
    )
    parser.add_argument("--thresh", type=float, default=1.0)
    parser.add_argument(
        "--negatives", choices=("unchanged", "all"), default="unchanged"
    )
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument(
        "--resume", action="store_true", help="Reuse matching per-file cache entries"
    )
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument(
        "--summary-tolerance",
        type=float,
        default=1e-6,
        help="Absolute and relative tolerance for checking summary values",
    )
    args = parser.parse_args()
    if (
        not 0 < args.alpha < 1
        or args.thresh < 0
        or args.workers < 1
        or args.summary_tolerance < 0
    ):
        parser.error(
            "alpha must be between 0 and 1; threshold and tolerance nonnegative; workers >= 1"
        )
    tail_summary = pd.read_csv(args.tail_summary)
    auprc_summary = pd.read_csv(args.auprc_summary)
    if (
        tail_summary["method"].duplicated().any()
        or auprc_summary["method"].duplicated().any()
    ):
        raise ValueError("Each summary must contain exactly one row per method")
    methods = tail_summary["method"].tolist()
    if len(methods) < 2 or set(methods) != set(auprc_summary["method"]):
        raise ValueError("The two summaries must contain the same methods")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.group_metrics:
        groups = pd.read_csv(args.group_metrics)
    else:
        files = sorted(args.gene_dir.glob("*.parquet"))
        if not files:
            raise ValueError(f"No parquet files found in {args.gene_dir}")
        groups = compute_all(
            files,
            args.output_dir,
            args.thresh,
            args.negatives,
            args.workers,
            args.resume,
        )
    validate_groups(groups, methods)
    per_drug = per_drug_metrics(groups)
    groups.to_csv(args.output_dir / "per_group_metrics.csv", index=False)
    per_drug.to_csv(args.output_dir / "per_drug_metrics.csv", index=False)
    check = check_summaries(
        per_drug, tail_summary, auprc_summary, args.summary_tolerance
    )
    check.to_csv(args.output_dir / "summary_verification.csv", index=False)
    if not check["matches"].all():
        failures = check.loc[
            ~check["matches"],
            ["source", "method", "column", "supplied", "reconstructed"],
        ]
        raise ValueError(
            "Reconstructed values do not match the supplied summaries; "
            "no significance tests were run.\n" + failures.to_string(index=False)
        )
    result = compare_all(groups, methods, args.alpha)
    output = args.output_dir / "pairwise_significance.csv"
    result.to_csv(output, index=False)
    print(
        f"Summary values matched. Wrote {len(result)} comparisons across "
        f"{groups['fold'].nunique()} drugs to {output}.",
        flush=True,
    )
    print(
        f"Performed {result['p_value'].notna().sum()} tests; "
        f"{result['significant_holm_all'].sum()} significant after global Holm adjustment.",
        flush=True,
    )


if __name__ == "__main__":
    main()
