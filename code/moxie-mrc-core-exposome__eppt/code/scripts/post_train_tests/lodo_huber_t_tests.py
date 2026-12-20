#!/usr/bin/env python3
"""Compare a reference method's per-cell Huber loss with other methods per LODO drug.

Pairs cells by row position within each heldout_drug and method, as produced by
compare_lodo_baselines.py. Available cell metadata must match between methods;
the input lacks unique cell IDs, so positional pairing cannot be verified fully.
Shapiro-Wilk tests the paired differences. If normality is rejected, the script
uses a two-sided Wilcoxon signed-rank test; otherwise it uses a two-sided paired
Student t-test. Holm correction covers all comparisons. Lower Huber is better.
Cells are assumed independent within each drug; shared biological structure can
violate that assumption. The signed-rank test assumes symmetric differences.

Example: python scripts/post_train_tests/lodo_huber_t_tests.py \\
    --input /path/to/lodo_per_sample_metrics.csv --output /path/to/results.csv \\
    --reference string_gnn
"""

import argparse
from itertools import combinations
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from scipy import stats


DEFAULT_DIR = Path("path/to/metrics_csvs")


def normality(values):
    """Return Shapiro-Wilk statistic, p-value and any interpretation warning."""
    if len(values) < 3:
        return np.nan, np.nan, "fewer than 3 values"
    if np.ptp(values) == 0:
        return np.nan, np.nan, "constant values; normality test undefined"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = stats.shapiro(values)
    notes = [str(w.message) for w in caught]
    if len(values) > 5000 and not notes:
        notes.append("Shapiro-Wilk p-value may be inaccurate for n > 5000")
    return result.statistic, result.pvalue, "; ".join(notes)


def holm(pvalues):
    """Holm family-wise adjustment over all finite p-values in the report."""
    p = np.asarray(pvalues, dtype=float)
    adjusted = np.full(p.shape, np.nan)
    indices = np.flatnonzero(np.isfinite(p))
    order = indices[np.argsort(p[indices])]
    if len(order):
        adjusted[order] = np.minimum(
            1.0, np.maximum.accumulate(p[order] * np.arange(len(order), 0, -1))
        )
    return adjusted


def analyse(data, alpha, reference="eppt"):
    required = {"method", "heldout_drug", "huber", "cell_line", "perturbation"}
    missing = required - set(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    if data[["method", "heldout_drug"]].isna().any().any():
        raise ValueError("method and heldout_drug must not be missing")
    data = data.copy()
    data["huber"] = pd.to_numeric(data["huber"], errors="raise")
    if reference not in set(data["method"]):
        raise ValueError(f"No method named {reference!r} in the input")
    methods = sorted(set(data["method"]) - {reference})
    if not methods:
        raise ValueError("No comparison methods in the input")

    rows = []
    for drug, fold in data.groupby("heldout_drug", sort=True):
        groups = {
            method: group.reset_index(drop=True)
            for method, group in fold.groupby("method", sort=False)
        }
        for method in methods:
            if reference not in groups or method not in groups:
                raise ValueError(
                    f"{drug}: missing {reference} or comparison method {method}"
                )
            eppt, comparison = groups[reference], groups[method]
            if len(eppt) != len(comparison):
                raise ValueError(
                    f"{drug}/{method}: unequal row counts; cannot pair cells"
                )
            for col in ("cell_line", "perturbation", "cell_true_response"):
                if col in data and not eppt[col].equals(comparison[col]):
                    raise ValueError(
                        f"{drug}/{method}: {col} row order differs; cannot pair cells"
                    )
            a_raw = eppt["huber"].to_numpy(dtype=float)
            b_raw = comparison["huber"].to_numpy(dtype=float)
            valid = np.isfinite(a_raw) & np.isfinite(b_raw)
            a, b = a_raw[valid], b_raw[valid]
            diff = a - b
            aw, ap, anote = normality(a)
            bw, bp, bnote = normality(b)
            dw, dp, dnote = normality(diff)
            notes = []
            test_name = "not performed"
            if len(diff) < 2:
                t, p = np.nan, np.nan
                notes.append("at least two complete pairs required")
            elif np.all(diff == 0):
                t, p = 0.0, 1.0
                test_name = "wilcoxon_signed_rank"
                notes.append("all paired differences are zero")
            elif not np.isfinite(dp) and len(diff) < 3:
                t, p = np.nan, np.nan
                notes.append("normality of paired differences could not be assessed")
            else:
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    if not np.isfinite(dp) or dp < alpha:
                        test_name = "wilcoxon_signed_rank"
                        result = stats.wilcoxon(
                            diff, alternative="two-sided", method="auto"
                        )
                        if not np.isfinite(dp):
                            notes.append("normality undefined for constant differences")
                    else:
                        test_name = "paired_student_t"
                        result = stats.ttest_rel(a, b, alternative="two-sided")
                t, p = result.statistic, result.pvalue
                notes.extend(str(w.message) for w in caught)
                if not np.isfinite(p):
                    notes.append("comparison test is undefined")
            rows.append(
                {
                    "heldout_drug": drug,
                    "comparison_method": method,
                    "n_pairs": len(diff),
                    "n_excluded_pairs": int((~valid).sum()),
                    f"mean_huber_{reference}": np.mean(a) if len(a) else np.nan,
                    "mean_huber_comparison": np.mean(b) if len(b) else np.nan,
                    f"mean_difference_{reference}_minus_comparison": (
                        np.mean(a) - np.mean(b) if len(a) and len(b) else np.nan
                    ),
                    f"shapiro_w_{reference}": aw,
                    f"shapiro_p_{reference}": ap,
                    f"shapiro_note_{reference}": anote,
                    "shapiro_w_comparison": bw,
                    "shapiro_p_comparison": bp,
                    "shapiro_note_comparison": bnote,
                    "shapiro_w_difference": dw,
                    "shapiro_p_difference": dp,
                    "shapiro_note_difference": dnote,
                    "test": test_name,
                    "test_statistic": t,
                    "p_value": p,
                    "test_note": "; ".join(notes),
                }
            )
    result = pd.DataFrame(rows)
    result["p_value_holm"] = holm(result["p_value"])
    result["significant_unadjusted"] = pd.array(
        [p < alpha if np.isfinite(p) else pd.NA for p in result["p_value"]],
        dtype="boolean",
    )
    result["significant_holm"] = pd.array(
        [p < alpha if np.isfinite(p) else pd.NA for p in result["p_value_holm"]],
        dtype="boolean",
    )
    result["alpha"] = alpha
    return result


def analyse_all_pairs(data, alpha):
    """Two-sided Wilcoxon comparisons for every method pair and drug."""
    required = {"method", "heldout_drug", "huber", "cell_line", "perturbation"}
    missing = required - set(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    if data[["method", "heldout_drug"]].isna().any().any():
        raise ValueError("method and heldout_drug must not be missing")
    data = data.copy()
    data["huber"] = pd.to_numeric(data["huber"], errors="raise")
    methods = sorted(data["method"].unique())
    if len(methods) < 2:
        raise ValueError("At least two methods are required")
    rows = []
    for drug, fold in data.groupby("heldout_drug", sort=True):
        groups = {
            name: group.reset_index(drop=True)
            for name, group in fold.groupby("method", sort=False)
        }
        if set(groups) != set(methods):
            raise ValueError(
                f"{drug}: missing methods {sorted(set(methods) - set(groups))}"
            )
        for method_a, method_b in combinations(methods, 2):
            a, b = groups[method_a], groups[method_b]
            if len(a) != len(b):
                raise ValueError(f"{drug}/{method_a}/{method_b}: unequal row counts")
            for col in ("cell_line", "perturbation", "cell_true_response"):
                if col in data and not a[col].equals(b[col]):
                    raise ValueError(
                        f"{drug}/{method_a}/{method_b}: {col} row order differs"
                    )
            av, bv = a["huber"].to_numpy(dtype=float), b["huber"].to_numpy(dtype=float)
            valid = np.isfinite(av) & np.isfinite(bv)
            av, bv = av[valid], bv[valid]
            diff = av - bv
            note = ""
            if len(diff) < 2:
                statistic, pvalue = np.nan, np.nan
                note = "at least two complete pairs required"
            elif np.all(diff == 0):
                statistic, pvalue = 0.0, 1.0
                note = "all paired differences are zero"
            else:
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    result = stats.wilcoxon(
                        diff, alternative="two-sided", method="auto"
                    )
                statistic, pvalue = result.statistic, result.pvalue
                note = "; ".join(str(w.message) for w in caught)
            rows.append(
                {
                    "heldout_drug": drug,
                    "method_a": method_a,
                    "method_b": method_b,
                    "n_pairs": len(diff),
                    "n_excluded_pairs": int((~valid).sum()),
                    "mean_huber_a": np.mean(av) if len(av) else np.nan,
                    "mean_huber_b": np.mean(bv) if len(bv) else np.nan,
                    "mean_difference_a_minus_b": np.mean(diff) if len(diff) else np.nan,
                    "test": "wilcoxon_signed_rank",
                    "test_statistic": statistic,
                    "p_value": pvalue,
                    "test_note": note,
                }
            )
    result = pd.DataFrame(rows)
    result["p_value_holm"] = holm(result["p_value"])
    result["significant_holm"] = pd.array(
        [p < alpha if np.isfinite(p) else pd.NA for p in result["p_value_holm"]],
        dtype="boolean",
    )
    result["alpha"] = alpha
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", type=Path, default=DEFAULT_DIR / "lodo_per_sample_metrics.csv"
    )
    parser.add_argument(
        "--output", type=Path, default=DEFAULT_DIR / "lodo_huber_t_test_results.csv"
    )
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument(
        "--reference", default="eppt", help="Reference method (default: eppt)"
    )
    parser.add_argument(
        "--all-pairs",
        action="store_true",
        help="Use Wilcoxon for every pair of methods",
    )
    args = parser.parse_args()
    if not 0 < args.alpha < 1:
        parser.error("--alpha must be between 0 and 1")
    data = pd.read_csv(args.input)
    result = (
        analyse_all_pairs(data, args.alpha)
        if args.all_pairs
        else analyse(data, args.alpha, args.reference)
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.output, index=False)
    print(
        f"Wrote {len(result)} comparisons for {result.heldout_drug.nunique()} drugs to {args.output}"
    )


if __name__ == "__main__":
    main()
