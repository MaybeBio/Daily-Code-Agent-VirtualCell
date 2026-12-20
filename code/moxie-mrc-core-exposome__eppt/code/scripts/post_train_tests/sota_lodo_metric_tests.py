#!/usr/bin/env python3
"""Paired drug-fold statistical tests for the SOTA LODO comparison.

Follows the exact statistical protocol of ``scripts/post_train_tests/lodo_huber_t_tests.py``
and ``scripts/changed_metrics/lodo_tail_metric_significance.py``, applied to the
macro per-drug metrics (``huber``, ``spearman``, ``pearson``) produced by
``compare_lodo_sota_models.py`` + ``helpers/add_sota_controls.py``.

For each scope (``all_drugs``, ``sciplex3``, ``dspin``) and metric:
  - Pairs methods on identical ``(dataset, heldout_drug)`` folds.
  - Reports ``mean ± sd`` (sample SD, ``ddof=1``) across the drug fold results.
  - Runs Shapiro-Wilk on the paired fold differences (``ref - comp``).
  - Selects a two-sided paired Student t-test when normality is not rejected
    (``p >= alpha``); otherwise selects a two-sided Wilcoxon signed-rank test.
  - Applies Holm family-wise adjustment within each ``(scope, metric)`` family
    (``p_value_holm``) and also records within-scope adjustment across all
    three metrics (``p_value_holm_within_scope``).

Constant zero predictions (``no_change``) have undefined Pearson and Spearman
correlations and are reported as ``not performed`` for correlation metrics.

Example::

    .venv/bin/python scripts/post_train_tests/sota_lodo_metric_tests.py
    .venv/bin/python scripts/post_train_tests/sota_lodo_metric_tests.py --all-pairs
"""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SOTA_DIR = (
    ROOT / "model_output/baseline_comparison/lodo_sota_comparison"
)
DEFAULT_INPUT = DEFAULT_SOTA_DIR / "sota_lodo_per_drug_with_controls.csv"
DEFAULT_OUTPUT = DEFAULT_SOTA_DIR / "sota_lodo_metric_test_results.csv"
DEFAULT_MACRO_OUTPUT = DEFAULT_SOTA_DIR / "sota_lodo_macro_mean_sd.csv"

METRICS = ("huber", "spearman", "pearson")
LOWER_IS_BETTER = {"huber"}
METHOD_ORDER = (
    "eppt",
    "scbalflow",
    "chemcpa",
    "context_mean",
    "no_change",
)
CORR_UNDEFINED_METHODS = {"no_change"}


def normality(values: np.ndarray):
    """Return Shapiro-Wilk statistic, p-value and any interpretation warning."""
    if len(values) < 3:
        return np.nan, np.nan, "fewer than 3 values"
    if np.ptp(values) == 0:
        return np.nan, np.nan, "constant values; normality test undefined"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = stats.shapiro(values)
    notes = [str(w.message) for w in caught]
    return float(result.statistic), float(result.pvalue), "; ".join(notes)


def holm(pvalues) -> np.ndarray:
    """Holm family-wise adjustment over all finite p-values."""
    p = np.asarray(pvalues, dtype=float)
    adjusted = np.full(p.shape, np.nan)
    indices = np.flatnonzero(np.isfinite(p))
    order = indices[np.argsort(p[indices])]
    if len(order):
        adjusted[order] = np.minimum(
            1.0, np.maximum.accumulate(p[order] * np.arange(len(order), 0, -1))
        )
    return adjusted


def _sample_sd(values: np.ndarray) -> float:
    if len(values) > 1:
        return float(np.std(values, ddof=1))
    if len(values) == 1:
        return 0.0
    return float("nan")


def _fmt_mean_sd(mean_v: float, sd_v: float) -> str:
    if not np.isfinite(mean_v):
        return "NaN"
    if not np.isfinite(sd_v):
        return f"{mean_v:.4f}"
    return f"{mean_v:.4f} ± {sd_v:.4f}"


def _ordered_methods(methods) -> list[str]:
    present = set(methods)
    ordered = [m for m in METHOD_ORDER if m in present]
    ordered.extend(sorted(present - set(ordered)))
    return ordered


def build_macro_mean_sd(df: pd.DataFrame) -> pd.DataFrame:
    """Summarize each (scope, method) as mean and sample SD across drug folds."""
    scopes = [("all_drugs", df)]
    for ds in ("sciplex3", "dspin"):
        sub = df[df["dataset"] == ds]
        if not sub.empty:
            scopes.append((ds, sub))

    rows = []
    for scope_name, scope_df in scopes:
        n_total_drugs = scope_df[["dataset", "heldout_drug"]].drop_duplicates().shape[0]
        for method in _ordered_methods(scope_df["method"].unique()):
            m_df = scope_df[scope_df["method"] == method]
            if m_df.empty:
                continue
            # Keep all_drugs strictly to methods present across both datasets
            if scope_name == "all_drugs" and len(m_df) < n_total_drugs:
                continue
            entry = {
                "scope": scope_name,
                "method": method,
                "n_drugs": int(len(m_df)),
            }
            for metric in METRICS:
                if metric in ("spearman", "pearson") and method in CORR_UNDEFINED_METHODS:
                    entry[f"{metric}_mean"] = np.nan
                    entry[f"{metric}_sd"] = np.nan
                    entry[f"{metric}_mean_sd"] = "undefined"
                    continue
                vals = pd.to_numeric(m_df[metric], errors="coerce").dropna().to_numpy(dtype=float)
                mean_v = float(np.mean(vals)) if len(vals) else np.nan
                sd_v = _sample_sd(vals)
                entry[f"{metric}_mean"] = mean_v
                entry[f"{metric}_sd"] = sd_v
                entry[f"{metric}_mean_sd"] = _fmt_mean_sd(mean_v, sd_v)
            rows.append(entry)
    return pd.DataFrame(rows)


def _compare_pair(
    scope_name: str,
    metric: str,
    method_a: str,
    method_b: str,
    paired_df: pd.DataFrame,
    alpha: float,
    force_wilcoxon: bool = False,
) -> dict:
    a_raw = pd.to_numeric(paired_df[method_a], errors="coerce").to_numpy(dtype=float)
    b_raw = pd.to_numeric(paired_df[method_b], errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(a_raw) & np.isfinite(b_raw)
    a, b = a_raw[valid], b_raw[valid]
    diff = a - b

    mean_a = float(np.mean(a)) if len(a) else np.nan
    sd_a = _sample_sd(a)
    mean_b = float(np.mean(b)) if len(b) else np.nan
    sd_b = _sample_sd(b)
    mean_diff = float(np.mean(diff)) if len(diff) else np.nan
    sd_diff = _sample_sd(diff)
    median_diff = float(np.median(diff)) if len(diff) else np.nan

    if metric in LOWER_IS_BETTER:
        wins_a = int(np.sum(diff < 0))
    else:
        wins_a = int(np.sum(diff > 0))

    if metric in ("spearman", "pearson") and (
        method_a in CORR_UNDEFINED_METHODS or method_b in CORR_UNDEFINED_METHODS
    ):
        return {
            "scope": scope_name,
            "metric": metric,
            "reference_method": method_a,
            "comparison_method": method_b,
            "n_pairs": int(len(diff)),
            "n_excluded_pairs": int((~valid).sum()),
            "wins_reference": np.nan,
            "mean_reference": mean_a if method_a not in CORR_UNDEFINED_METHODS else np.nan,
            "sd_reference": sd_a if method_a not in CORR_UNDEFINED_METHODS else np.nan,
            "mean_sd_reference": (
                _fmt_mean_sd(mean_a, sd_a)
                if method_a not in CORR_UNDEFINED_METHODS
                else "undefined"
            ),
            "mean_comparison": mean_b if method_b not in CORR_UNDEFINED_METHODS else np.nan,
            "sd_comparison": sd_b if method_b not in CORR_UNDEFINED_METHODS else np.nan,
            "mean_sd_comparison": (
                _fmt_mean_sd(mean_b, sd_b)
                if method_b not in CORR_UNDEFINED_METHODS
                else "undefined"
            ),
            "mean_difference_ref_minus_comp": np.nan,
            "sd_difference": np.nan,
            "median_difference": np.nan,
            "shapiro_w_reference": np.nan,
            "shapiro_p_reference": np.nan,
            "shapiro_w_comparison": np.nan,
            "shapiro_p_comparison": np.nan,
            "shapiro_w_difference": np.nan,
            "shapiro_p_difference": np.nan,
            "shapiro_note_difference": "",
            "test": "not performed",
            "test_statistic": np.nan,
            "p_value": np.nan,
            "test_note": "constant zero prediction; correlation undefined",
        }

    aw, ap, _ = normality(a)
    bw, bp, _ = normality(b)
    dw, dp, dnote = normality(diff)

    notes = []
    test_name = "not performed"
    if len(diff) < 2:
        stat, pval = np.nan, np.nan
        notes.append("at least two complete pairs required")
    elif np.all(diff == 0):
        stat, pval = 0.0, 1.0
        test_name = "wilcoxon_signed_rank"
        notes.append("all paired differences are zero")
    elif not force_wilcoxon and not np.isfinite(dp) and len(diff) < 3:
        stat, pval = np.nan, np.nan
        notes.append("normality of paired differences could not be assessed")
    else:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            if force_wilcoxon or not np.isfinite(dp) or dp < alpha:
                test_name = "wilcoxon_signed_rank"
                res = stats.wilcoxon(diff, alternative="two-sided", method="auto")
                if not force_wilcoxon and not np.isfinite(dp):
                    notes.append("normality undefined for constant differences")
            else:
                test_name = "paired_student_t"
                res = stats.ttest_rel(a, b, alternative="two-sided")
        stat, pval = float(res.statistic), float(res.pvalue)
        notes.extend(str(w.message) for w in caught)
        if not np.isfinite(pval):
            notes.append("comparison test is undefined")

    return {
        "scope": scope_name,
        "metric": metric,
        "reference_method": method_a,
        "comparison_method": method_b,
        "n_pairs": int(len(diff)),
        "n_excluded_pairs": int((~valid).sum()),
        "wins_reference": wins_a,
        "mean_reference": mean_a,
        "sd_reference": sd_a,
        "mean_sd_reference": _fmt_mean_sd(mean_a, sd_a),
        "mean_comparison": mean_b,
        "sd_comparison": sd_b,
        "mean_sd_comparison": _fmt_mean_sd(mean_b, sd_b),
        "mean_difference_ref_minus_comp": mean_diff,
        "sd_difference": sd_diff,
        "median_difference": median_diff,
        "shapiro_w_reference": aw,
        "shapiro_p_reference": ap,
        "shapiro_w_comparison": bw,
        "shapiro_p_comparison": bp,
        "shapiro_w_difference": dw,
        "shapiro_p_difference": dp,
        "shapiro_note_difference": dnote,
        "test": test_name,
        "test_statistic": stat,
        "p_value": pval,
        "test_note": "; ".join(notes),
    }


def analyse(
    data: pd.DataFrame,
    alpha: float = 0.05,
    reference: str = "eppt",
    all_pairs: bool = False,
    force_wilcoxon: bool = False,
) -> pd.DataFrame:
    required = {"dataset", "heldout_drug", "method", *METRICS}
    missing = required - set(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    if data[["dataset", "heldout_drug", "method"]].isna().any().any():
        raise ValueError("dataset, heldout_drug, and method must not be missing")

    df = data.copy()
    for m in METRICS:
        df[m] = pd.to_numeric(df[m], errors="raise")

    scopes = [("all_drugs", df)]
    for ds in ("sciplex3", "dspin"):
        sub = df[df["dataset"] == ds]
        if not sub.empty:
            scopes.append((ds, sub))

    rows = []
    for scope_name, scope_df in scopes:
        n_total_drugs = scope_df[["dataset", "heldout_drug"]].drop_duplicates().shape[0]
        methods = _ordered_methods(scope_df["method"].unique())
        # In all_drugs, restrict to methods evaluated on every fold across both datasets
        if scope_name == "all_drugs":
            counts = scope_df.groupby("method").size()
            methods = [m for m in methods if counts.get(m, 0) == n_total_drugs]
        if not all_pairs and reference not in methods:
            raise ValueError(f"Reference method {reference!r} missing from scope {scope_name}")

        pairs = (
            list(combinations(methods, 2))
            if all_pairs
            else [(reference, m) for m in methods if m != reference]
        )

        for metric in METRICS:
            piv = scope_df.pivot(
                index=["dataset", "heldout_drug"], columns="method", values=metric
            )
            for method_a, method_b in pairs:
                sub_pair = piv[[method_a, method_b]].dropna(how="all")
                rows.append(
                    _compare_pair(
                        scope_name=scope_name,
                        metric=metric,
                        method_a=method_a,
                        method_b=method_b,
                        paired_df=sub_pair,
                        alpha=alpha,
                        force_wilcoxon=force_wilcoxon,
                    )
                )

    result = pd.DataFrame(rows)

    # Holm adjustment within each (scope, metric) family (primary) and within scope
    result["p_value_holm"] = np.nan
    for (_, _), idx in result.groupby(["scope", "metric"]).groups.items():
        result.loc[idx, "p_value_holm"] = holm(result.loc[idx, "p_value"])

    result["p_value_holm_within_scope"] = np.nan
    for _, idx in result.groupby("scope").groups.items():
        result.loc[idx, "p_value_holm_within_scope"] = holm(result.loc[idx, "p_value"])

    for col, sig_col in (
        ("p_value", "significant_unadjusted"),
        ("p_value_holm", "significant_holm"),
        ("p_value_holm_within_scope", "significant_holm_within_scope"),
    ):
        result[sig_col] = pd.array(
            [p < alpha if np.isfinite(p) else pd.NA for p in result[col]],
            dtype="boolean",
        )
    result["alpha"] = alpha
    return result


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--macro-output", type=Path, default=DEFAULT_MACRO_OUTPUT)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--reference", default="eppt")
    parser.add_argument(
        "--all-pairs",
        action="store_true",
        help="Test every pair of methods instead of reference vs each other method",
    )
    parser.add_argument(
        "--force-wilcoxon",
        action="store_true",
        help="Always use Wilcoxon signed-rank instead of Shapiro-Wilk gated t/Wilcoxon",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    if not 0 < args.alpha < 1:
        raise SystemExit("--alpha must be between 0 and 1")

    df = pd.read_csv(args.input)
    macro_df = build_macro_mean_sd(df)
    res_df = analyse(
        df,
        alpha=args.alpha,
        reference=args.reference,
        all_pairs=args.all_pairs,
        force_wilcoxon=args.force_wilcoxon,
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.macro_output.parent.mkdir(parents=True, exist_ok=True)
    macro_df.to_csv(args.macro_output, index=False, encoding="utf-8-sig")
    res_df.to_csv(args.output, index=False, encoding="utf-8-sig")

    print("\n=== MACRO MEAN ± SAMPLE SD (across held-out drug folds) ===")
    print(
        macro_df[
            ["scope", "method", "n_drugs", "huber_mean_sd", "spearman_mean_sd", "pearson_mean_sd"]
        ].to_string(index=False)
    )

    print("\n=== PAIRED DRUG-FOLD SIGNIFICANCE TESTS ===")
    display_cols = [
        "scope",
        "metric",
        "reference_method",
        "comparison_method",
        "n_pairs",
        "wins_reference",
        "mean_sd_reference",
        "mean_sd_comparison",
        "test",
        "p_value",
        "p_value_holm",
        "significant_holm",
    ]
    print(res_df[display_cols].to_string(index=False))
    print(f"\nWrote macro summary to {args.macro_output}")
    print(f"Wrote {len(res_df)} test rows to {args.output}")


if __name__ == "__main__":
    main()
