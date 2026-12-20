#!/usr/bin/env python3
"""Paired head-to-head statistical comparison of EPPT vs CellGemma across all 3 D-SPIN metric suites.

Strictly isolated analysis script for the CellGemma vs EPPT investigation.
Follows the exact statistical protocol of ``scripts/post_train_tests/sota_lodo_metric_tests.py``:
  - Pairs methods on identical ``heldout_drug`` folds.
  - Reports macro ``mean ± sample SD (ddof=1)`` across paired folds for all 3 suites:
      * Suite 1 (SOTA 2,000 non-floor HVGs): Huber, Pearson, Spearman
      * Suite 2 (EPPT Full-Gene |LFC| > 1.0): Huber, Pearson, Spearman (+ 14.5k PC sensitivity)
      * Suite 3 (CellGemma / cell-eval 14.5k): Pearson Δ, Wilcoxon & |delta| DEG20/DEG100,
        DE Spearman LFC, ROC-AUC, PR-AUC, Overlap@100/@50/@20
  - Runs Shapiro-Wilk on paired fold differences (``ref - comp``).
  - Selects two-sided paired Student t-test if normality is not rejected
    (``p >= alpha``); otherwise selects two-sided Wilcoxon signed-rank test.
  - Applies Holm family-wise adjustment within each metric family (``p_value_holm``)
    and within each metric suite (``p_value_holm_within_suite``).
  - Marks constant zero predictions (``no_change``) as ``undefined`` / ``not performed``
    for correlation metrics.

Writes ONLY under ``model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/``.

Run from EPPT root::

    .venv/bin/python scripts/model_result_comparison/helpers/compare_cellgemma_vs_eppt_dspin.py
"""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[2]
DEFAULT_DIR = (
    ROOT / "model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin"
)

METHOD_ORDER = (
    "eppt",
    "cellgemma_dspin_fit",
    "cellgemma_tahoe",
    "mean_shift_expr",
    "context_mean",
    "no_change",
)

SUITE1_PRIMARY = ("huber", "pearson", "spearman")
SUITE1_EXTRA = ("mse", "changed_huber")
SUITE2_PRIMARY = (
    "eppt_changed_huber",
    "eppt_changed_pearson",
    "eppt_changed_spearman",
)
SUITE2_EXTRA = (
    "eppt_pc_changed_huber",
    "eppt_pc_changed_pearson",
    "eppt_pc_changed_spearman",
    "eppt_full_huber",
    "eppt_full_pearson",
    "eppt_full_spearman",
)
SUITE3_PRIMARY = (
    "pearson_delta_all",
    "deg20_wilcox_expr_r2",
    "deg20_wilcox_delta_pearson",
    "deg100_wilcox_expr_r2",
    "deg100_wilcox_delta_pearson",
    "de_spearman_lfc",
    "de_roc_auc",
    "de_pr_auc",
    "overlap_at_100",
)
SUITE3_EXTRA = (
    "deg20_expr_r2",
    "deg20_delta_pearson",
    "deg100_expr_r2",
    "deg100_delta_pearson",
    "overlap_at_50",
    "overlap_at_20",
    "overlap_at_100_absdelta",
)

ALL_METRICS = (
    SUITE1_PRIMARY
    + SUITE1_EXTRA
    + SUITE2_PRIMARY
    + SUITE2_EXTRA
    + SUITE3_PRIMARY
    + SUITE3_EXTRA
)

LOWER_IS_BETTER = {
    "eppt_changed_huber",
    "eppt_pc_changed_huber",
    "eppt_full_huber",
    "huber",
    "mse",
    "changed_huber",
}
CORR_METRICS = {
    "eppt_changed_pearson",
    "eppt_changed_spearman",
    "eppt_pc_changed_pearson",
    "eppt_pc_changed_spearman",
    "eppt_full_pearson",
    "eppt_full_spearman",
    "pearson",
    "spearman",
    "pearson_delta_all",
    "deg20_wilcox_delta_pearson",
    "deg100_wilcox_delta_pearson",
    "deg20_delta_pearson",
    "deg100_delta_pearson",
    "de_spearman_lfc",
}
CORR_UNDEFINED_METHODS = {"no_change"}


def normality(values: np.ndarray):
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


def _metric_suite(metric: str) -> str:
    if metric in SUITE1_PRIMARY:
        return "suite1_sota_2k_hvg"
    if metric in SUITE1_EXTRA:
        return "suite1_sota_extra"
    if metric in SUITE2_PRIMARY:
        return "suite2_eppt_full_changed"
    if metric in SUITE2_EXTRA:
        return "suite2_eppt_extra"
    if metric in SUITE3_PRIMARY:
        return "suite3_cellgemma_14.5k"
    return "suite3_cellgemma_extra"


def build_macro_summary(df: pd.DataFrame, metrics: tuple[str, ...]) -> pd.DataFrame:
    rows = []
    for method in _ordered_methods(df["method"].unique()):
        m_df = df[df["method"] == method]
        entry: dict = {
            "method": method,
            "n_folds": int(m_df["heldout_drug"].nunique()),
        }
        for metric in metrics:
            if metric not in m_df.columns:
                continue
            if metric in CORR_METRICS and method in CORR_UNDEFINED_METHODS:
                entry[f"{metric}_mean"] = np.nan
                entry[f"{metric}_sd"] = np.nan
                entry[f"{metric}_mean_sd"] = "undefined"
                continue
            vals = (
                pd.to_numeric(m_df[metric], errors="coerce")
                .dropna()
                .to_numpy(dtype=float)
            )
            mean_v = float(np.mean(vals)) if len(vals) else np.nan
            sd_v = _sample_sd(vals)
            entry[f"{metric}_mean"] = mean_v
            entry[f"{metric}_sd"] = sd_v
            entry[f"{metric}_mean_sd"] = _fmt_mean_sd(mean_v, sd_v)
        rows.append(entry)
    return pd.DataFrame(rows)


def _compare_pair(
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
        losses_a = int(np.sum(diff > 0))
    else:
        wins_a = int(np.sum(diff > 0))
        losses_a = int(np.sum(diff < 0))
    ties_a = int(np.sum(diff == 0))

    if metric in CORR_METRICS and (
        method_a in CORR_UNDEFINED_METHODS or method_b in CORR_UNDEFINED_METHODS
    ):
        return {
            "suite": _metric_suite(metric),
            "metric": metric,
            "reference_method": method_a,
            "comparison_method": method_b,
            "n_pairs": int(len(diff)),
            "wins_reference": np.nan,
            "losses_reference": np.nan,
            "ties_reference": np.nan,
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
            "shapiro_w_difference": np.nan,
            "shapiro_p_difference": np.nan,
            "shapiro_note_difference": "",
            "test": "not performed",
            "test_statistic": np.nan,
            "p_value": np.nan,
            "test_note": "constant zero prediction; correlation undefined",
        }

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
        "suite": _metric_suite(metric),
        "metric": metric,
        "reference_method": method_a,
        "comparison_method": method_b,
        "n_pairs": int(len(diff)),
        "wins_reference": wins_a,
        "losses_reference": losses_a,
        "ties_reference": ties_a,
        "mean_reference": mean_a,
        "sd_reference": sd_a,
        "mean_sd_reference": _fmt_mean_sd(mean_a, sd_a),
        "mean_comparison": mean_b,
        "sd_comparison": sd_b,
        "mean_sd_comparison": _fmt_mean_sd(mean_b, sd_b),
        "mean_difference_ref_minus_comp": mean_diff,
        "sd_difference": sd_diff,
        "median_difference": median_diff,
        "shapiro_w_difference": dw,
        "shapiro_p_difference": dp,
        "shapiro_note_difference": dnote,
        "test": test_name,
        "test_statistic": stat,
        "p_value": pval,
        "test_note": "; ".join(notes),
    }


def run_paired_tests(
    df: pd.DataFrame,
    metrics: tuple[str, ...],
    pairs: list[tuple[str, str]],
    alpha: float = 0.05,
    force_wilcoxon: bool = False,
) -> pd.DataFrame:
    rows = []
    for metric in metrics:
        if metric not in df.columns:
            continue
        piv = df.pivot(index="heldout_drug", columns="method", values=metric)
        for method_a, method_b in pairs:
            if method_a not in piv.columns or method_b not in piv.columns:
                continue
            sub_pair = piv[[method_a, method_b]].dropna(how="all")
            rows.append(
                _compare_pair(
                    metric=metric,
                    method_a=method_a,
                    method_b=method_b,
                    paired_df=sub_pair,
                    alpha=alpha,
                    force_wilcoxon=force_wilcoxon,
                )
            )

    res = pd.DataFrame(rows)
    res["p_value_holm"] = np.nan
    for _, idx in res.groupby("metric").groups.items():
        res.loc[idx, "p_value_holm"] = holm(res.loc[idx, "p_value"])

    res["p_value_holm_within_suite"] = np.nan
    for _, idx in res.groupby("suite").groups.items():
        res.loc[idx, "p_value_holm_within_suite"] = holm(res.loc[idx, "p_value"])

    for col, sig_col in (
        ("p_value", "significant_unadjusted"),
        ("p_value_holm", "significant_holm"),
        ("p_value_holm_within_suite", "significant_holm_within_suite"),
    ):
        res[sig_col] = pd.array(
            [p < alpha if np.isfinite(p) else pd.NA for p in res[col]],
            dtype="boolean",
        )
    res["alpha"] = alpha
    return res


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cellgemma-csv", type=Path, default=None)
    parser.add_argument("--eppt-csv", type=Path, default=None)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_DIR)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--reference", default="eppt")
    parser.add_argument("--all-pairs", action="store_true")
    parser.add_argument("--force-wilcoxon", action="store_true")
    return parser.parse_args()


def _resolve_inputs(args) -> tuple[Path, Path, str]:
    cg_3 = args.output_dir / "cellgemma_dspin_33fold_3suite_metrics.csv"
    ep_3 = args.output_dir / "eppt_dspin_33fold_3suite_metrics.csv"
    cg_csv = args.cellgemma_csv or (
        cg_3 if cg_3.is_file() else args.output_dir / "cellgemma_dspin_both_per_drug_metrics.csv"
    )
    ep_csv = args.eppt_csv or (
        ep_3 if ep_3.is_file() else args.output_dir / "eppt_dspin_33fold_metrics.csv"
    )
    prefix = "cellgemma_vs_eppt_3suite" if (cg_csv == cg_3 and ep_csv == ep_3) else "cellgemma_vs_eppt"
    return cg_csv, ep_csv, prefix


def main():
    args = parse_args()
    cg_csv, ep_csv, prefix = _resolve_inputs(args)
    cg_df = pd.read_csv(cg_csv)
    eppt_df = pd.read_csv(ep_csv)

    common_drugs = sorted(
        set(cg_df["heldout_drug"].astype(str)) & set(eppt_df["heldout_drug"].astype(str))
    )
    if not common_drugs:
        raise SystemExit("No overlapping heldout_drug folds between CellGemma and EPPT CSVs.")

    merged = pd.concat(
        [
            eppt_df[eppt_df["heldout_drug"].isin(common_drugs)].copy(),
            cg_df[cg_df["heldout_drug"].isin(common_drugs)].copy(),
        ],
        ignore_index=True,
    )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    merged_out = args.output_dir / f"{prefix}_paired_per_drug.csv"
    macro_out = args.output_dir / f"{prefix}_macro_mean_sd.csv"
    sig_out = args.output_dir / f"{prefix}_significance_tests.csv"
    diag_out = args.output_dir / f"{prefix}_cellgemma_vs_prior_tests.csv"

    available_metrics = tuple(m for m in ALL_METRICS if m in merged.columns)
    macro_df = build_macro_summary(merged, available_metrics)

    methods = _ordered_methods(merged["method"].unique())
    pairs = (
        list(combinations(methods, 2))
        if args.all_pairs
        else [(args.reference, m) for m in methods if m != args.reference]
    )
    sig_df = run_paired_tests(
        merged,
        metrics=available_metrics,
        pairs=pairs,
        alpha=args.alpha,
        force_wilcoxon=args.force_wilcoxon,
    )

    merged.to_csv(merged_out, index=False, encoding="utf-8-sig")
    macro_df.to_csv(macro_out, index=False, encoding="utf-8-sig")
    sig_df.to_csv(sig_out, index=False, encoding="utf-8-sig")

    # Diagnostic tests: CellGemma decoders vs CellGemma's own fold-train mean_shift_expr prior
    cg_methods = [m for m in methods if m.startswith("cellgemma_")]
    if cg_methods and "mean_shift_expr" in methods:
        diag_pairs = [(m, "mean_shift_expr") for m in cg_methods]
        diag_df = run_paired_tests(
            merged,
            metrics=available_metrics,
            pairs=diag_pairs,
            alpha=args.alpha,
            force_wilcoxon=args.force_wilcoxon,
        )
        diag_df.to_csv(diag_out, index=False, encoding="utf-8-sig")

    print("=" * 116)
    print(
        f"D-SPIN PAIRED 3-SUITE COMPARISON: EPPT vs CellGemma "
        f"(n = {len(common_drugs)} / 33 paired folds, mean ± sample SD)"
    )
    print("=" * 116)

    def _print_macro_block(title: str, cols: list[str]):
        present = [c for c in cols if c in macro_df.columns]
        if len(present) > 2:
            print(f"\n--- {title} ---")
            print(macro_df[present].to_string(index=False))

    _print_macro_block(
        "Suite 1: SOTA 2,000 non-floor fold-train HVGs (scBalFlow / chemCPA panel)",
        [
            "method",
            "n_folds",
            "huber_mean_sd",
            "pearson_mean_sd",
            "spearman_mean_sd",
        ],
    )
    _print_macro_block(
        "Suite 2: EPPT Full-Gene |LFC| > 1.0 (21,145 genes + 14.5k PC sensitivity)",
        [
            "method",
            "n_folds",
            "eppt_changed_huber_mean_sd",
            "eppt_changed_pearson_mean_sd",
            "eppt_changed_spearman_mean_sd",
            "eppt_pc_changed_huber_mean_sd",
            "eppt_pc_changed_pearson_mean_sd",
            "eppt_pc_changed_spearman_mean_sd",
        ],
    )
    _print_macro_block(
        "Suite 3a: CellGemma / cell-eval 14.5k (Pearson Δ, Wilcoxon DEG20 & DEG100)",
        [
            "method",
            "n_folds",
            "pearson_delta_all_mean_sd",
            "deg20_wilcox_expr_r2_mean_sd",
            "deg20_wilcox_delta_pearson_mean_sd",
            "deg100_wilcox_expr_r2_mean_sd",
            "deg100_wilcox_delta_pearson_mean_sd",
        ],
    )
    _print_macro_block(
        "Suite 3b: CellGemma / cell-eval 14.5k (DE Spearman LFC, ROC-AUC, PR-AUC, Overlap@100)",
        [
            "method",
            "n_folds",
            "de_spearman_lfc_mean_sd",
            "de_roc_auc_mean_sd",
            "de_pr_auc_mean_sd",
            "overlap_at_100_mean_sd",
            "overlap_at_50_mean_sd",
            "overlap_at_100_absdelta_mean_sd",
        ],
    )

    disp_cols = [
        "suite",
        "metric",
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
    headline = (
        *SUITE1_PRIMARY,
        *SUITE2_PRIMARY,
        "pearson_delta_all",
        "deg20_wilcox_delta_pearson",
        "deg100_wilcox_delta_pearson",
        "de_spearman_lfc",
        "de_roc_auc",
        "overlap_at_100",
    )
    sub_sig = sig_df[sig_df["metric"].isin(headline)]
    print("\n--- Paired Significance Tests (EPPT vs Comparators, Primary 3-Suite Headline) ---")
    print(sub_sig[[c for c in disp_cols if c in sub_sig.columns]].to_string(index=False))

    print(f"\nWrote paired per-drug CSV : {merged_out}")
    print(f"Wrote macro mean ± SD CSV : {macro_out}")
    print(f"Wrote significance CSV    : {sig_out}")
    if cg_methods and "mean_shift_expr" in methods:
        print(f"Wrote CG-vs-prior CSV     : {diag_out}")


if __name__ == "__main__":
    main()
