#!/usr/bin/env python
"""Merge the per-dataset summary partials from pert_val.py into cross-method tables."""

import glob
import re
import os
import sys

import pandas as pd

PARTIALS_DIR = "summary_partials"

# generated cross-method tables go to results/ (kept out of the project root)
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUBSAMPLE_TAG = next((a.split("=", 1)[1] for a in sys.argv[1:]
                      if a.startswith("--subsample=")), None)
RESULTS_DIR = os.path.join(HERE, "results", "topk" if "--topk" in sys.argv else "",
                           SUBSAMPLE_TAG or "")
SWEEP_COL = "top_k" if "--topk" in sys.argv else "target_density"
os.makedirs(RESULTS_DIR, exist_ok=True)

GO_METRICS = [
    # Jaccard > 0.1 reference (go.csv)
    "go_auroc",
    "go_auroc_p",
    "go_auprc",
    "go_auprc_fold",
    "go_precision_all_edges",
    "go_fisher_p_all_edges",
    # Jaccard > 0.3 reference (go_j03.csv)
    "go03_auroc",
    "go03_auroc_p",
    "go03_auprc",
    "go03_auprc_fold",
    "go03_precision_all_edges",
    "go03_fisher_p_all_edges",
]


def summarise_go(summary_df):
    """Consolidated GO-validation view across datasets/methods/densities."""
    present = [m for m in GO_METRICS if m in summary_df.columns]
    if not present:
        print("\n(no GO metrics present — skipping GO validation summary)")
        return

    go_df = (
        summary_df[["dataset", SWEEP_COL, "method", *present]]
        .drop_duplicates(subset=["dataset", SWEEP_COL, "method"], keep="last")
        .sort_values(["dataset", SWEEP_COL, "method"])
        .reset_index(drop=True)
    )
    go_df.to_csv(os.path.join(RESULTS_DIR, "go_validation_summary.csv"), index=False)
    print(f"\n{'#' * 70}")
    print("# GO validation summary (per dataset / density / method, DE-independent)")
    print(f"{'#' * 70}")
    print(go_df.to_string(index=False))
    print("Saved GO long table -> go_validation_summary.csv")

    # per-method ranking: mean of each GO metric across datasets, by density
    ranking = (
        go_df.groupby([SWEEP_COL, "method"])[present].mean().sort_index()
    )
    ranking.to_csv(os.path.join(RESULTS_DIR, "go_method_ranking.csv"))
    print("\n=== GO method ranking (mean across datasets, by target_density) ===")
    print(ranking.to_string())
    print("Saved GO method ranking -> go_method_ranking.csv")

    # per-GO-metric pivot: rows = (dataset, target_density), columns = method
    for metric in present:
        piv = go_df.pivot_table(
            index=["dataset", SWEEP_COL], columns="method", values=metric
        )
        piv.to_csv(os.path.join(RESULTS_DIR, f"comparison_{metric}.csv"))
        print(f"\n=== {metric}  (method × dataset/target_density) ===")
        print(piv.to_string())
        print(f"Saved -> comparison_{metric}.csv")


def main():
    want_topk = "--topk" in sys.argv
    tag_re = (re.compile(r"_" + re.escape(SUBSAMPLE_TAG) + r"(?=_|\.csv$)")
              if SUBSAMPLE_TAG else re.compile(r"_(?:n|ctrl)\d+(?=_|\.csv$)"))
    paths = [p for p in sorted(glob.glob(os.path.join(PARTIALS_DIR, "*.csv")))
             if ("_topk" in os.path.basename(p)) == want_topk
             and bool(tag_re.search(os.path.basename(p))) == bool(SUBSAMPLE_TAG)]
    parts = [pd.read_csv(p) for p in paths if os.path.getsize(p) > 1]
    if not parts:
        sys.exit(f"No non-empty partials in {PARTIALS_DIR}/ — run pert_val.py per dataset first.")

    summary_df = pd.concat(parts, ignore_index=True)
    if "de_test" not in summary_df.columns:
        summary_df["de_test"] = "wilcoxon"
    summary_df["de_test"] = summary_df["de_test"].fillna("wilcoxon")

    summary_df = (
        summary_df
        .drop_duplicates(subset=["dataset", "method", "de_test", SWEEP_COL], keep="last")
        .sort_values(["dataset", SWEEP_COL, "de_test", "method"])
        .reset_index(drop=True)
    )
    summary_df.to_csv(os.path.join(RESULTS_DIR, "supported_regulators_summary.csv"), index=False)

    print(f"Merged {len(parts)} partials, {summary_df['dataset'].nunique()} datasets, "
          f"DE tests: {sorted(summary_df['de_test'].unique())}"
          + (f", subsample arm '{SUBSAMPLE_TAG}'" if SUBSAMPLE_TAG else "") + ".")
    print(f"\n{'#' * 70}")
    print("# Cross-method comparison: supported regulators (by DE test & target_density)")
    print(f"{'#' * 70}")
    print(summary_df.to_string(index=False))

    # pivot tables: rows = (dataset, de_test, target_density), columns = method
    for metric in ["support_rate", "supported_reg", "enrich_sig", "enrich_sig_rate", "validated_edges"]:
        piv = summary_df.pivot_table(
            index=["dataset", "de_test", SWEEP_COL], columns="method", values=metric
        )
        print(f"\n=== {metric}  (method × dataset/de_test/target_density) ===")
        print(piv.to_string())
        piv.to_csv(os.path.join(RESULTS_DIR, f"comparison_{metric}.csv"))

    # consolidated GO-validation summary (focused long table + per-method ranking)
    summarise_go(summary_df)


if __name__ == "__main__":
    main()
