#!/usr/bin/env python3
"""Export clean, machine-readable presentation CSVs for the D-SPIN 3-suite EPPT vs CellGemma benchmark.

Reads:
  - ``cellgemma_vs_eppt_3suite_macro_mean_sd.csv``
  - ``cellgemma_vs_eppt_3suite_significance_tests.csv``

Writes (strictly under ``model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/``):
  1. ``cellgemma_vs_eppt_3suite_presentation_table.csv`` — tidy long format (one row per
     suite × metric × method) with exact numeric means, SDs, raw/Holm p-values vs EPPT,
     significance stars (*** p<0.001, ** p<0.01, * p<0.05, ns >=0.05), win counts, and direction.
  2. ``cellgemma_vs_eppt_3suite_presentation_wide.csv`` — compact wide matrix ready for slides,
     Word, or LaTeX tables with formatted mean ± SD, Holm p-values, stars, and direction.
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT_DIR = ROOT / "model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin"
MACRO_CSV = OUT_DIR / "cellgemma_vs_eppt_3suite_macro_mean_sd.csv"
SIG_CSV = OUT_DIR / "cellgemma_vs_eppt_3suite_significance_tests.csv"

TIDY_OUT = OUT_DIR / "cellgemma_vs_eppt_3suite_presentation_table.csv"
WIDE_OUT = OUT_DIR / "cellgemma_vs_eppt_3suite_presentation_wide.csv"

# (suite_label, metric_key, metric_label, better_direction)
METRICS = [
    # Suite 1: SOTA 2,000 non-floor HVGs
    ("Suite 1: SOTA 2,000 Non-Floor HVGs", "huber", "Mean Huber Loss (2k HVGs)", "lower"),
    ("Suite 1: SOTA 2,000 Non-Floor HVGs", "pearson", "Mean Pearson r (2k HVGs)", "higher"),
    ("Suite 1: SOTA 2,000 Non-Floor HVGs", "spearman", "Mean Spearman rho (2k HVGs)", "higher"),
    # Suite 2: EPPT Full-Gene |LFC| > 1.0
    ("Suite 2: EPPT Full-Gene |LFC|>1 (21,145 genes)", "eppt_changed_huber", "Mean Huber Loss (|LFC|>1, 21k)", "lower"),
    ("Suite 2: EPPT Full-Gene |LFC|>1 (21,145 genes)", "eppt_changed_pearson", "Mean Pearson r (|LFC|>1, 21k)", "higher"),
    ("Suite 2: EPPT Full-Gene |LFC|>1 (21,145 genes)", "eppt_changed_spearman", "Mean Spearman rho (|LFC|>1, 21k)", "higher"),
    ("Suite 2b: EPPT Protein-Coding |LFC|>1 (14,501 genes)", "eppt_pc_changed_huber", "Mean Huber Loss (|LFC|>1, 14.5k PC)", "lower"),
    ("Suite 2b: EPPT Protein-Coding |LFC|>1 (14,501 genes)", "eppt_pc_changed_pearson", "Mean Pearson r (|LFC|>1, 14.5k PC)", "higher"),
    ("Suite 2b: EPPT Protein-Coding |LFC|>1 (14,501 genes)", "eppt_pc_changed_spearman", "Mean Spearman rho (|LFC|>1, 14.5k PC)", "higher"),
    # Suite 3: CellGemma / cell-eval (14,501 protein-coding genes, raw log1p shifts)
    ("Suite 3: CellGemma / cell-eval (14.5k PC)", "pearson_delta_all", "Pearson Delta (all 14.5k)", "higher"),
    ("Suite 3: CellGemma / cell-eval (14.5k PC)", "deg20_wilcox_expr_r2", "DEG20 Expression R2 (Wilcoxon)", "higher"),
    ("Suite 3: CellGemma / cell-eval (14.5k PC)", "deg20_wilcox_delta_pearson", "DEG20 Pearson Delta (Wilcoxon)", "higher"),
    ("Suite 3: CellGemma / cell-eval (14.5k PC)", "deg100_wilcox_expr_r2", "DEG100 Expression R2 (Wilcoxon)", "higher"),
    ("Suite 3: CellGemma / cell-eval (14.5k PC)", "deg100_wilcox_delta_pearson", "DEG100 Pearson Delta (Wilcoxon)", "higher"),
    ("Suite 3: CellGemma / cell-eval (14.5k PC)", "de_spearman_lfc", "DE Spearman LFC (Wilcoxon p_adj<0.05)", "higher"),
    ("Suite 3: CellGemma / cell-eval (14.5k PC)", "de_roc_auc", "DE ROC-AUC (14.5k)", "higher"),
    ("Suite 3: CellGemma / cell-eval (14.5k PC)", "de_pr_auc", "DE PR-AUC (14.5k)", "higher"),
    ("Suite 3: CellGemma / cell-eval (14.5k PC)", "overlap_at_100", "Overlap @ 100 (Wilcoxon)", "higher"),
]

METHODS = [
    ("eppt", "EPPT"),
    ("cellgemma_dspin_fit", "CellGemma (D-SPIN fit)"),
    ("cellgemma_tahoe", "CellGemma (Tahoe)"),
    ("mean_shift_expr", "Mean Shift (Prior)"),
    ("context_mean", "Context Mean"),
    ("no_change", "No Change"),
]


def sig_stars(p: float) -> str:
    if not np.isfinite(p):
        return "n/a"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def fmt_p(p: float) -> str:
    if not np.isfinite(p):
        return "n/a"
    if p < 1e-4:
        return f"{p:.2e}"
    return f"{p:.4f}"


def main():
    macro = pd.read_csv(MACRO_CSV).set_index("method")
    sig = pd.read_csv(SIG_CSV)
    sig_idx = {
        (str(r["metric"]), str(r["comparison_method"])): r
        for _, r in sig.iterrows()
    }

    tidy_rows = []
    wide_rows = []

    for suite_lbl, m_key, m_lbl, better in METRICS:
        w_row = {
            "suite": suite_lbl,
            "metric_key": m_key,
            "metric": m_lbl,
            "better": better,
            "n_folds": 33,
        }

        for meth_key, meth_lbl in METHODS:
            m_row = macro.loc[meth_key]
            mean_v = pd.to_numeric(m_row.get(f"{m_key}_mean", np.nan), errors="coerce")
            sd_v = pd.to_numeric(m_row.get(f"{m_key}_sd", np.nan), errors="coerce")
            mean_sd_str = str(m_row.get(f"{m_key}_mean_sd", "NaN"))
            if mean_sd_str == "NaN" or mean_sd_str == "nan":
                mean_sd_str = "n/a"

            if meth_key == "eppt":
                p_raw = np.nan
                p_holm = np.nan
                stars = "ref"
                winner = "ref"
                test_name = "reference"
                wins_eppt = np.nan
            else:
                srec = sig_idx.get((m_key, meth_key))
                if srec is not None:
                    p_raw = float(srec["p_value"]) if pd.notna(srec["p_value"]) else np.nan
                    p_holm = float(srec["p_value_holm"]) if pd.notna(srec["p_value_holm"]) else np.nan
                    stars = sig_stars(p_holm)
                    test_name = str(srec["test"])
                    wins_eppt = float(srec["wins_reference"]) if pd.notna(srec["wins_reference"]) else np.nan
                    diff = float(srec["mean_difference_ref_minus_comp"]) if pd.notna(srec["mean_difference_ref_minus_comp"]) else np.nan
                    if not np.isfinite(p_holm):
                        winner = "n/a"
                    elif p_holm >= 0.05:
                        winner = "ns"
                    else:
                        eppt_better = (diff < 0) if better == "lower" else (diff > 0)
                        winner = "EPPT" if eppt_better else meth_lbl
                else:
                    p_raw = np.nan
                    p_holm = np.nan
                    stars = "n/a"
                    winner = "n/a"
                    test_name = "not performed"
                    wins_eppt = np.nan

            tidy_rows.append(
                {
                    "suite": suite_lbl,
                    "metric_key": m_key,
                    "metric": m_lbl,
                    "better": better,
                    "method_key": meth_key,
                    "method": meth_lbl,
                    "n_folds": int(m_row["n_folds"]),
                    "mean": mean_v,
                    "sd": sd_v,
                    "mean_sd": mean_sd_str,
                    "test_vs_eppt": test_name,
                    "eppt_wins_of_33": wins_eppt,
                    "p_value_vs_eppt": p_raw,
                    "p_value_holm_vs_eppt": p_holm,
                    "p_holm_formatted": "ref" if meth_key == "eppt" else fmt_p(p_holm),
                    "sig_stars_holm": stars,
                    "sig_winner": winner,
                }
            )

            w_row[f"{meth_key}_mean_sd"] = mean_sd_str
            if meth_key != "eppt":
                w_row[f"{meth_key}_p_holm"] = fmt_p(p_holm)
                if stars in ("***", "**", "*") and winner != "EPPT":
                    w_row[f"{meth_key}_sig"] = f"{stars} ({winner})"
                else:
                    w_row[f"{meth_key}_sig"] = stars

        wide_rows.append(w_row)

    tidy_df = pd.DataFrame(tidy_rows)
    wide_df = pd.DataFrame(wide_rows)
    tidy_df.to_csv(TIDY_OUT, index=False, encoding="utf-8-sig")
    wide_df.to_csv(WIDE_OUT, index=False, encoding="utf-8-sig")
    print(f"Wrote tidy presentation CSV ({len(tidy_df)} rows): {TIDY_OUT}")
    print(f"Wrote wide presentation CSV ({len(wide_df)} rows): {WIDE_OUT}\n")

    disp = [
        "metric",
        "eppt_mean_sd",
        "cellgemma_dspin_fit_mean_sd",
        "cellgemma_dspin_fit_p_holm",
        "cellgemma_dspin_fit_sig",
        "cellgemma_tahoe_mean_sd",
        "cellgemma_tahoe_p_holm",
        "cellgemma_tahoe_sig",
        "mean_shift_expr_mean_sd",
        "mean_shift_expr_sig",
    ]
    print(wide_df[disp].to_string(index=False))


if __name__ == "__main__":
    main()
