"""Stratify per-drug prediction quality by drug mechanism of action (MoA).

Joins the per-drug metrics written by ``compare_loso_baselines.py`` /
``compare_lodo_baselines.py`` (``per_drug_metrics.csv``) to the curated MoA
table ``drug_moa.csv`` and tests whether *what a drug targets* predicts *how
well its response is predicted*.  Per metric (per-drug Pearson, Spearman,
DEG Pearson:

* per-class summary statistics (n, mean, std, median, IQR),
* Kruskal-Wallis across MoA classes with epsilon-squared effect size,
* pairwise Mann-Whitney U with Benjamini-Hochberg FDR and rank-biserial
  effect sizes,

plus violin panels per metric and a Pearson-vs-Spearman scatter coloured by
mechanism.  Every statistic is repeated inside the high-/low-data subsets
because the data regime is confounded with MoA (all pan-HDAC inhibitors are
low-data drugs).

Outputs are pure post-hoc tables/figures - no model checkpoints, raw
expression or GNN inputs are loaded.

Outputs (written to --output-dir):

  moa_per_drug_annotated.csv       - per-drug metrics merged with MoA table
  moa_class_summary.csv            - per class x subset x metric statistics
  moa_kw_tests.csv                 - Kruskal-Wallis results per metric/subset
  moa_pairwise_mwu.csv             - pairwise Mann-Whitney U results
  moa_stratification_summary.json  - headline statistics for the manuscript
  moa_class_violins.png/pdf        - per-class violin panels per metric
  moa_pearson_vs_spearman.png/pdf  - per-drug scatter coloured by mechanism

Run from the repository root with the default paths::

    python scripts/drug_stratification_analysis/analyse_moa_stratification.py

Override paths as needed::

    python scripts/drug_stratification_analysis/analyse_moa_stratification.py \
        --per-drug-csv /path/to/per_drug_metrics.csv \
        --method "PCA \u2192 kNN" \
        --min-class-n 5
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR.parent / "graph_gen"))

from paper_style import save_fig, style_axes  # noqa: E402

ROOT = SCRIPT_DIR.parents[1]

MOA_CSV = str(SCRIPT_DIR / "drug_moa.csv")
PER_DRUG_METRICS_CSV = "path/to/lodo_per_drug_metrics.csv"

OUTPUT_DIR = str(ROOT / "model_output/drug_stratification_comparison")


METRICS = ("pearson", "spearman", "deg_pearson")

METRIC_LABELS = {
    "pearson": "Pearson r",
    "spearman": "Spearman \u03c1",
    "deg_pearson": "Pearson r (DE genes)",
}


CLASS_LABELS = {
    "hdac_pan": "Pan-HDAC",
    "hdac_selective": "Selective HDAC",
    "sirtuin": "SIRT",
    "chromatin": "Chromatin writers/readers",
    "jak_stat": "JAK/STAT",
    "kinase_rtk": "RTK/MAPK/PI3K-mTOR",
    "mitotic": "Mitotic/CDK/PLK",
    "proteostasis": "Proteostasis",
    "genotoxic": "Genotoxic",
    "nuclear_receptor": "Nuclear receptor",
    "other": "Other/pleiotropic",
}

SUBSETS = ("all", "high-data", "low-data")
CATEGORY_MARKERS = {"high-data": "o", "low-data": "^"}

REQUIRED_COLUMNS = (
    "method",
    "drug",
    "category",
    "n_cells",
    "pearson",
    "spearman",
    "deg_pearson",
)


def benjamini_hochberg(p_values):
    """Benjamini-Hochberg FDR-adjusted p-values.

    Parameters
    ----------
    p_values : sequence of float
        Raw p-values (e.g. one family of pairwise tests).

    Returns
    -------
    np.ndarray
        Adjusted p-values clipped to [0, 1], in the input order.
    """
    p = np.asarray(p_values, dtype=float)
    if len(p) == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * len(p) / (np.arange(len(p)) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.clip(adjusted, 0.0, 1.0)
    return out


def load_per_drug_metrics(path, method, deg_mode, deg_cutoff):
    """Load one method's per-drug rows from a per_drug_metrics.csv.

    ``compare_loso_baselines.py`` and ``compare_lodo_baselines.py`` share this
    schema; rows for several DEG settings can coexist in one file, so the
    ``deg_mode``/``deg_cutoff`` columns select the family used here.
    """
    frame = pd.read_csv(path)
    missing = [column for column in REQUIRED_COLUMNS if column not in frame.columns]
    if missing:
        raise ValueError(f"Missing columns in {path}: {missing}")
    if "deg_mode" in frame.columns:
        available = (
            frame[["deg_mode", "deg_cutoff"]]
            .drop_duplicates()
            .sort_values(["deg_mode", "deg_cutoff"])
            .to_records(index=False)
            .tolist()
        )
        frame = frame[
            (frame["deg_mode"] == deg_mode)
            & np.isclose(frame["deg_cutoff"].astype(float), deg_cutoff)
        ]
        if frame.empty:
            raise ValueError(
                f"No rows for deg_mode={deg_mode!r} deg_cutoff={deg_cutoff:g} in "
                f"{path}; available settings: {available}"
            )
    frame = frame[frame["method"] == method].copy()
    if frame.empty:
        available = sorted(pd.read_csv(path, usecols=["method"])["method"].unique())
        raise ValueError(f"Method {method!r} not in {path}; available: {available}")
    if (frame["category"] == "control").any():
        frame = frame[frame["category"] != "control"]
    return frame.reset_index(drop=True)


def load_moa_table(path):
    """Load ``drug_moa.csv`` and normalise drug names for the join.

    Per-drug metric rows carry stray trailing spaces in some drug names (e.g.
    ``'Azacitidine '``), so both sides are stripped before merging.
    """
    moa = pd.read_csv(path)
    required = ("drug", "moa_class", "moa_subclass", "primary_target")
    missing = [column for column in required if column not in moa.columns]
    if missing:
        raise ValueError(f"Missing columns in {path}: {missing}")
    moa["drug"] = moa["drug"].astype(str).str.strip()
    duplicated = moa.loc[moa["drug"].duplicated(), "drug"].tolist()
    if duplicated:
        raise ValueError(f"Duplicate drugs in {path}: {duplicated}")
    unknown = sorted(set(moa["moa_class"]) - set(CLASS_LABELS))
    if unknown:
        raise ValueError(
            f"Unknown moa_class values in {path}: {unknown}; "
            f"extend CLASS_LABELS in {Path(__file__).name}"
        )
    return moa


def annotate_metrics(metrics, moa, skip_unannotated):
    """Merge metrics with the MoA table"""
    annotated = metrics.copy()
    annotated["drug"] = annotated["drug"].astype(str).str.strip()
    annotated = annotated.merge(moa, on="drug", how="left", validate="many_to_one")

    unannotated = sorted(annotated.loc[annotated["moa_class"].isna(), "drug"].unique())
    if unannotated:
        message = (
            f"{len(unannotated)} drug(s) missing from the MoA table: {unannotated}; "
            f"extend {MOA_CSV}"
        )
        if not skip_unannotated:
            raise ValueError(message)
        print(f"  WARNING: dropping {message}")
        annotated = annotated.dropna(subset=["moa_class"])

    used = set(annotated["drug"])
    print(f"  MoA classes: {annotated['moa_class'].nunique()}")
    print(f"  Drugs annotated: {len(used)} (of {len(moa)} in the MoA table)")
    return annotated.reset_index(drop=True)


def subset_frame(annotated, subset):
    """Rows for one data-regime subset ('all', 'high-data', 'low-data')."""
    if subset == "all":
        return annotated
    return annotated[annotated["category"] == subset]


def summarise_classes(annotated, min_class_n):
    """Per class x subset x metric summary statistics."""
    rows = []
    for subset in SUBSETS:
        frame = subset_frame(annotated, subset)
        for moa_class, group in frame.groupby("moa_class"):
            row = {
                "subset": subset,
                "moa_class": moa_class,
                "class_label": CLASS_LABELS[moa_class],
                "n_drugs": int(len(group)),
                "mean_n_cells": float(group["n_cells"].mean()),
            }
            for metric in METRICS:
                values = group[metric].to_numpy()
                row[f"{metric}_mean"] = float(np.mean(values))
                row[f"{metric}_std"] = (
                    float(np.std(values, ddof=1)) if len(values) > 1 else 0.0
                )
                row[f"{metric}_median"] = float(np.median(values))
                row[f"{metric}_q1"] = float(np.quantile(values, 0.25))
                row[f"{metric}_q3"] = float(np.quantile(values, 0.75))
            rows.append(row)
    summary = pd.DataFrame(rows)
    return summary[summary["n_drugs"] >= min_class_n].reset_index(drop=True)


def kruskal_tests(annotated, metrics, min_class_n):
    """Kruskal-Wallis across MoA classes, per metric and subset.

    Epsilon-squared ((H - k + 1) / (n - k)) is reported as the effect size;
    classes with fewer than ``min_class_n`` drugs are excluded.
    """
    rows = []
    for subset in SUBSETS:
        frame = subset_frame(annotated, subset)
        counts = frame.groupby("moa_class").size()
        kept = [name for name in counts.index if counts[name] >= min_class_n]
        for metric in metrics:
            groups = [
                frame.loc[frame["moa_class"] == name, metric].to_numpy()
                for name in kept
            ]
            if len(groups) < 2:
                rows.append(
                    {
                        "subset": subset,
                        "metric": metric,
                        "n_classes": len(groups),
                        "n_drugs": int(sum(len(g) for g in groups)),
                        "H": np.nan,
                        "p_value": np.nan,
                        "epsilon_squared": np.nan,
                    }
                )
                continue
            result = kruskal(*groups)
            n_drugs = int(sum(len(group) for group in groups))
            n_classes = len(groups)
            epsilon_squared = (result.statistic - n_classes + 1) / (n_drugs - n_classes)
            rows.append(
                {
                    "subset": subset,
                    "metric": metric,
                    "n_classes": n_classes,
                    "n_drugs": n_drugs,
                    "H": float(result.statistic),
                    "p_value": float(result.pvalue),
                    "epsilon_squared": float(max(epsilon_squared, 0.0)),
                }
            )
    return pd.DataFrame(rows)


def pairwise_mwu(annotated, metrics, min_class_n):
    """Pairwise Mann-Whitney U between MoA classes, per metric and subset.

    Raw p-values get Benjamini-Hochberg correction within each
    (subset, metric) family; the rank-biserial effect size is signed so that
    positive values mean class_1 tends to score higher than class_2.
    """
    rows = []
    for subset in SUBSETS:
        frame = subset_frame(annotated, subset)
        counts = frame.groupby("moa_class").size()
        kept = sorted([name for name in counts.index if counts[name] >= min_class_n])
        for metric in metrics:
            family = []
            for i, class_1 in enumerate(kept):
                values_1 = frame.loc[frame["moa_class"] == class_1, metric].to_numpy()
                for class_2 in kept[i + 1 :]:
                    values_2 = frame.loc[
                        frame["moa_class"] == class_2, metric
                    ].to_numpy()
                    result = mannwhitneyu(values_1, values_2, alternative="two-sided")
                    u = float(result.statistic)
                    n_pairs = len(values_1) * len(values_2)
                    family.append(
                        {
                            "subset": subset,
                            "metric": metric,
                            "class_1": class_1,
                            "class_2": class_2,
                            "n_1": len(values_1),
                            "n_2": len(values_2),
                            "mean_1": float(np.mean(values_1)),
                            "mean_2": float(np.mean(values_2)),
                            "U": u,
                            "p_value": float(result.pvalue),
                            "rank_biserial": 2.0 * u / n_pairs - 1.0,
                        }
                    )
            if family:
                adjusted = benjamini_hochberg([row["p_value"] for row in family])
                for row, p_adj in zip(family, adjusted):
                    row["p_fdr"] = float(p_adj)
                rows.extend(family)
    return pd.DataFrame(rows)


def class_order(annotated):
    """Class keys sorted by median Pearson (ascending - the interesting axis)."""
    medians = subset_frame(annotated, "all").groupby("moa_class")["pearson"].median()
    return medians.sort_values().index.tolist()


def class_colors(order):
    """Viridis-derived colour per class (same palette family as paper_style)."""
    return {
        name: plt.cm.viridis(position)
        for name, position in zip(order, np.linspace(0.1, 0.9, len(order)))
    }


def plot_class_violins(annotated, method, output_dir):
    """Violin panels per metric, one violin per MoA class.

    Points are overlaid with the data-regime marker so the high-/low-data
    composition of each class stays visible.
    """
    order = class_order(annotated)
    colors = class_colors(order)
    frame = subset_frame(annotated, "all")

    fig, axes = plt.subplots(1, len(METRICS), figsize=(4.2 * len(METRICS), 4.5))
    for ax, metric in zip(axes, METRICS):
        groups = [
            frame.loc[frame["moa_class"] == name, metric].to_numpy() for name in order
        ]
        parts = ax.violinplot(
            groups, positions=range(1, len(order) + 1), showmedians=True
        )
        for body, name in zip(parts["bodies"], order):
            body.set_facecolor(colors[name])
            body.set_alpha(0.7)
            body.set_edgecolor("black")
            body.set_linewidth(0.5)
        for position, (name, values) in enumerate(zip(order, groups), start=1):
            subset_rows = frame.loc[frame["moa_class"] == name]
            for category, marker in CATEGORY_MARKERS.items():
                mask = subset_rows["category"] == category
                if not mask.any():
                    continue
                jitter = np.random.default_rng(position).normal(0.0, 0.04, mask.sum())
                ax.scatter(
                    np.full(mask.sum(), position) + jitter,
                    subset_rows.loc[mask, metric],
                    marker=marker,
                    s=14,
                    color=colors[name],
                    edgecolors="black",
                    linewidths=0.4,
                    zorder=3,
                )
        ax.set_xticks(range(1, len(order) + 1))
        ax.set_xticklabels(
            [CLASS_LABELS[name] for name in order], rotation=60, ha="right", fontsize=8
        )
        for key in ("cmeans", "cmins", "cmaxes", "cbars", "cmedians"):
            if key in parts:
                parts[key].set_color("black")
                parts[key].set_linewidth(0.8)
        ax.set_ylabel(METRIC_LABELS[metric], fontsize=9, fontweight="bold")
        ax.set_title(METRIC_LABELS[metric], fontsize=10, fontweight="bold")
        style_axes(ax)

    handles = [
        plt.Line2D(
            [0],
            [0],
            marker=marker,
            color="w",
            markerfacecolor="gray",
            markeredgecolor="black",
            markersize=8,
            label=category,
        )
        for category, marker in CATEGORY_MARKERS.items()
    ]
    axes[-1].legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        fontsize=8,
        title="Data regime",
        borderaxespad=0.0,
    )
    fig.suptitle(
        f"Per-drug prediction quality by MoA class \u2014 {method}",
        fontsize=11,
        fontweight="bold",
    )
    fig.tight_layout()
    save_fig(fig, output_dir, "moa_class_violins")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--per-drug-csv", default=PER_DRUG_METRICS_CSV)
    parser.add_argument("--moa-csv", default=MOA_CSV)
    parser.add_argument(
        "--method",
        default="eppt",
        help="Method rows to analyse from --per-drug-csv (default: eppt)",
    )
    parser.add_argument(
        "--deg-mode",
        choices=["topk", "threshold"],
        default="topk",
        help="DEG setting family to keep from --per-drug-csv (default: topk)",
    )
    parser.add_argument(
        "--deg-cutoff",
        type=float,
        default=500.0,
        help="deg_cutoff value to keep for --deg-mode topk (default: 500)",
    )
    parser.add_argument(
        "--min-class-n",
        type=int,
        default=3,
        help="Min drugs per MoA class for statistical tests (default: 3)",
    )
    parser.add_argument(
        "--min-cells",
        type=int,
        default=0,
        help="Drop drugs with fewer test cells before analysis (0 = keep all)",
    )
    parser.add_argument(
        "--skip-unannotated",
        action="store_true",
        help="Drop drugs missing from the MoA table instead of raising",
    )
    parser.add_argument("--output-dir", default=OUTPUT_DIR)
    return parser.parse_args()


def main():
    args = parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    print("Loading per-drug metrics...")
    metrics = load_per_drug_metrics(
        args.per_drug_csv, args.method, args.deg_mode, args.deg_cutoff
    )
    print(f"  {len(metrics)} per-drug rows for method {args.method!r}")

    if args.min_cells:
        kept = metrics[metrics["n_cells"] >= args.min_cells]
        print(
            f"  Dropping {len(metrics) - len(kept)} drugs with < {args.min_cells} cells"
        )
        metrics = kept
    low_n = sorted(metrics.loc[metrics["n_cells"] < 20, "drug"].tolist())
    if low_n:
        print(f"  WARNING: {len(low_n)} drugs with < 20 test cells: {low_n}")

    print("Loading MoA table...")
    moa = load_moa_table(args.moa_csv)
    annotated = annotate_metrics(metrics, moa, args.skip_unannotated)

    annotated_path = output_dir / "moa_per_drug_annotated.csv"
    annotated.to_csv(annotated_path, index=False)
    print(f"  Saved {annotated_path}")

    # ── Per-class summary ─────────────────────────────────────────────
    print("\nPer-class summary (subset 'all', sorted by median Pearson):")
    summary = summarise_classes(annotated, args.min_class_n)
    summary_path = output_dir / "moa_class_summary.csv"
    summary.to_csv(summary_path, index=False)
    print(f"  Saved {summary_path}")
    for _, row in (
        summary[summary["subset"] == "all"].sort_values("pearson_median").iterrows()
    ):
        print(
            f"  {row['class_label']:28s} n={int(row['n_drugs']):2d}  "
            f"Pearson={row['pearson_mean']:.3f} (med {row['pearson_median']:.3f})  "
            f"Spearman={row['spearman_mean']:.3f}  "
            f"DEG r={row['deg_pearson_mean']:+.3f}  "
        )

    # ── Kruskal-Wallis ────────────────────────────────────────────────
    kw = kruskal_tests(annotated, METRICS, args.min_class_n)
    kw_path = output_dir / "moa_kw_tests.csv"
    kw.to_csv(kw_path, index=False)
    print(f"\nKruskal-Wallis across MoA classes (saved {kw_path}):")
    for _, row in kw.iterrows():
        if np.isnan(row["p_value"]):
            print(f"  {row['subset']:10s} {row['metric']:22s} skipped (< 2 classes)")
            continue
        print(
            f"  {row['subset']:10s} {row['metric']:22s} "
            f"H={row['H']:.2f}  p={row['p_value']:.3g}  "
            f"eps2={row['epsilon_squared']:.3f}"
        )

    # ── Pairwise Mann-Whitney U ───────────────────────────────────────
    pairwise = pairwise_mwu(annotated, METRICS, args.min_class_n)
    pairwise_path = output_dir / "moa_pairwise_mwu.csv"
    pairwise.to_csv(pairwise_path, index=False)
    significant = pairwise[pairwise["p_fdr"] < 0.05]
    print(
        f"\nPairwise Mann-Whitney U (saved {pairwise_path}): "
        f"{len(significant)}/{len(pairwise)} pairs FDR-significant"
    )
    for _, row in significant.sort_values("p_fdr").iterrows():
        print(
            f"  {row['subset']:10s} {row['metric']:22s} "
            f"{CLASS_LABELS[row['class_1']]} vs {CLASS_LABELS[row['class_2']]}  "
            f"delta_mean={row['mean_1'] - row['mean_2']:+.3f}  "
            f"rank-biserial={row['rank_biserial']:+.2f}  p_fdr={row['p_fdr']:.3g}"
        )

    # ── Figures ───────────────────────────────────────────────────────
    print("\nGenerating figures...")
    plot_class_violins(annotated, args.method, output_dir)

    # ── JSON summary ──────────────────────────────────────────────────
    summary_json = {
        "per_drug_csv": args.per_drug_csv,
        "method": args.method,
        "deg_mode": args.deg_mode,
        "deg_cutoff": args.deg_cutoff,
        "n_drugs": int(len(annotated)),
        "metrics": {},
    }
    for _, row in kw.iterrows():
        summary_json["metrics"].setdefault(row["metric"], {})[row["subset"]] = {
            "H": None if np.isnan(row["H"]) else float(row["H"]),
            "p_value": None if np.isnan(row["p_value"]) else float(row["p_value"]),
            "epsilon_squared": (
                None
                if np.isnan(row["epsilon_squared"])
                else float(row["epsilon_squared"])
            ),
            "class_means": {
                name: float(
                    subset_frame(annotated, row["subset"])
                    .loc[
                        subset_frame(annotated, row["subset"])["moa_class"] == name,
                        row["metric"],
                    ]
                    .mean()
                )
                for name in class_order(annotated)
                if (subset_frame(annotated, row["subset"])["moa_class"] == name).sum()
                >= args.min_class_n
            },
        }
    json_path = output_dir / "moa_stratification_summary.json"
    with open(json_path, "w") as handle:
        json.dump(summary_json, handle, indent=2)
    print(f"  Saved {json_path}")
    print(f"\nAll outputs saved to {output_dir}/")


if __name__ == "__main__":
    main()
