#!/usr/bin/env python
"""Summarize the metrics across subsample sizes."""

import argparse
import glob
import os
import re

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PARTIALS_DIR = os.path.join(HERE, "summary_partials")
DATA_DIR = os.path.join(HERE, "data")
OUT_DIR = os.path.join(HERE, "results", "subsample_sweep")

GO_METRICS = ["go_auroc", "go_auprc", "go_auprc_fold", "go_precision_all_edges",
              "go03_auroc", "go03_auprc", "go03_auprc_fold"]
DE_METRICS = ["support_rate", "enrich_sig_rate", "supported_reg", "validated_edges"]
OTHER_METRICS = ["actual_density"]
PLOT_METRICS = ["go_auroc", "go_auprc_fold", "go03_auroc", "support_rate",
                "enrich_sig_rate", "actual_density"]

# file prefix in the subsample dir -> the pert_val source names it feeds
MODEL_FILES = {
    "scgpt": ("scGPT_ctx", "scGPT_attn"),
    "geneformer": ("Geneformer_ctx", "Geneformer_attn"),
    "scfoundation": ("scFoundation_ctx", "scFoundation_attn"),
    "genecompass": ("GeneCompass_ctx", "GeneCompass_attn"),
    "regformer": ("RegFormer_ctx", None),
    "scprint": ("scPRINT_ctx", "scPRINT_attn"),
}
MIN_PAIR_CELLS = 10   # mirrors pert_val.py; a pair below this is zeroed there


def load_partials():
    paths = sorted(glob.glob(os.path.join(PARTIALS_DIR, "*_n[0-9]*.csv")))
    paths = [p for p in paths if re.search(r"_n\d+\.csv$", os.path.basename(p))]
    parts = []
    for p in paths:
        if os.path.getsize(p) <= 1:
            continue
        df = pd.read_csv(p)
        if df.empty:
            continue
        if "subsample_cells" not in df.columns:
            # partial from before the column existed; recover N from the filename
            df["subsample_cells"] = int(re.search(r"_n(\d+)\.csv$", os.path.basename(p)).group(1))
        parts.append(df)
    if not parts:
        raise SystemExit(f"No *_n<N>.csv partials in {PARTIALS_DIR}/ — "
                         "run pert_val.py --subsample=<N> first.")
    df = pd.concat(parts, ignore_index=True)
    df["subsample_cells"] = df["subsample_cells"].astype(int)
    return df


def summarise(df):
    """Metric means over datasets, GO and DE metrics collapsed on their own axes."""
    keys = ["method", "subsample_cells", "target_density"]
    go_cols = [c for c in GO_METRICS + OTHER_METRICS if c in df.columns]
    de_cols = [c for c in DE_METRICS if c in df.columns]

    # GO rows repeat once per de_test; take one per (dataset, method, N, density)
    go_src = df.drop_duplicates(subset=["dataset"] + keys)
    de_src = df[df["de_test"] != "none"] if "de_test" in df.columns else df

    def agg(src, cols, extra_keys=()):
        gk = list(extra_keys) + keys
        if not cols:
            return pd.DataFrame(columns=gk)
        g = src.groupby(gk, dropna=False)
        out = g[cols].mean()
        out["n_datasets"] = g.size()
        return out.reset_index()

    by_method = agg(go_src, go_cols).merge(
        agg(de_src, de_cols), on=keys, how="outer", suffixes=("", "_de"))
    by_dataset = agg(go_src, go_cols, ("dataset",)).merge(
        agg(de_src, de_cols, ("dataset",)), on=["dataset"] + keys, how="outer",
        suffixes=("", "_de"))
    return by_method.sort_values(keys), by_dataset.sort_values(["dataset"] + keys)


def coverage_row(dataset, model, n_cells):
    """What the model actually resolved at this size, read off its npz artifacts."""
    d = os.path.join(DATA_DIR, dataset, f"subsample_{n_cells}")
    row = {"dataset": dataset, "model": model, "subsample_cells": n_cells}

    hid = os.path.join(d, f"{model}_hidden_states.npz")
    if os.path.exists(hid):
        z = np.load(hid, allow_pickle=True)
        obs = (np.asarray(z["observed"], dtype=bool) if "observed" in z.files
               else np.asarray(z["gene_cells"]) > 0 if "gene_cells" in z.files
               else None)
        n_axis = len(z["genes"]) if "genes" in z.files else np.nan
        row["hidden_axis_genes"] = n_axis
        row["hidden_observed_genes"] = int(obs.sum()) if obs is not None else np.nan
        if "gene_cells" in z.files:
            gc = np.asarray(z["gene_cells"], dtype=float)
            row["median_gene_cells"] = float(np.median(gc[gc > 0])) if (gc > 0).any() else 0.0

    att = os.path.join(d, f"{model}_attention.npz")
    if os.path.exists(att):
        z = np.load(att, allow_pickle=True)
        row["attn_axis_genes"] = len(z["genes"]) if "genes" in z.files else np.nan
        if "pair_cells" in z.files:
            pc = np.asarray(z["pair_cells"], dtype=float)
            iu = np.triu_indices_from(pc, k=1)
            vals = pc[iu]
            row["median_pair_cells"] = float(np.median(vals))
            row["frac_pairs_over_floor"] = float((vals >= MIN_PAIR_CELLS).mean())
    return row


def build_coverage(df):
    rows = []
    for dataset in sorted(df["dataset"].unique()):
        for n_cells in sorted(df["subsample_cells"].unique()):
            for model in MODEL_FILES:
                r = coverage_row(dataset, model, int(n_cells))
                if len(r) > 3:          # something was actually on disk
                    rows.append(r)
    return pd.DataFrame(rows)


def plot(by_method, out_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    densities = sorted(by_method["target_density"].dropna().unique())
    methods = sorted(by_method["method"].unique())
    colors = plt.get_cmap("tab20")(np.linspace(0, 1, max(len(methods), 2)))

    for metric in PLOT_METRICS:
        if metric not in by_method.columns or by_method[metric].isna().all():
            continue
        fig, axes = plt.subplots(1, len(densities), figsize=(4.2 * len(densities), 3.8),
                                 sharey=True, squeeze=False)
        for ax, td in zip(axes[0], densities):
            sub = by_method[by_method["target_density"] == td]
            for color, m in zip(colors, methods):
                s = sub[sub["method"] == m].sort_values("subsample_cells")
                if s.empty or s[metric].isna().all():
                    continue
                ax.plot(s["subsample_cells"], s[metric], marker="o", ms=4,
                        lw=1.4, color=color, label=m)
            ax.set_xscale("log")
            ax.set_xticks(sorted(by_method["subsample_cells"].unique()))
            ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
            ax.set_xlabel("cells in subsample")
            ax.set_title(f"target density {td:g}")
            ax.grid(alpha=0.3)
            if metric == "go_auroc":
                ax.axhline(0.5, color="k", ls=":", lw=1)
        axes[0][0].set_ylabel(metric)
        axes[0][-1].legend(fontsize=7, ncol=1, bbox_to_anchor=(1.02, 1), loc="upper left")
        fig.suptitle(f"{metric} vs subsample size (mean over datasets)")
        fig.tight_layout()
        path = os.path.join(fig_dir, f"{metric}_vs_n.png")
        fig.savefig(path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  {path}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-coverage", action="store_true",
                    help="skip the npz scan (the slow part on a full ladder)")
    ap.add_argument("--no-figures", action="store_true")
    ap.add_argument("--out", default=OUT_DIR)
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    df = load_partials()
    sizes = sorted(df["subsample_cells"].unique())
    print(f"{len(df)} rows over sizes {sizes}, "
          f"{df['dataset'].nunique()} datasets, {df['method'].nunique()} methods")

    df.to_csv(os.path.join(args.out, "sweep_long.csv"), index=False)
    by_method, by_dataset = summarise(df)
    by_method.to_csv(os.path.join(args.out, "sweep_by_method.csv"), index=False)
    by_dataset.to_csv(os.path.join(args.out, "sweep_by_dataset.csv"), index=False)
    print(f"wrote sweep_long.csv, sweep_by_method.csv, sweep_by_dataset.csv -> {args.out}")

    if not args.no_coverage:
        cov = build_coverage(df)
        cov.to_csv(os.path.join(args.out, "coverage.csv"), index=False)
        print(f"wrote coverage.csv ({len(cov)} rows)")

    if not args.no_figures:
        plot(by_method, args.out)

    # the headline read: each method's best size by mean GO AUROC at each density
    if "go_auroc" in by_method.columns:
        best = (by_method.dropna(subset=["go_auroc"])
                .sort_values("go_auroc", ascending=False)
                .groupby(["method", "target_density"], as_index=False).first()
                [["method", "target_density", "subsample_cells", "go_auroc"]])
        print("\nBest subsample size per method (mean go_auroc):")
        print(best.sort_values(["target_density", "go_auroc"], ascending=[True, False])
              .to_string(index=False))


if __name__ == "__main__":
    main()
