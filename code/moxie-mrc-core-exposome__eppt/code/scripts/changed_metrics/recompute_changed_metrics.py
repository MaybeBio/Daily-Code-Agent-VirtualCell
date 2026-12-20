"""Recompute per-cell changed-gene metrics from raw per-cell x per-gene LFC tables.

The compare scripts can dump raw ``[n_cells x n_genes]`` true/pred LFC parquet
tables (``--gene-table all``).  This script derives the per-cell changed-gene
metrics from those tables WITHOUT re-running a comparison:

* ``changed_huber``    -- Huber loss (delta=1) averaged over the cell's changed
  genes (|true LFC| > 1); 0.0 when the cell has no changed genes.
* ``changed_spearman`` -- Spearman(pred, true) over the cell's changed genes;
  NaN unless >= 3 changed genes and pred varies.
* ``changed_pearson``  -- Pearson(pred, true) over the same genes; NaN unless
  >= 3 changed genes and both sides vary.

``changed_huber`` and ``changed_spearman`` match ``evaluate_predictions`` in
``compare_loso_baselines.py`` exactly; ``changed_pearson`` is the Pearson twin
of ``changed_spearman`` (new here -- the compare scripts do not produce it).
All-gene per-cell Huber is recomputed too, as a provenance cross-check against
the run's own summary CSV.

Input files: ``{fold}__{method}.parquet`` with ``true_LFC_{gene}`` /
``pred_LFC_{gene}`` columns (plus ``method``/``perturbation``/``cell_line``).
Output: one row per fold x method, a printed mean±std scoreboard, and — from
the run's ``lodo_per_drug_metrics.csv`` — a rebuilt ``lodo_scoreboard.csv``
(``huber``/``changed_huber`` overridden with the values recomputed here).
The rebuild mirrors ``build_scoreboard`` in ``compare_lodo_baselines.py``
(same keys — Huber / changed-Huber mean±std per method — same row order,
NaN-dropping means).

Usage
-----
    # defaults: main per_cell_gene_lfc/ (+ lodo_specified/ override when it
    # has tables), and the run's V5 lodo_per_drug_metrics.csv as the
    # scoreboard source / lodo_scoreboard.csv as the rebuild target:
    python scripts/model_result_comparison/recompute_changed_metrics.py

    python scripts/model_result_comparison/recompute_changed_metrics.py \
        --gene-dir model_output/baseline_comparison/per_cell_gene_lfc \
        --per-drug-csv /path/to/lodo_per_drug_metrics.csv \
        --out /path/to/changed_metrics_recomputed.csv

    # -j/--workers N: parallel table recompute (default: min(4, CPUs);
    # 1 = sequential). Each worker holds one table's matrices in RAM.
"""

import argparse
import glob
import os
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from scipy.stats import rankdata

# Print order for the scoreboard; unknown methods are appended sorted.
METHOD_ORDER = (
    "eppt",
    "no_change",
    "context_mean",
    "scgpt_knn",
    "pca_knn",
    "random_knn",
    "string_gnn",
)

DEFAULT_GENE_DIR = "model_output/baseline_comparison/per_cell_gene_lfc"
# Separate `--drugs Decitabine` run: its gene tables (when present) take
# precedence over DEFAULT_GENE_DIR for the same fold x method.
SPECIFIED_GENE_DIR = "model_output/baseline_comparison/lodo_specified/per_cell_gene_lfc"
# Canonical per-drug CSV of the 20261020 run (the hand-updated copy that
# already includes the re-run Decitabine rows) — defines the scoreboard's
# folds; lodo_scoreboard.csv is written next to it.
V5_LODO_DIR = "path/to/lodo"
DEFAULT_PER_DRUG_CSV = os.path.join(V5_LODO_DIR, "lodo_per_drug_metrics.csv")


def load_true_pred(path):
    """Load the (true, pred) float32 matrices from one gene-table parquet."""
    df = pd.read_parquet(path)
    tcols = [c for c in df.columns if c.startswith("true_LFC_")]
    pcols = [c for c in df.columns if c.startswith("pred_LFC_")]
    genes_t = [c[len("true_LFC_") :] for c in tcols]
    genes_p = [c[len("pred_LFC_") :] for c in pcols]
    if genes_t != genes_p:
        raise ValueError(f"true/pred gene order mismatch in {path}")
    true = df[tcols].to_numpy(dtype=np.float32)
    pred = df[pcols].to_numpy(dtype=np.float32)
    return true, pred


def cell_changed_metrics(true, pred, thresh=1.0):
    """Per-cell changed-gene metrics for one [n_cells, n_genes] pair.

    Returns (huber, changed_huber, changed_spearman, changed_pearson,
    n_changed), each shape [n_cells]; correlations are NaN where undefined
    (fewer than 3 changed genes, or zero variance on the scored side).
    """
    diff = pred - true
    absd = np.abs(diff)
    huber = np.where(absd <= 1.0, 0.5 * diff * diff, absd - 0.5)

    changed = np.abs(true) > thresh
    n_changed = changed.sum(axis=1)
    changed_huber = np.where(changed, huber, 0.0).sum(axis=1) / np.maximum(n_changed, 1)

    # Per-cell correlations follow the per-row pattern of
    # evaluate_predictions (changed_spearman there): rank-based Spearman with
    # a pred-variance guard, plus the Pearson twin with both-side guards.
    changed_spearman = np.full(true.shape[0], np.nan)
    changed_pearson = np.full(true.shape[0], np.nan)
    for i in range(true.shape[0]):
        m = changed[i]
        if m.sum() < 3:
            continue
        p, t = pred[i][m], true[i][m]
        if np.std(p) > 0:
            changed_spearman[i] = float(np.corrcoef(rankdata(p), rankdata(t))[0, 1])
        if np.std(p) > 0 and np.std(t) > 0:
            changed_pearson[i] = float(np.corrcoef(p, t)[0, 1])

    return (
        huber.mean(axis=1),
        changed_huber,
        changed_spearman,
        changed_pearson,
        n_changed,
    )


def recompute_file(path):
    """Aggregate all per-cell metrics for one {fold}__{method}.parquet."""
    stem = os.path.basename(path)[: -len(".parquet")]
    fold, method = stem.split("__", 1)
    true, pred = load_true_pred(path)
    huber, chg_huber, chg_spear, chg_pear, n_changed = cell_changed_metrics(true, pred)
    row = {
        "fold": fold,
        "method": method,
        "n_cells": int(true.shape[0]),
        "mean_changed_genes": float(n_changed.mean()),
        "huber": float(huber.mean()),
        "changed_huber": float(chg_huber.mean()),
        "changed_spearman": float(np.nanmean(chg_spear))
        if np.isfinite(chg_spear).any()
        else float("nan"),
        "changed_pearson": float(np.nanmean(chg_pear))
        if np.isfinite(chg_pear).any()
        else float("nan"),
    }
    return stem, row


def print_scoreboard(out):
    """Mean±std over folds for each method, changed-gene metrics side by side."""
    methods = [m for m in METHOD_ORDER if m in set(out["method"])]
    methods += sorted(set(out["method"]) - set(methods))
    print("\n=== RECOMPUTED CHANGED-GENE METRICS (mean±std over folds) ===")
    print(
        f"  {'Method':14s} {'Huber':>13s} {'Huber(chg)':>13s}"
        f" {'rho(chg)':>13s} {'r(chg)':>13s}"
    )
    for m in methods:
        d = out[out["method"] == m]

        def ms(col):
            return f"{d[col].mean():.3f}±{d[col].std(ddof=0):.3f}"

        print(
            f"  {m:14s} {ms('huber'):>13s} {ms('changed_huber'):>13s}"
            f" {ms('changed_spearman'):>13s} {ms('changed_pearson'):>13s}"
        )


def safe_name(drug: str) -> str:
    """Filesystem-safe fold name used in {fold}__{method}.parquet stems."""
    return (
        drug.strip()
        .replace("/", "_")
        .replace("?", "")
        .replace(" ", "_")
        .replace("(", "")
        .replace(")", "")[:60]
    )


def build_lodo_scoreboard(per_drug_csv, recomputed):
    """Rebuild the ``lodo_scoreboard.csv`` table from the per-drug CSV.

    Row-for-row mirror of ``build_scoreboard`` in ``compare_loso_baselines.py``
    (same keys — Huber / changed-Huber mean±std per method — ``METHOD_ORDER``
    rows, NaN-dropping means): ``huber`` and ``changed_huber`` are overridden
    with ``recomputed`` (this script's parquet-derived values), matched by
    safe fold name x method.
    """
    frame = pd.read_csv(per_drug_csv)
    rec = {
        (r["fold"], r["method"]): (r["huber"], r["changed_huber"])
        for _, r in recomputed.iterrows()
    }
    n_override = 0
    for i, row in frame.iterrows():
        key = (safe_name(str(row["drug"])), row["method"])
        if key in rec:
            frame.at[i, "huber"], frame.at[i, "changed_huber"] = rec[key]
            n_override += 1
    csv_folds = {safe_name(str(d)) for d in frame["drug"]}
    stale = sorted({fold for fold, _ in rec} - csv_folds)
    if stale:
        print(f"  note: recomputed folds absent from {per_drug_csv}: {stale}")
    print(f"  scoreboard: {n_override} fold x method Huber values taken from recompute")

    rows = frame.to_dict("records")

    def _mean(method_rows, key):
        vals = [r[key] for r in method_rows if r[key] == r[key]]  # drop NaN
        return float(np.mean(vals)) if vals else float("nan")

    def _std(method_rows, key):
        vals = [r[key] for r in method_rows if r[key] == r[key]]  # drop NaN
        return float(np.std(vals)) if vals else float("nan")

    scoreboard = []
    for name in METHOD_ORDER:
        method_rows = [r for r in rows if r["method"] == name]
        if not method_rows:
            continue
        scoreboard.append(
            {
                "method": name,
                "huber": _mean(method_rows, "huber"),
                "huber_std": _std(method_rows, "huber"),
                "changed_huber": _mean(method_rows, "changed_huber"),
                "changed_huber_std": _std(method_rows, "changed_huber"),
            }
        )
    return scoreboard


def print_lodo_scoreboard(scoreboard):
    """Console view of the rebuilt lodo_scoreboard.csv (compare_loso layout)."""
    print("\n=== REBUILT LODO SCOREBOARD (mean over folds) ===")
    print(f"  {'Method':14s}  {'Huber':>13s}  {'Huber(chg)':>13s}")
    for e in scoreboard:
        hub = f"{e['huber']:.3f}±{e['huber_std']:.3f}"
        hubc = f"{e['changed_huber']:.3f}±{e['changed_huber_std']:.3f}"
        print(f"  {e['method']:14s}  {hub:>13s}  {hubc:>13s}")
    print(
        "  (Huber/Huber(chg) = per-cell Huber mean±std over folds,"
        "\n  all genes vs true-changed genes (|LFC| > 1))"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--gene-dir",
        nargs="+",
        default=None,
        help="Director(y|ies) of {fold}__{method}.parquet gene tables (the "
        "--gene-table all output); later directories override earlier ones for "
        "the same fold x method. Default: the main per_cell_gene_lfc/ plus "
        "lodo_specified/ when it contains tables",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Output CSV (default: changed_metrics_recomputed.csv next to "
        "the first --gene-dir's parent)",
    )
    parser.add_argument(
        "--per-drug-csv",
        default=DEFAULT_PER_DRUG_CSV,
        help="Per-drug CSV that defines the scoreboard's folds (default: "
        "the run's lodo_per_drug_metrics.csv)",
    )
    parser.add_argument(
        "--scoreboard-csv",
        default=None,
        help="Where to write the rebuilt scoreboard (default: "
        "lodo_scoreboard.csv next to --per-drug-csv)",
    )
    parser.add_argument(
        "-j",
        "--workers",
        type=int,
        default=0,
        help="Parallel worker processes for the per-table recompute "
        "(0 = auto: min(4, CPU count); 1 = sequential). Each worker holds "
        "one fold's [cells x genes] true/pred matrices in RAM — lower it "
        "if memory is tight",
    )
    args = parser.parse_args()

    gene_dirs = args.gene_dir
    if gene_dirs is None:
        gene_dirs = [DEFAULT_GENE_DIR]
        if os.path.isdir(SPECIFIED_GENE_DIR):
            gene_dirs.append(SPECIFIED_GENE_DIR)
    table_paths = {}
    for gene_dir in gene_dirs:
        found = sorted(glob.glob(os.path.join(gene_dir, "*.parquet")))
        if not found:
            print(f"  note: no parquet gene tables under {gene_dir}")
        for path in found:
            stem = os.path.basename(path)[: -len(".parquet")]
            if stem in table_paths:
                print(f"  override {stem}: {path}")
            table_paths[stem] = path
    if not table_paths:
        raise SystemExit("No parquet gene tables under: " + ", ".join(gene_dirs))
    files = [table_paths[stem] for stem in sorted(table_paths)]
    out_csv = args.out or os.path.join(
        os.path.dirname(os.path.normpath(gene_dirs[0])),
        "changed_metrics_recomputed.csv",
    )

    workers = args.workers if args.workers > 0 else min(4, os.cpu_count() or 1)
    workers = max(1, min(workers, len(files)))

    def report(stem, row):
        print(
            f"done {stem}: huber={row['huber']:.4f} "
            f"changed_huber={row['changed_huber']:.4f} "
            f"changed_spearman={row['changed_spearman']:.4f} "
            f"changed_pearson={row['changed_pearson']:.4f}",
            flush=True,
        )

    results = {}
    if workers == 1:
        for path in files:
            stem, row = recompute_file(path)
            results[stem] = row
            report(stem, row)
    else:
        print(f"Recomputing {len(files)} tables with {workers} workers")
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(recompute_file, path) for path in files]
            for future in as_completed(futures):
                stem, row = future.result()
                results[stem] = row
                report(stem, row)
    # Same deterministic order as the old sequential loop (sorted stems).
    rows = [results[stem] for stem in sorted(results)]

    out = pd.DataFrame(rows)
    out.to_csv(out_csv, index=False)
    print_scoreboard(out)
    print(f"\nsaved: {out_csv}")

    # ── Official lodo_scoreboard.csv (build_scoreboard mirror) ─────────
    if not os.path.exists(args.per_drug_csv):
        print(
            f"\nNOTE: no per-drug CSV at {args.per_drug_csv} — "
            "lodo_scoreboard.csv NOT rebuilt"
        )
        return
    scoreboard = build_lodo_scoreboard(args.per_drug_csv, out)
    sb_csv = args.scoreboard_csv or os.path.join(
        os.path.dirname(os.path.normpath(args.per_drug_csv)), "lodo_scoreboard.csv"
    )
    pd.DataFrame(scoreboard).to_csv(sb_csv, index=False)
    print_lodo_scoreboard(scoreboard)
    print(f"saved: {sb_csv}")


if __name__ == "__main__":
    main()
