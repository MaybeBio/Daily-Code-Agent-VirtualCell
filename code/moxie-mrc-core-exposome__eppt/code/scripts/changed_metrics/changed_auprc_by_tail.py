"""Tail-split AUPRC of |predicted change| against the true changed-gene label.

Companion to ``changed_metrics_by_tail.py``: same inputs (the ``--gene-table
all`` parquet dumps ``{fold}__{method}.parquet`` with ``true_LFC_{gene}`` /
``pred_LFC_{gene}`` columns) and the same per-cell changed-gene definition
(``|true LFC| > thresh``, thresh = 1), but the metric is the area under the
precision-recall curve (average precision) of the score ``|pred LFC|`` -- the
magnitude of the predicted change -- against the true changed-gene label,
computed separately for the two tails of the true effect:

* ``changed_auprc_up``   -- positives = +ve-tail changed genes (true LFC >
  +thresh); NaN when the cell has no +ve-tail genes.
* ``changed_auprc_down`` -- same for the -ve tail (true LFC < -thresh).
* ``changed_auprc``      -- pooled: positives = all changed genes.

``--negatives`` chooses the negative set of each task:

* ``unchanged`` (default) -- negatives = unchanged genes (|true LFC| <=
  thresh) only; the opposite tail is left out of each twin task so that a
  correctly predicted strong DOWN gene is not scored as a false positive of
  the UP task (the score is |pred| and cannot tell directions apart).
* ``all`` -- strict one-vs-rest: negatives = every non-positive gene
  (unchanged genes + the opposite tail).

Average precision is tie-aware and matches sklearn's
``average_precision_score`` (step-wise PR integral).  A constant predictor
(``no_change``: |pred| == 0 everywhere) gives AP == prevalence exactly --
the no-skill baseline; the ``prev_*`` columns carry that baseline beside
each AP (NaN where the task has no positives, like the AP itself).

Per-cell metrics are averaged over cells within each (drug x cell line)
group, then over groups and drugs -- identical aggregation and output layout
to ``changed_metrics_by_tail.py`` (one CSV row per method with mean and std
over drugs, plus the printed scoreboard).

Input files: ``{fold}__{method}.parquet`` (the ``--gene-table all`` dumps).
Output: one row per method CSV, plus the printed scoreboard.

Usage
-----
    python scripts/model_result_comparison/changed_auprc_by_tail.py \\
        --gene-dir model_output/baseline_comparison/per_cell_gene_lfc \\
        --out /path/to/changed_auprc_tail_metrics.csv
"""

import argparse
import glob
import os
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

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


def load_true_pred(path):
    """Load (true, pred) float32 matrices and group keys from one gene table."""
    df = pd.read_parquet(path)
    tcols = [c for c in df.columns if c.startswith("true_LFC_")]
    pcols = [c for c in df.columns if c.startswith("pred_LFC_")]
    genes_t = [c[len("true_LFC_") :] for c in tcols]
    genes_p = [c[len("pred_LFC_") :] for c in pcols]
    if genes_t != genes_p:
        raise ValueError(f"true/pred gene order mismatch in {path}")
    true = df[tcols].to_numpy(dtype=np.float32)
    pred = df[pcols].to_numpy(dtype=np.float32)
    keys = None
    if "perturbation" in df.columns and "cell_line" in df.columns:
        keys = [
            f"{p}__{c}"
            for p, c in zip(df["perturbation"].astype(str), df["cell_line"].astype(str))
        ]
    return true, pred, keys


def _average_precision(scores, labels):
    """Tie-aware average precision == sklearn ``average_precision_score``.

    ``scores``: 1-D float (higher = predicted more changed).  ``labels``:
    1-D bool positives.  NaN when the task has no positives or no finite
    scores.  All-tied scores (constant predictor) give AP == prevalence.
    """
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=bool)
    fin = np.isfinite(s)
    s, y = s[fin], y[fin]
    n_pos = int(y.sum())
    if n_pos == 0 or s.size == 0:
        return float("nan")
    order = np.argsort(-s, kind="stable")
    s = s[order]
    y = y[order]
    tp = np.cumsum(y, dtype=np.float64)
    n_seen = np.arange(1, s.size + 1, dtype=np.float64)
    # one threshold per distinct score: ends of tie groups in the sorted row
    ends = np.empty(s.size, dtype=bool)
    ends[:-1] = s[:-1] != s[1:]
    ends[-1] = True
    recall = tp[ends] / n_pos
    precision = tp[ends] / n_seen[ends]
    rec_prev = np.empty_like(recall)
    rec_prev[0] = 0.0
    rec_prev[1:] = recall[:-1]
    return float(np.sum((recall - rec_prev) * precision))


def cell_tail_auprc(true, pred, keys, thresh=1.0, negatives="unchanged"):
    """Per-cell tail-split AUPRC for one [n_cells, n_genes] pair.

    Returns dict of per-cell arrays: changed_auprc_up/down/changed_auprc
    (NaN when the cell has no positives in that task), prev_changed_up/down/
    changed (the no-skill baseline for each task), n_changed_up/down.
    """
    n = true.shape[0]
    if keys is None:
        key_arr = np.array(["all"] * n, dtype=object)
    else:
        key_arr = np.asarray(keys, dtype=object)

    ap_up = np.full(n, np.nan)
    ap_dn = np.full(n, np.nan)
    ap_chg = np.full(n, np.nan)
    prev_up = np.full(n, np.nan)
    prev_dn = np.full(n, np.nan)
    prev_chg = np.full(n, np.nan)
    n_up_arr = np.zeros(n)
    n_dn_arr = np.zeros(n)

    for g in pd.unique(key_arr):
        idx = np.flatnonzero(key_arr == g)
        t_rows = true[idx]
        if not np.array_equal(t_rows, np.broadcast_to(t_rows[:1], t_rows.shape)):
            raise ValueError(
                f"true rows differ within group {g!r} -- expected one shared "
                "pseudobulk LFC row per (perturbation, cell_line) group"
            )
        t = t_rows[0]

        up = t > thresh
        dn = t < -thresh
        chg = up | dn
        unc = ~chg
        n_up_arr[idx] = int(up.sum())
        n_dn_arr[idx] = int(dn.sum())
        if negatives == "unchanged":
            m_up, m_dn, m_chg = up | unc, dn | unc, chg | unc
        else:  # "all": strict one-vs-rest
            m_up = m_dn = m_chg = np.ones_like(up)
        y_up, y_dn, y_chg = up[m_up], dn[m_dn], chg[m_chg]
        for mask, y, ap, prev in (
            (m_up, y_up, ap_up, prev_up),
            (m_dn, y_dn, ap_dn, prev_dn),
            (m_chg, y_chg, ap_chg, prev_chg),
        ):
            if not y.any():
                continue  # AP and prevalence stay NaN (task undefined)
            prev[idx] = float(y.mean())
            P = np.abs(pred[idx][:, mask].astype(np.float64))
            for k, i in enumerate(idx):
                ap[i] = _average_precision(P[k], y)
            del P

    return {
        "n_changed_up": n_up_arr,
        "n_changed_down": n_dn_arr,
        "changed_auprc_up": ap_up,
        "changed_auprc_down": ap_dn,
        "changed_auprc": ap_chg,
        "prev_changed_up": prev_up,
        "prev_changed_down": prev_dn,
        "prev_changed": prev_chg,
    }


def _nanmean(x):
    return float(np.nanmean(x)) if np.isfinite(x).any() else float("nan")


def recompute_file(path, thresh=1.0, negatives="unchanged"):
    """Aggregate per-cell AUPRCs for one {fold}__{method}.parquet.

    Each metric is averaged over cells within a (drug x cell line) group, then
    over groups -- equal weight per drug x cell type, no cell-count weighting.
    """
    stem = os.path.basename(path)[: -len(".parquet")]
    fold, method = stem.split("__", 1)
    true, pred, keys = load_true_pred(path)
    cells = cell_tail_auprc(true, pred, keys, thresh=thresh, negatives=negatives)
    key_arr = np.asarray(
        keys if keys is not None else ["all"] * true.shape[0], dtype=object
    )
    groups = pd.unique(key_arr)
    row = {"fold": fold, "method": method, "n_cells": int(true.shape[0])}
    for col, arr in cells.items():
        g_means = [_nanmean(arr[key_arr == g]) for g in groups]
        row[col] = _nanmean(np.asarray(g_means))
    return stem, row


def print_scoreboard(out):
    """Mean+-std over folds (drugs) for each method."""
    methods = [m for m in METHOD_ORDER if m in set(out["method"])]
    methods += sorted(set(out["method"]) - set(methods))

    def ms(d, col):
        return f"{d[col].mean():.3f}±{d[col].std(ddof=0):.3f}"

    print("\n=== TAIL-SPLIT AUPRC of |pred change| (mean±std over drugs) ===")
    print(
        f"  {'Method':14s} {'AUPRC(-tail)':>15s} {'AUPRC(+tail)':>15s}"
        f" {'AUPRC(all)':>15s}"
    )
    for m in methods:
        d = out[out["method"] == m]
        print(
            f"  {m:14s} {ms(d, 'changed_auprc_down'):>15s}"
            f" {ms(d, 'changed_auprc_up'):>15s} {ms(d, 'changed_auprc'):>15s}"
        )

    print("\n--- no-skill baselines (prevalence) and tail sizes (per drug) ---")
    print(
        f"  {'Method':14s} {'prev(-tail)':>13s} {'prev(+tail)':>13s}"
        f" {'prev(all)':>13s} {'n(-tail)':>10s} {'n(+tail)':>10s}"
    )
    for m in methods:
        d = out[out["method"] == m]
        print(
            f"  {m:14s} {ms(d, 'prev_changed_down'):>13s}"
            f" {ms(d, 'prev_changed_up'):>13s} {ms(d, 'prev_changed'):>13s}"
            f" {d['n_changed_down'].mean():>10.1f} {d['n_changed_up'].mean():>10.1f}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--gene-dir",
        default="model_output/baseline_comparison/per_cell_gene_lfc",
        help="Directory of {fold}__{method}.parquet gene tables "
        "(the --gene-table all output)",
    )
    parser.add_argument(
        "--out-dir",
        default="path/to/lodo",
        help="Output directory setting",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Output CSV (default: changed_auprc_tail_metrics.csv in --out-dir)",
    )
    parser.add_argument(
        "--thresh",
        type=float,
        default=1.0,
        help="|true LFC| threshold for changed genes (default 1.0)",
    )
    parser.add_argument(
        "--negatives",
        choices=("unchanged", "all"),
        default="unchanged",
        help="Negative set per tail task: 'unchanged' = unchanged genes only "
        "(opposite tail excluded; default) or 'all' = strict one-vs-rest",
    )
    parser.add_argument(
        "--max-files",
        type=int,
        default=None,
        help="Debug: process only the first N parquet files",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=12,
        help="Parallel worker processes (default 12; each holds one parquet "
        "in memory at a time)",
    )
    args = parser.parse_args()

    files = sorted(glob.glob(os.path.join(args.gene_dir, "*.parquet")))
    if not files:
        raise SystemExit(f"No parquet gene tables under {args.gene_dir}")
    if args.max_files is not None:
        files = files[: args.max_files]
    out_csv = args.out or os.path.join(args.out_dir, "changed_auprc_tail_metrics.csv")

    rows_by_stem = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(recompute_file, p, args.thresh, args.negatives): p
            for p in files
        }
        for fut in as_completed(futures):
            stem, row = fut.result()
            rows_by_stem[stem] = row
            print(
                f"done {stem}: auprc_dn={row['changed_auprc_down']:.4f} "
                f"auprc_up={row['changed_auprc_up']:.4f} "
                f"auprc={row['changed_auprc']:.4f}",
                flush=True,
            )
    # keep CSV rows in the deterministic (sorted) file order
    rows = [rows_by_stem[os.path.basename(p)[: -len(".parquet")]] for p in files]

    out = pd.DataFrame(rows)
    print_scoreboard(out)

    # Final CSV: one row per method -- mean and std over drugs (each drug
    # already averaged with equal weight over its cell lines in recompute_file).
    # Per metric X the CSV carries ``X`` (mean over drugs) and ``X_std`` (std
    # over drugs, ddof=0 -- same convention as the printed scoreboard).
    metric_cols = [c for c in out.columns if c not in ("fold", "method", "n_cells")]
    grp = out.groupby("method")
    means = grp[metric_cols].mean()
    stds = grp[metric_cols].std(ddof=0)
    methods = [m for m in METHOD_ORDER if m in set(means.index)]
    methods += sorted(set(means.index) - set(methods))
    agg = pd.DataFrame({"method": methods})
    for col in metric_cols:
        agg[col] = means.loc[methods, col].to_numpy()
        agg[col + "_std"] = stds.loc[methods, col].to_numpy()
    agg["n_drugs"] = grp.size().loc[methods].to_numpy()
    agg["n_cells"] = grp["n_cells"].sum().loc[methods].to_numpy()
    agg = agg[
        ["method", "n_drugs", "n_cells"]
        + [c for col in metric_cols for c in (col, col + "_std")]
    ]
    agg.to_csv(out_csv, index=False)
    print(f"\nsaved (one row per method, mean±std over drugs): {out_csv}")


if __name__ == "__main__":
    main()
