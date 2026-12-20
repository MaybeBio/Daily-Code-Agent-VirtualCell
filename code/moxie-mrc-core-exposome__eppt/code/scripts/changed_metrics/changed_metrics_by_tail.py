"""Tail-split changed-gene metrics from raw per-cell x per-gene LFC tables.

Companion to ``recompute_changed_metrics.py``: same inputs (the ``--gene-table
all`` parquet dumps) and the same per-cell changed-gene definition
(``|true LFC| > thresh``, thresh = 1), but the changed-gene Huber is split by
the SIGN of the true effect:

* ``changed_huber_up``   -- Huber (delta = 1) averaged over the cell's +ve-tail
  changed genes (true LFC > +thresh); NaN when the cell has none.
* ``changed_huber_down`` -- same for the -ve tail (true LFC < -thresh).

``changed_spearman`` / ``changed_pearson`` (pooled over both tails) are
identical to ``recompute_changed_metrics.py`` (per-cell, >= 3 changed genes,
pred-variance guard); their per-tail twins are included as extras.

Per-cell metrics are averaged over cells within each (drug x cell line) group,
then averaged over groups and drugs -- the output CSV has exactly one row per
method.  The printed scoreboard additionally shows mean+-std over drugs.  Note
the pooled Huber mean is tail-count weighted; the up/down columns are not (each
tail is averaged over the cells that have genes in it).

Input files: ``{fold}__{method}.parquet`` with ``true_LFC_{gene}`` /
``pred_LFC_{gene}`` columns (plus ``method``/``perturbation``/``cell_line``).
Output: one row per method CSV (mean and std over drugs x cell lines for
every metric), plus the printed scoreboard.

Usage
-----
    python scripts/model_result_comparison/changed_metrics_by_tail.py \\
        --gene-dir model_output/baseline_comparison/per_cell_gene_lfc \\
        --out /path/to/changed_tail_metrics.csv
"""

import argparse
import glob
import os
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

try:
    from scipy.stats import rankdata
except ImportError:  # pragma: no cover - scipy is a hard dep of the repo
    rankdata = None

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

# Output metric columns, shared by per-file aggregation and scoreboards.
TAIL_COUNT_COLUMNS = ("n_test_changed_down", "n_test_changed_up")
TAIL_HUBER_COLUMNS = ("changed_huber_down", "changed_huber_up")
TAIL_SPEARMAN_COLUMNS = ("changed_spearman_down", "changed_spearman_up")
TAIL_PEARSON_COLUMNS = ("changed_pearson_down", "changed_pearson_up")
POOLED_CORRELATION_COLUMNS = ("changed_spearman", "changed_pearson")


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


def _row_ranks(a):
    """Tie-aware average ranks along axis 1 (scipy, pandas fallback)."""
    if rankdata is not None:
        try:
            return rankdata(a, axis=1)
        except TypeError:
            pass
    return pd.DataFrame(a).rank(axis=1).to_numpy()


def _corr_rows(a, b):
    """Row-wise Pearson r between [n, k] `a` and [k] `b`; NaN where undefined
    (zero variance on either side)."""
    b = np.asarray(b, dtype=np.float64)
    ac = a - a.mean(axis=1, keepdims=True)
    bc = b - b.mean()
    num = ac @ bc
    den = np.sqrt((ac * ac).sum(axis=1).astype(np.float64) * float(bc @ bc))
    out = np.full(a.shape[0], np.nan)
    ok = den > 0
    out[ok] = num[ok] / den[ok]
    return out


def _tail_corr(P, t, mask):
    """Per-cell Spearman/Pearson over one gene mask; NaN unless >= 3 genes."""
    n = P.shape[0]
    if int(mask.sum()) < 3:
        return np.full(n, np.nan), np.full(n, np.nan)
    Pm = P[:, mask]
    tm = t[mask].astype(np.float64)
    spearman = _corr_rows(_row_ranks(Pm), _row_ranks(tm[None, :])[0])
    pearson = _corr_rows(Pm, tm)
    return spearman, pearson


def cell_tail_metrics(true, pred, keys, thresh=1.0):
    """Per-cell tail-split metrics for one [n_cells, n_genes] pair.

    Returns dict of per-cell arrays: n_changed_up/down, changed_huber_up/down
    (NaN when the cell has no genes in that tail), changed_huber (pooled, 0.0
    when no changed genes -- exactly recompute_changed_metrics semantics),
    changed_spearman/changed_pearson (pooled) and their up/down twins.
    """
    n = true.shape[0]
    if keys is None:
        key_arr = np.array(["all"] * n, dtype=object)
    else:
        key_arr = np.asarray(keys, dtype=object)

    hub_up = np.full(n, np.nan)
    hub_dn = np.full(n, np.nan)
    hub_chg = np.zeros(n)  # recompute semantics: 0.0 when no changed genes
    n_up_arr = np.zeros(n)
    n_dn_arr = np.zeros(n)
    sp = np.full(n, np.nan)
    pe = np.full(n, np.nan)
    sp_up = np.full(n, np.nan)
    sp_dn = np.full(n, np.nan)
    pe_up = np.full(n, np.nan)
    pe_dn = np.full(n, np.nan)

    for g in pd.unique(key_arr):
        idx = np.flatnonzero(key_arr == g)
        t_rows = true[idx]
        if not np.array_equal(t_rows, np.broadcast_to(t_rows[:1], t_rows.shape)):
            raise ValueError(
                f"true rows differ within group {g!r} -- expected one shared "
                "pseudobulk LFC row per (perturbation, cell_line) group"
            )
        t = t_rows[0]
        P = pred[idx]

        up = t > thresh
        dn = t < -thresh
        chg = up | dn
        n_up, n_dn, n_chg = int(up.sum()), int(dn.sum()), int(chg.sum())
        n_up_arr[idx] = n_up
        n_dn_arr[idx] = n_dn

        # Huber (delta = 1) per element, then per-tail means over changed genes.
        d = P - t
        absd = np.abs(d)
        hub = np.where(absd <= 1.0, 0.5 * d * d, absd - 0.5)
        del d, absd
        if n_up > 0:
            hub_up[idx] = hub[:, up].mean(axis=1)
        if n_dn > 0:
            hub_dn[idx] = hub[:, dn].mean(axis=1)
        if n_chg > 0:
            hub_chg[idx] = hub[:, chg].sum(axis=1) / n_chg
        del hub

        sp[idx], pe[idx] = _tail_corr(P, t, chg)
        sp_up[idx], pe_up[idx] = _tail_corr(P, t, up)
        sp_dn[idx], pe_dn[idx] = _tail_corr(P, t, dn)
        del P

    return {
        "n_test_changed_up": n_up_arr,
        "n_test_changed_down": n_dn_arr,
        "changed_huber_up": hub_up,
        "changed_huber_down": hub_dn,
        "changed_huber": hub_chg,
        "changed_spearman": sp,
        "changed_pearson": pe,
        "changed_spearman_up": sp_up,
        "changed_spearman_down": sp_dn,
        "changed_pearson_up": pe_up,
        "changed_pearson_down": pe_dn,
    }


def _nanmean(x):
    return float(np.nanmean(x)) if np.isfinite(x).any() else float("nan")


def recompute_file(path):
    """Aggregate per-cell metrics for one {fold}__{method}.parquet.

    Each metric is averaged over cells within a (drug x cell line) group, then
    over groups -- equal weight per drug x cell type, no cell-count weighting.
    """
    stem = os.path.basename(path)[: -len(".parquet")]
    fold, method = stem.split("__", 1)
    true, pred, keys = load_true_pred(path)
    cells = cell_tail_metrics(true, pred, keys)
    key_arr = np.asarray(
        keys if keys is not None else ["all"] * true.shape[0], dtype=object
    )
    groups = pd.unique(key_arr)
    row = {"fold": fold, "method": method, "total_n_test_cells": int(true.shape[0])}
    for col, arr in cells.items():
        if col in TAIL_COUNT_COLUMNS:
            row[col] = float(arr.mean())
        else:
            g_means = [_nanmean(arr[key_arr == g]) for g in groups]
            row[col] = _nanmean(np.asarray(g_means))
    return stem, row


def print_scoreboard(out):
    """Mean+-std over folds (drugs) for each method."""
    methods = [m for m in METHOD_ORDER if m in set(out["method"])]
    methods += sorted(set(out["method"]) - set(methods))

    def ms(d, col):
        return f"{d[col].mean():.3f}±{d[col].std(ddof=0):.3f}"

    print("\n=== TAIL-SPLIT CHANGED-GENE METRICS (mean±std over drugs) ===")
    print(
        f"  {'Method':14s} {'Huber(-tail)':>15s} {'Huber(+tail)':>15s}"
        f" {'rho(chg)':>13s} {'r(chg)':>13s}"
    )
    for m in methods:
        d = out[out["method"] == m]
        print(
            f"  {m:14s} {ms(d, TAIL_HUBER_COLUMNS[0]):>15s} {ms(d, TAIL_HUBER_COLUMNS[1]):>15s}"
            f" {ms(d, POOLED_CORRELATION_COLUMNS[0]):>13s} {ms(d, POOLED_CORRELATION_COLUMNS[1]):>13s}"
        )

    print("\n--- per-tail correlations and tail sizes (per drug) ---")
    print(
        f"  {'Method':14s} {'rho(-tail)':>13s} {'rho(+tail)':>13s}"
        f" {'r(-tail)':>13s} {'r(+tail)':>13s} {'n(-tail)':>10s} {'n(+tail)':>10s}"
    )
    for m in methods:
        d = out[out["method"] == m]
        print(
            f"  {m:14s} {ms(d, TAIL_SPEARMAN_COLUMNS[0]):>13s} {ms(d, TAIL_SPEARMAN_COLUMNS[1]):>13s}"
            f" {ms(d, TAIL_PEARSON_COLUMNS[0]):>13s} {ms(d, TAIL_PEARSON_COLUMNS[1]):>13s}"
            f" {d[TAIL_COUNT_COLUMNS[0]].mean():>10.1f} {d[TAIL_COUNT_COLUMNS[1]].mean():>10.1f}"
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
        help="Output CSV (default: changed_tail_metrics.csv in --out-dir)",
    )
    parser.add_argument(
        "--thresh",
        type=float,
        default=1.0,
        help="|true LFC| threshold for changed genes (default 1.0)",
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
    out_csv = args.out or os.path.join(args.out_dir, "changed_tail_metrics.csv")

    rows_by_stem = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(recompute_file, p): p for p in files}
        for fut in as_completed(futures):
            stem, row = fut.result()
            rows_by_stem[stem] = row
            print(
                f"done {stem}: huber_dn={row['changed_huber_down']:.4f} "
                f"huber_up={row['changed_huber_up']:.4f} "
                f"rho={row['changed_spearman']:.4f} r={row['changed_pearson']:.4f}",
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
    metric_cols = [
        c for c in out.columns if c not in ("fold", "method", "total_n_test_cells")
    ]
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
    agg["total_n_test_cells"] = grp["total_n_test_cells"].sum().loc[methods].to_numpy()
    agg = agg[
        ["method", "n_drugs", "total_n_test_cells"]
        + [c for col in metric_cols for c in (col, col + "_std")]
    ]
    agg.to_csv(out_csv, index=False)
    print(f"\nsaved (one row per method, mean±std over drugs): {out_csv}")


if __name__ == "__main__":
    main()
