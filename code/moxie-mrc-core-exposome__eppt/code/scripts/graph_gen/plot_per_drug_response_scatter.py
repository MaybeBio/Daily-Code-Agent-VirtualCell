"""Predicted-vs-true LFC plots from the raw per-cell x per-gene parquet tables.

Reads ``{drug}__{method}.parquet`` files written by the patched
compare_lodo_baselines.py / compare_loso_baselines.py (columns: method,
perturbation, cell_line + ``true_LFC_{gene}``/``pred_LFC_{gene}`` for every
gene).  For every drug two figure sets are produced:

* **Cell line** (``--plot cellline``, default): one two-panel figure PER
  DRUG x METHOD x CELL LINE — left panel: raw scatter of every cell x gene
  pair, right panel: the same points as a density hexbin.  X = true LFC
  (verified constant across the group's cells), Y = every cell's raw predicted
  LFC. Pearson/Spearman computed over the raw pairs; axis
  limits are shared across methods and cell lines within each drug so panels
  are directly comparable.
* **Hexbin** (``--plot hexbin``): one figure PER DRUG PER METHOD — x = true
  LFC, y = predicted LFC over ALL cells x genes (~15M points), annotated with
  Pearson r and Spearman rho computed on every point.
* **Scatter** (``--plot scatter``): one figure PER DRUG with ALL methods
  overlaid, one colour each — the same cells x genes points, with per-method
  Pearson/Spearman in the legend.

Axis limits are clipped to the ``--quantile`` percentile of |LFC| (points
outside the view are counted in the annotation); correlations always use the
full data.

With ``--changed`` the figures show only changed-gene pairs (|true LFC| > 1,
two-tailed — the gene-level DEG call behind ``changed_spearman`` /
``changed_pearson``) and the annotations report those correlations computed
exactly as in ``recompute_changed_metrics.py``: per cell over its changed
genes, averaged over cells.  Without the flag the original all-pair figures
are produced (no changed statistics).

With ``--regime-stats`` a per-regime statistics table (down / flat / up /
high-up true-LFC regimes: correlations, bias and Huber delta=1) is written
to ``--stats-csv`` (default ``<output-dir>/regime_stats.csv``).

Figure generation runs in parallel worker processes within each dataset
(``--workers``, default 12).

Usage::

    python scripts/graph_gen/plot_per_drug_response_scatter.py
    python scripts/graph_gen/plot_per_drug_response_scatter.py \\
        --drug Divalproex_Sodium --plot scatter
    python scripts/graph_gen/plot_per_drug_response_scatter.py --changed
"""

import argparse
import re
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import rankdata

from paper_style import resolve_methods, save_fig, style_axes

# Headless: figures are only ever saved, and pool workers are not on the GUI
# main thread (the default MacOSX backend refuses to render there).
matplotlib.use("Agg")


DEFAULT_PARQUET_DIR = "path/to/per_cell_gene_lfc"
REPO_ROOT = Path(__file__).resolve().parents[2]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--parquet-dir",
        default=DEFAULT_PARQUET_DIR,
        help="Directory of {drug}__{method}.parquet per-cell x per-gene tables",
    )
    parser.add_argument(
        "--drug",
        default=None,
        help="Restrict to one drug (file stem, e.g. Divalproex_Sodium)",
    )
    parser.add_argument(
        "--method",
        default=None,
        help="Restrict to one method key (e.g. eppt)",
    )
    parser.add_argument(
        "--plot",
        choices=("cellline", "hexbin", "scatter", "both", "all"),
        default="cellline",
        help="Figure set: 'cellline' = per drug x method x cell line two-panel "
        "figures (default), 'hexbin'/'scatter' = the original cell x gene "
        "figures, 'both' = hexbin+scatter, 'all' = everything",
    )
    parser.add_argument(
        "--cell-line",
        default=None,
        help="Cell-line figures: restrict to one cell line (e.g. MCF7)",
    )
    parser.add_argument(
        "--output-dir",
        default=str("path/to/per_drug_scatter_plots"),
        help="Directory for saved PNG and PDF plots",
    )
    parser.add_argument(
        "--quantile",
        type=float,
        default=99.5,
        help="Symmetric axis limit percentile of absolute LFC values (default: 99.5); correlations use all points",
    )
    parser.add_argument(
        "--hexbin-gridsize",
        type=int,
        default=65,
        help="Hexbin gridsize per panel (default: 65)",
    )
    parser.add_argument(
        "--regime-stats",
        action="store_true",
        help="Write per-regime (down/flat/up/high-up) correlations, bias and "
        "Huber (delta=1) to --stats-csv",
    )
    parser.add_argument(
        "--stats-csv",
        default=None,
        help="Output CSV for --regime-stats (default: <output-dir>/regime_stats.csv)",
    )
    parser.add_argument(
        "--changed",
        action="store_true",
        help="Show only changed-gene pairs (|true LFC| > 1, two-tailed) and "
        "annotate the changed correlations computed as in "
        "recompute_changed_metrics.py (per cell over changed genes, mean over "
        "cells); default: all pairs, no changed statistics",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=12,
        help="Figure-generation worker processes, parallel within each "
        "dataset (default: 12)",
    )
    return parser.parse_args()


def discover_tables(parquet_dir):
    """Map ``{drug: {method: path}}`` from ``{drug}__{method}.parquet`` files."""
    table = {}
    for path in sorted(Path(parquet_dir).glob("*.parquet")):
        if "__" not in path.stem:
            continue
        drug, method = path.stem.rsplit("__", 1)
        table.setdefault(drug, {})[method] = path
    if not table:
        raise FileNotFoundError(
            f"No '{{drug}}__{{method}}.parquet' files found in {parquet_dir}"
        )
    return table


def read_gene_table(path):
    """Load one per-cell x per-gene table.

    Returns ``(genes, true_lfc, pred_lfc, cell_lines)`` — the two raw,
    un-averaged float32 matrices of shape ``[n_cells, n_genes]`` plus the
    per-row cell-line labels.
    """
    df = pd.read_parquet(path)
    true_cols = [c for c in df.columns if c.startswith("true_LFC_")]
    pred_cols = [c for c in df.columns if c.startswith("pred_LFC_")]
    if not true_cols or not pred_cols:
        raise ValueError(f"{path}: missing true_LFC_/pred_LFC_ columns")
    if "cell_line" not in df.columns:
        raise ValueError(f"{path}: missing cell_line column")
    genes = [c[len("true_LFC_") :] for c in true_cols]
    if [c[len("pred_LFC_") :] for c in pred_cols] != genes:
        raise ValueError(f"{path}: true_LFC_/pred_LFC_ gene columns are not aligned")
    true_lfc = df[true_cols].to_numpy(dtype=np.float32)
    pred_lfc = df[pred_cols].to_numpy(dtype=np.float32)
    if true_lfc.shape != pred_lfc.shape:
        raise ValueError(f"{path}: shape mismatch {true_lfc.shape} vs {pred_lfc.shape}")
    cell_lines = df["cell_line"].to_numpy(dtype=str)
    return genes, true_lfc, pred_lfc, cell_lines


def _correlations(x, y):
    valid = np.isfinite(x) & np.isfinite(y)
    x, y = x[valid], y[valid]
    if len(x) < 2 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return np.nan, np.nan, valid
    pearson = float(np.corrcoef(x, y)[0, 1])
    spearman = float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])
    return pearson, spearman, valid


def _changed_stats(true_lfc, pred_lfc):
    """Changed-gene correlations, computed exactly as in recompute_changed_metrics.

    The changed set is decided per gene by |true LFC| > 1 (two-tailed — the
    gene-level DEG call behind ``changed_spearman``/``changed_pearson``); each
    cell is scored over its changed genes (NaN unless >= 3 changed genes;
    Spearman needs non-zero pred variance, Pearson needs both sides) and the
    returned values are the mean over cells — the ``cell_changed_metrics``
    convention.  Returns (pearson, spearman, mean_changed_genes).
    """
    changed = np.abs(true_lfc) > 1.0
    n_changed = changed.sum(axis=1)
    pearson = np.full(true_lfc.shape[0], np.nan)
    spearman = np.full(true_lfc.shape[0], np.nan)
    for i in range(true_lfc.shape[0]):
        m = changed[i]
        if m.sum() < 3:
            continue
        p, t = pred_lfc[i][m], true_lfc[i][m]
        if np.std(p) > 0:
            spearman[i] = float(np.corrcoef(rankdata(p), rankdata(t))[0, 1])
        if np.std(p) > 0 and np.std(t) > 0:
            pearson[i] = float(np.corrcoef(p, t)[0, 1])
    r = float(np.nanmean(pearson)) if np.isfinite(pearson).any() else float("nan")
    rho = float(np.nanmean(spearman)) if np.isfinite(spearman).any() else float("nan")
    return r, rho, float(n_changed.mean())


def _changed_band(ax):
    """Shade the unchanged-gene band (|true LFC| ≤ 1), mark its ±1 edges.

    X is the true (per-gene) LFC, so these vertical lines are exactly the
    gene-selection boundary the changed metrics use.
    """
    ax.axvspan(-1.0, 1.0, color="0.8", alpha=0.3, linewidth=0, zorder=0)
    ax.axvline(-1.0, color="0.45", linestyle=":", linewidth=0.9, zorder=2)
    ax.axvline(1.0, color="0.45", linestyle=":", linewidth=0.9, zorder=2)


REGIME_DEFS = (
    ("down_lt_-1", lambda t: t < -1.0),
    ("flat_abs_le_1", lambda t: np.abs(t) <= 1.0),
    ("up_gt_1", lambda t: t > 1.0),
    ("hi_up_ge_5", lambda t: t >= 5.0),
)
REGIME_COLUMNS = (
    "drug",
    "method",
    "cell_line",
    "regime",
    "n",
    "pearson",
    "spearman",
    "bias",
    "huber",
)


def _regime_rows(drug, method, cell_line, true_lfc, pred_lfc):
    """Per-regime stats as CSV rows: one row per regime.

    Correlations use the raw cell x gene pairs (same as the figure
    annotations); bias = mean(pred - true), so negative = under-prediction;
    ``huber`` uses delta=1 like every other loss number in the pipeline, so
    the up/down rows decompose the changed-gene Huber.
    """
    x, y = true_lfc.ravel(), pred_lfc.ravel()
    finite = np.isfinite(x) & np.isfinite(y)
    base = {"drug": drug, "method": method, "cell_line": cell_line or ""}
    rows = []
    for name, mask_fn in REGIME_DEFS:
        m = mask_fn(x) & finite
        row = {**base, "regime": name, "n": int(m.sum())}
        if row["n"] >= 2:
            diff = y[m] - x[m]
            absd = np.abs(diff)
            r, rho, _ = _correlations(x[m], y[m])
            row.update(
                pearson=r,
                spearman=rho,
                bias=float(np.mean(diff)),
                huber=float(
                    np.mean(np.where(absd <= 1.0, 0.5 * diff * diff, absd - 0.5))
                ),
            )
        rows.append(row)
    return rows


def _safe_slug(value):
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip()).strip("_.")
    return (slug or "drug")[:80]


def _axis_limit(*arrays, quantile, stride=1):
    """Symmetric |LFC| percentile limit; ``stride`` subsamples for cheap limits."""
    values = np.concatenate(
        [np.abs(np.asarray(a, dtype=np.float32).ravel()[::stride]) for a in arrays]
    )
    values = values[np.isfinite(values)]
    if values.size == 0:
        raise ValueError("No finite LFC values to plot")
    return max(float(np.percentile(values, quantile)), 1e-6)


def _identity(ax, limit, colour="#d62728"):
    ax.plot(
        [-limit, limit],
        [-limit, limit],
        linestyle="--",
        color=colour,
        linewidth=0.8,
        alpha=0.85,
    )


def plot_hexbin(
    drug,
    method,
    label,
    true_lfc,
    pred_lfc,
    output_dir,
    quantile,
    gridsize,
    changed=False,
):
    """One figure: ALL cells x genes of ONE drug x ONE method as a hexbin.

    Annotated with Pearson/Spearman over the displayed points plus the share
    outside the displayed axis range.  With ``changed=True`` only changed-gene
    pairs (|true LFC| > 1) are shown and the annotation reports the changed
    correlations (recompute_changed_metrics convention).
    """
    x = true_lfc.ravel()
    y = pred_lfc.ravel()
    if changed:
        keep = (np.abs(true_lfc) > 1.0).ravel()
        x, y = x[keep], y[keep]
    valid = np.isfinite(x) & np.isfinite(y)
    x_v, y_v = x[valid], y[valid]
    if x_v.size == 0:
        raise ValueError(f"No finite LFC values for {drug!r} / {method!r}")

    limit = _axis_limit(x_v, y_v, quantile=quantile)
    outside_pct = 100.0 * ((np.abs(x_v) > limit) | (np.abs(y_v) > limit)).mean()
    if changed:
        pearson, spearman, mean_changed = _changed_stats(true_lfc, pred_lfc)
    else:
        pearson, spearman, _ = _correlations(x, y)

    fig, ax = plt.subplots(figsize=(5.2, 4.4), dpi=300)
    ax.hexbin(
        x_v,
        y_v,
        gridsize=gridsize,
        extent=(-limit, limit, -limit, limit),
        mincnt=1,
        bins="log",
        cmap="viridis",
        linewidths=0,
    )
    _identity(ax, limit)
    if changed:
        _changed_band(ax)
    pearson_label = f"{pearson:.2f}" if np.isfinite(pearson) else "n/a"
    spearman_label = f"{spearman:.2f}" if np.isfinite(spearman) else "n/a"
    if changed:
        stats = (
            f"Changed (|true|>1) r = {pearson_label}, ρ = {spearman_label}\n"
            f"per-cell mean; {mean_changed:.0f} changed genes / cell\n"
            f"Outside view: {outside_pct:.2f}%"
        )
    else:
        stats = (
            f"Pearson r = {pearson_label}\nSpearman ρ = {spearman_label}\n"
            f"Outside view: {outside_pct:.2f}%"
        )
    ax.text(
        0.03,
        0.97,
        stats,
        transform=ax.transAxes,
        va="top",
        fontsize=8,
        bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"},
    )
    ax.set_title(
        f"{drug} — {label}{' — changed only' if changed else ''}\n"
        f"{true_lfc.shape[0]:,} cells × {true_lfc.shape[1]:,} genes "
        f"({x_v.size:,} points)",
        fontsize=9,
        fontweight="bold",
    )
    ax.set_xlabel("True LFC (per cell × gene)", fontsize=9, fontweight="bold")
    ax.set_ylabel("Predicted LFC (per cell × gene)", fontsize=9, fontweight="bold")
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_aspect("equal", adjustable="box")
    style_axes(ax)
    plt.tight_layout()
    save_fig(
        fig,
        output_dir,
        f"per_drug_gene_hexbin_{_safe_slug(drug)}__{_safe_slug(method)}",
    )


def plot_scatter(drug, entries, output_dir, quantile, changed=False):
    """One figure: ALL methods overlaid as an overplotted scatter, one colour each.

    ``entries`` is a list of ``(method, label, colour, path)``.  Every displayed
    point of every method is drawn (cells x genes); the per-method legend shows
    Pearson/Spearman over the displayed pairs, or — with ``changed=True`` — the
    changed-gene correlations (recompute_changed_metrics convention) over the
    changed-gene pairs only.  Axis limits come from a 1-in-50 sample of |LFC|
    (correlations are unaffected).
    """
    fig, ax = plt.subplots(figsize=(5.6, 4.8), dpi=300)
    sample_values = []
    n_points = 0
    for method, label, colour, path in entries:
        _, true_lfc, pred_lfc, _ = read_gene_table(path)
        x = true_lfc.ravel()
        y = pred_lfc.ravel()
        if changed:
            keep = (np.abs(true_lfc) > 1.0).ravel()
            x, y = x[keep], y[keep]
        n_points = x.size
        if changed:
            pearson, spearman, _ = _changed_stats(true_lfc, pred_lfc)
        else:
            pearson, spearman, _ = _correlations(x, y)
        pearson_label = f"{pearson:.2f}" if np.isfinite(pearson) else "n/a"
        spearman_label = f"{spearman:.2f}" if np.isfinite(spearman) else "n/a"
        ax.scatter(
            x,
            y,
            s=2,
            marker=".",
            c=colour,
            alpha=0.15,
            linewidths=0,
            rasterized=True,
            zorder=3,
            label=f"{label} (r={pearson_label}, ρ={spearman_label})",
        )
        sample_values.extend((np.abs(x[::50]), np.abs(y[::50])))

    limit = _axis_limit(*sample_values, quantile=quantile)
    _identity(ax, limit)
    if changed:
        _changed_band(ax)
    ax.set_title(
        f"{drug} — all {len(entries)} methods{' — changed only' if changed else ''}\n"
        f"{n_points:,} points per method (cells × genes)",
        fontsize=10,
        fontweight="bold",
    )
    ax.set_xlabel("True LFC (per cell × gene)", fontsize=9, fontweight="bold")
    ax.set_ylabel("Predicted LFC (per cell × gene)", fontsize=9, fontweight="bold")
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_aspect("equal", adjustable="box")
    ax.legend(fontsize=7, framealpha=0.95, edgecolor="black", loc="best")
    style_axes(ax)
    plt.tight_layout()
    save_fig(fig, output_dir, f"per_drug_gene_scatter_{_safe_slug(drug)}")


def plot_cellline(
    drug,
    method,
    label,
    colour,
    cell_line,
    true_lfc,
    pred_lfc,
    output_dir,
    limit,
    gridsize,
    changed=False,
):
    """Two-panel figure for ONE drug x method x cell line.

    Left: raw scatter of every cell x gene pair.  Right: the same points as a
    density hexbin.  X = true LFC (checked to be constant across the group's
    cells), Y = every cell's RAW predicted LFC — predictions are never
    averaged.  ``limit`` is the shared per-drug axis limit so panels across
    methods and cell lines stay comparable.  With ``changed=True`` only
    changed-gene pairs (|true LFC| > 1) are shown and the annotations report
    the changed correlations (recompute_changed_metrics convention).
    """
    x = true_lfc.ravel()
    y = pred_lfc.ravel()
    if changed:
        keep = (np.abs(true_lfc) > 1.0).ravel()
        x, y = x[keep], y[keep]
    valid = np.isfinite(x) & np.isfinite(y)
    x_v, y_v = x[valid], y[valid]
    if x_v.size == 0:
        raise ValueError(f"No finite LFC values for {drug!r}/{method}/{cell_line}")

    # True targets are pseudobulk-shared: identical across the group's cells.
    spread = np.nanmax(true_lfc, axis=0) - np.nanmin(true_lfc, axis=0)
    max_spread = float(np.nanmax(spread)) if spread.size else 0.0
    target_constant = max_spread <= 1e-5
    if not target_constant:
        print(
            f"    WARNING: {drug}/{method}/{cell_line}: true LFC varies across "
            f"cells (max per-gene spread {max_spread:.3g}); expected constant "
            "pseudobulk targets"
        )

    outside_pct = 100.0 * ((np.abs(x_v) > limit) | (np.abs(y_v) > limit)).mean()
    if changed:
        pearson, spearman, mean_changed = _changed_stats(true_lfc, pred_lfc)
    else:
        pearson, spearman, _ = _correlations(x, y)
    pearson_label = f"{pearson:.2f}" if np.isfinite(pearson) else "n/a"
    spearman_label = f"{spearman:.2f}" if np.isfinite(spearman) else "n/a"

    fig, (ax_s, ax_h) = plt.subplots(
        1, 2, figsize=(9.6, 4.4), dpi=300, sharex=True, sharey=True
    )
    ax_s.scatter(
        x,
        y,
        s=1,
        marker=".",
        c=colour,
        alpha=0.1,
        linewidths=0,
        rasterized=True,
        zorder=3,
    )
    ax_h.hexbin(
        x_v,
        y_v,
        gridsize=gridsize,
        extent=(-limit, limit, -limit, limit),
        mincnt=1,
        bins="log",
        cmap="viridis",
        linewidths=0,
    )
    if changed:
        stats = (
            f"Changed (|true|>1) r = {pearson_label}, ρ = {spearman_label}\n"
            f"per-cell mean; {mean_changed:.0f} changed genes / cell\n"
            f"Outside view: {outside_pct:.2f}%"
        )
    else:
        stats = (
            f"Pearson r = {pearson_label}\nSpearman ρ = {spearman_label}\n"
            f"Outside view: {outside_pct:.2f}%"
        )
    for ax in (ax_s, ax_h):
        _identity(ax, limit)
        if changed:
            _changed_band(ax)
        ax.text(
            0.03,
            0.97,
            stats,
            transform=ax.transAxes,
            va="top",
            fontsize=7.5,
            bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"},
        )
        ax.set_xlim(-limit, limit)
        ax.set_ylim(-limit, limit)
        ax.set_aspect("equal", adjustable="box")
        style_axes(ax)
    ax_s.set_title("Scatter — every cell × gene", fontsize=9, fontweight="bold")
    ax_h.set_title("Hexbin — density of the same points", fontsize=9, fontweight="bold")
    ax_s.set_xlabel("True LFC", fontsize=9, fontweight="bold")
    ax_s.set_ylabel("Predicted LFC", fontsize=9, fontweight="bold")
    ax_h.set_xlabel("True LFC", fontsize=9, fontweight="bold")
    fig.suptitle(
        f"{drug} — {label} — {cell_line}{' — changed only' if changed else ''}\n"
        f"{true_lfc.shape[0]:,} cells × {true_lfc.shape[1]:,} genes "
        f"({x_v.size:,} raw pairs; true target constant: "
        f"{'yes' if target_constant else 'NO'})",
        fontsize=10,
        fontweight="bold",
    )
    plt.tight_layout(rect=(0, 0, 1, 0.86))
    save_fig(
        fig,
        output_dir,
        f"per_cellline_gene_{_safe_slug(drug)}__{_safe_slug(method)}__"
        f"{_safe_slug(cell_line)}",
    )


def _limit_sample_arrays(path, gene_stride=50):
    """Cheap |LFC| sample: only every ``gene_stride``-th true/pred column read."""
    cols = pq.read_schema(path).names
    tcols = [c for c in cols if c.startswith("true_LFC_")][::gene_stride]
    pcols = [c for c in cols if c.startswith("pred_LFC_")][::gene_stride]
    df = pd.read_parquet(path, columns=tcols + pcols)
    return [df[c].to_numpy(dtype=np.float32) for c in tcols + pcols]


def _cell_line_column(path):
    df = pd.read_parquet(path, columns=["cell_line"])
    return df["cell_line"].to_numpy(dtype=str)


def _run_job(job):
    """Generate one figure in a worker process; return (kind, stats_rows, n)."""
    kind = job["kind"]
    want_stats = job.get("want_stats", False)
    if kind == "cellline":
        _, true_lfc, pred_lfc, cell_lines = read_gene_table(job["path"])
        mask = cell_lines == job["cell_line"]
        if not mask.any():
            print(
                f"    WARNING: {job['drug']}/{job['key']}: no rows for "
                f"cell line {job['cell_line']!r}"
            )
            return kind, [], 0
        rows = (
            _regime_rows(
                job["drug"],
                job["key"],
                job["cell_line"],
                true_lfc[mask],
                pred_lfc[mask],
            )
            if want_stats
            else []
        )
        plot_cellline(
            job["drug"],
            job["key"],
            job["label"],
            job["colour"],
            job["cell_line"],
            true_lfc[mask],
            pred_lfc[mask],
            job["output_dir"],
            job["limit"],
            job["gridsize"],
            changed=job["changed"],
        )
        return kind, rows, 1
    if kind == "hexbin":
        _, true_lfc, pred_lfc, _ = read_gene_table(job["path"])
        rows = (
            _regime_rows(job["drug"], job["key"], None, true_lfc, pred_lfc)
            if want_stats
            else []
        )
        plot_hexbin(
            job["drug"],
            job["key"],
            job["label"],
            true_lfc,
            pred_lfc,
            job["output_dir"],
            job["quantile"],
            job["gridsize"],
            changed=job["changed"],
        )
        return kind, rows, 1
    plot_scatter(
        job["drug"],
        job["entries"],
        job["output_dir"],
        job["quantile"],
        changed=job["changed"],
    )
    return kind, [], 1


def _run_jobs(jobs, pool):
    """Run one dataset's figure jobs in parallel; yield (kind, rows, n)."""
    for future in as_completed([pool.submit(_run_job, job) for job in jobs]):
        yield future.result()


def _build_cellline_jobs(drug, resolved, methods_map, args, output_dir):
    """Shared per-drug axis limit + one job per method x cell line."""
    limit_samples = []
    cell_lines_ref = None
    for key, _label, _colour in resolved:
        limit_samples.extend(_limit_sample_arrays(methods_map[key]))
        if cell_lines_ref is None:
            cell_lines_ref = _cell_line_column(methods_map[key])
    if cell_lines_ref is None:
        raise ValueError(f"{drug}: no rows loaded for cell-line figures")
    # One axis limit per drug -> panels comparable across methods/cell lines.
    limit = _axis_limit(*limit_samples, quantile=args.quantile)
    del limit_samples

    available = sorted(set(cell_lines_ref))
    if args.cell_line is not None:
        if args.cell_line not in available:
            raise ValueError(
                f"Cell line {args.cell_line!r} not found for {drug}; "
                f"available: {available}"
            )
        to_plot = [args.cell_line]
    else:
        to_plot = available

    return [
        {
            "kind": "cellline",
            "drug": drug,
            "key": key,
            "label": label,
            "colour": colour,
            "path": methods_map[key],
            "cell_line": cl,
            "limit": limit,
            "gridsize": args.hexbin_gridsize,
            "changed": args.changed,
            "output_dir": output_dir,
            "want_stats": args.regime_stats,
        }
        for key, label, colour in resolved
        for cl in to_plot
    ]


def main():
    args = parse_args()
    if not 0 < args.quantile <= 100:
        raise ValueError("--quantile must be greater than 0 and at most 100")

    table = discover_tables(args.parquet_dir)
    if args.drug is not None:
        if args.drug not in table:
            examples = ", ".join(sorted(table)[:8])
            raise ValueError(
                f"Drug {args.drug!r} not found in {args.parquet_dir}. "
                f"Available: {examples}"
            )
        table = {args.drug: table[args.drug]}

    output_dir = Path(args.output_dir)
    n_cellline = 0
    n_hexbin = 0
    n_scatter = 0
    stats_rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for drug in sorted(table):
            methods_map = dict(table[drug])
            if args.method is not None:
                if args.method not in methods_map:
                    raise ValueError(
                        f"Method {args.method!r} not found for {drug}; "
                        f"available: {sorted(methods_map)}"
                    )
                methods_map = {args.method: methods_map[args.method]}
            resolved = resolve_methods(sorted(methods_map))
            print(f"\n{drug}: {len(resolved)} method(s) — {sorted(methods_map)}")

            jobs = []
            if args.plot in ("cellline", "all"):
                jobs += _build_cellline_jobs(
                    drug, resolved, methods_map, args, output_dir
                )

            if args.plot in ("hexbin", "both", "all"):
                for key, label, _colour in resolved:
                    jobs.append(
                        {
                            "kind": "hexbin",
                            "drug": drug,
                            "key": key,
                            "label": label,
                            "path": methods_map[key],
                            "quantile": args.quantile,
                            "gridsize": args.hexbin_gridsize,
                            "changed": args.changed,
                            "output_dir": output_dir,
                            "want_stats": args.regime_stats,
                        }
                    )

            if args.plot in ("scatter", "both", "all"):
                entries = [
                    (key, label, colour, methods_map[key])
                    for key, label, colour in resolved
                ]
                jobs.append(
                    {
                        "kind": "scatter",
                        "drug": drug,
                        "entries": entries,
                        "quantile": args.quantile,
                        "changed": args.changed,
                        "output_dir": output_dir,
                    }
                )

            # Graph generation runs in parallel within this dataset.
            kind_counts = {"cellline": 0, "hexbin": 0, "scatter": 0}
            for kind, rows, count in _run_jobs(jobs, pool):
                kind_counts[kind] += count
                stats_rows.extend(rows)
            n_cellline += kind_counts["cellline"]
            n_hexbin += kind_counts["hexbin"]
            n_scatter += kind_counts["scatter"]

    print(
        f"\nSaved {n_cellline} cell-line + {n_hexbin} hexbin + {n_scatter} "
        f"scatter figures to {output_dir}/"
    )

    if args.regime_stats and stats_rows:
        stats_path = (
            Path(args.stats_csv) if args.stats_csv else output_dir / "regime_stats.csv"
        )
        stats_path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(stats_rows, columns=REGIME_COLUMNS).to_csv(stats_path, index=False)
        print(f"Regime stats written to {stats_path}")


if __name__ == "__main__":
    main()
