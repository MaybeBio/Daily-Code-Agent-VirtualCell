"""MoA-grouped drug x gene overview of the per-drug IG attributions.

Complements ``run_drug_shap.py`` (which writes one beeswarm per drug) with a
combined overview figure for global selection, or one figure per cell line
for per-drug selection, where

* rows    = drugs, ordered by MoA class (``drug_moa.csv``) then alphabetically,
* columns = genes selected separately for each cell line: globally across
  drugs (default), or the union of each drug's top-N genes,
* colour  = mean IG per (drug, cell line) — row-normalised per drug by default,
* a thin left strip colours each row by MoA class, with a separate key;
    black lines separate classes.

Why row-normalise (default ``--norm row``): each drug's IG explains a
different scalar target (the mean predicted LFC over *that drug's* CTD gene
list), so absolute IG magnitudes are not comparable across drugs.  The
normalised figure shows *which genes carry the attribution for which
drug/MoA*; use ``--norm none`` only for within-drug magnitude reading, and
the per-drug beeswarms of ``run_drug_shap.py`` for cell-level detail.

Pure post-hoc: reads the ``shap_<drug>.npz`` files written by
``run_drug_shap.py`` — no checkpoints, model, or raw expression needed.

Outputs (written to --output-dir, default: the --shap-dir itself):

  moa_shap_heatmap.png / .pdf  — overview figure (one panel per cell line)
  moa_shap_values.csv          — long table of the plotted values:
                                  drug, moa_class, moa_subclass, cell_line,
                                  gene, n_cells, mean_ig, mean_abs_ig,
                                  mean_ig_plotted

Per-drug selection saves ``moa_shap_heatmap_per_drug_<cell_line>.png / .pdf``
for each cell line and ``moa_shap_values_per_drug.csv`` containing all plotted
values. Both selection methods can be saved in the same output directory.

Usage::

    python scripts/attention_analysis/plot_moa_shap_heatmap.py
    python scripts/attention_analysis/plot_moa_shap_heatmap.py \\
        --shap-dir /path/to/shap_outputs --top-n 50 --stat abs
    python scripts/attention_analysis/plot_moa_shap_heatmap.py \\
        --classes hdac_pan jak_stat kinase_rtk --cell-lines A549 K562
    python scripts/attention_analysis/plot_moa_shap_heatmap.py \\
        --global-drug-selection --top-n 15
    python scripts/attention_analysis/plot_moa_shap_heatmap.py \\
        --per-drug-selection --top-n 5
"""

import argparse
import os
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import colormaps
from matplotlib.patches import Patch

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(
    0, os.path.join(os.path.dirname(__file__), "..", "drug_stratification_analysis")
)

from analyse_moa_stratification import CLASS_LABELS, class_colors, load_moa_table  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "graph_gen"))

from paper_style import save_fig, style_axes

ROOT = SCRIPT_DIR.parents[1]
DEFAULT_SHAP_DIR = ROOT / "model_output" / "shap"
DEFAULT_MOA_CSV = SCRIPT_DIR.parent / "drug_stratification_analysis" / "drug_moa.csv"

PREFERRED_CELL_LINES = ("A549", "K562", "MCF7")

CMAPS = {"signed": "RdBu_r", "abs": "magma"}
MISSING_COLOR = "#f0f0f0"

# Readable labels for the MoA colour key.
STRIP_LABELS = {
    "hdac_pan": "Pan-HDAC",
    "hdac_selective": "Sel. HDAC",
    "sirtuin": "SIRT",
    "chromatin": "Chromatin",
    "jak_stat": "JAK/STAT",
    "kinase_rtk": "RTK kinases",
    "mitotic": "Mitotic",
    "proteostasis": "Proteostasis",
    "genotoxic": "Genotoxic",
    "nuclear_receptor": "Nuclear receptor",
    "other": "Other",
}


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--shap-dir",
        default=str(DEFAULT_SHAP_DIR),
        help="Directory holding shap_<drug>.npz from run_drug_shap.py",
    )
    parser.add_argument("--moa-csv", default=str(DEFAULT_MOA_CSV))
    parser.add_argument(
        "--output-dir",
        default=None,
        help="Default: same as --shap-dir",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=15,
        help="Genes per cell line in global mode, or per drug within each cell line in per-drug mode (default: 15)",
    )
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--global-drug-selection",
        dest="gene_selection",
        action="store_const",
        const="global",
        help="Select top-N genes by mean |IG| across drugs within each cell line (default)",
    )
    selection.add_argument(
        "--per-drug-selection",
        dest="gene_selection",
        action="store_const",
        const="per_drug",
        help="Select top-N genes per drug within each cell line, then display their union",
    )
    parser.set_defaults(gene_selection="global")
    parser.add_argument(
        "--stat",
        choices=("signed", "abs"),
        default="signed",
        help="Colour = mean signed IG (diverging) or mean |IG| (sequential)",
    )
    parser.add_argument(
        "--norm",
        choices=("row", "none"),
        default="row",
        help="Row-normalise each drug by its max |mean IG| (default) or raw",
    )
    parser.add_argument(
        "--cell-lines",
        nargs="*",
        default=None,
        help="Subset/order of cell-line panels (default: all present)",
    )
    parser.add_argument(
        "--classes",
        nargs="*",
        default=None,
        help="Subset of MoA class keys to include (e.g. hdac_pan jak_stat)",
    )
    args = parser.parse_args(argv)
    if args.top_n < 1:
        parser.error("--top-n must be at least 1")
    return args


# ── Inputs ─────────────────────────────────────────────────────────────
def load_shap_dir(shap_dir: Path):
    """Read every ``shap_<drug>.npz`` into {(drug, cell_line): (mean, mean_abs, n)}.

    The drug name is taken from the npz ``perturbation`` field (the filename
    is a lossy ``safe_name``), not parsed from the filename.
    """
    files = sorted(shap_dir.glob("shap_*.npz"))
    if not files:
        raise FileNotFoundError(
            f"No shap_*.npz in {shap_dir} — run run_drug_shap.py first"
        )
    per_drug = {}
    genes_ref, genes_file = None, None
    for path in files:
        with np.load(path, allow_pickle=True) as data:
            if "perturbation" not in data.files:
                raise KeyError(
                    f"{path.name} lacks 'perturbation' — regenerate with "
                    "run_drug_shap.py"
                )
            drug = str(np.asarray(data["perturbation"]).ravel()[0]).strip()
            cell_lines = np.asarray(data["cell_line"]).astype(str)
            scores = np.asarray(data["ig_scores"], dtype=np.float64)
            genes = np.asarray(data["gene_names"]).astype(str)
        if drug in per_drug:
            raise ValueError(f"Duplicate attribution files for {drug!r} in {shap_dir}")
        if scores.shape[1] != genes.size:
            raise ValueError(
                f"{path.name}: ig_scores has {scores.shape[1]} columns but "
                f"{genes.size} gene names"
            )
        if genes_ref is None:
            genes_ref, genes_file = genes, path.name
        elif genes.shape != genes_ref.shape or not np.array_equal(genes, genes_ref):
            raise ValueError(
                f"Gene order mismatch: {path.name} vs {genes_file} — all runs "
                "must share one GNN bundle"
            )
        per_cl = {}
        for cl in sorted(set(cell_lines)):
            mask = cell_lines == cl
            block = scores[mask]
            per_cl[cl] = (
                block.mean(axis=0),
                np.abs(block).mean(axis=0),
                int(block.shape[0]),
            )
        per_drug[drug] = per_cl
    if genes_ref is None:
        raise RuntimeError(f"No shap_*.npz read from {shap_dir}")
    print(f"  Loaded {len(per_drug)} drugs x {genes_ref.size} genes from {shap_dir}")
    return per_drug, genes_ref


def order_cell_lines(present, requested):
    """Preferred sciplex-3 order first, then any extras alphabetically."""
    present = sorted(set(present))
    ordered = [cl for cl in PREFERRED_CELL_LINES if cl in present]
    ordered += sorted(cl for cl in present if cl not in PREFERRED_CELL_LINES)
    if requested:
        missing = [cl for cl in requested if cl not in ordered]
        if missing:
            raise ValueError(f"Unknown cell line(s) {missing}; present: {ordered}")
        ordered = [cl for cl in requested if cl in ordered]
    return ordered


def build_matrices(per_drug, drugs, cell_lines, n_genes):
    """Signed-mean / mean-abs / cell-count matrices per cell line (NaN = no cells)."""
    signed = {cl: np.full((len(drugs), n_genes), np.nan) for cl in cell_lines}
    absolute = {cl: np.full((len(drugs), n_genes), np.nan) for cl in cell_lines}
    counts = {cl: np.zeros(len(drugs), dtype=int) for cl in cell_lines}
    for row, drug in enumerate(drugs):
        for cl, (mean_ig, mean_abs, n) in per_drug[drug].items():
            if cl in signed:
                signed[cl][row] = mean_ig
                absolute[cl][row] = mean_abs
                counts[cl][row] = n
    return signed, absolute, counts


def select_genes(absolute, top_n, selection="global"):
    """Select columns from mean absolute IG, before display normalisation.

    Global selection ranks genes by their mean across drugs. Per-drug
    selection keeps each drug's top-N and deduplicates in drug order, without
    averaging across drugs. Values for every drug remain available for each
    selected gene. Both modes operate independently within each cell line.
    """
    if top_n < 1:
        raise ValueError("top_n must be at least 1")
    if selection not in {"global", "per_drug"}:
        raise ValueError(f"Unknown gene selection: {selection}")
    selected = {}
    for cell_line, matrix in absolute.items():
        n_present = np.isfinite(matrix).sum(axis=0)
        if not np.any(n_present):
            raise ValueError(f"No attribution blocks found for cell line {cell_line!r}")
        if selection == "per_drug":
            union = {}
            for row in matrix:
                present = np.flatnonzero(np.isfinite(row))
                ranked = present[np.argsort(-row[present], kind="stable")[:top_n]]
                for gene_idx in ranked:
                    union.setdefault(int(gene_idx), None)
            selected[cell_line] = np.array(list(union), dtype=int)
            continue
        scores = np.divide(
            np.nansum(matrix, axis=0),
            n_present,
            out=np.zeros(matrix.shape[1], dtype=float),
            where=n_present > 0,
        )
        selected[cell_line] = np.argsort(scores)[::-1][: min(top_n, scores.size)]
    return selected


def row_normalise(raw):
    """Per-drug factor = max |value| across cell lines and genes (NaN-safe)."""
    stacked = np.abs(np.stack(list(raw.values())))  # [n_cl, n_drugs, G]
    factor = np.nanmax(stacked, axis=(0, 2))  # per drug
    factor = np.where(np.isfinite(factor) & (factor > 0), factor, 1.0)
    return {cl: mat / factor[:, None] for cl, mat in raw.items()}, factor


# ── Plot ───────────────────────────────────────────────────────────────
def plot_moa_heatmap(
    plotted,
    drugs,
    class_of,
    class_order,
    cell_lines,
    top_idx,
    top_genes,
    args,
    output_dir,
):
    n_rows = len(drugs)
    n_cols_by_line = {cl: len(top_genes[cl]) for cl in cell_lines}
    max_cols = max(n_cols_by_line.values())
    fig_w = max(9.0, 3.8 + 0.39 * max_cols)
    fig_h = max(4.5, 0.10 * n_rows + 3.2)
    left = min(0.24, max(0.10, 2.5 / fig_w))

    bottom = min(0.32, max(0.10, 2.1 / fig_h))
    top = 0.90
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=400)
    gs = fig.add_gridspec(
        1,
        2 + len(cell_lines),
        width_ratios=[0.18] + [5.0 * n_cols_by_line[cl] / max_cols for cl in cell_lines] + [2.8],
        left=left,
        right=0.985,
        top=top,
        bottom=bottom,
        wspace=0.035,
    )

    # Class colours + block boundaries
    colors = class_colors(class_order)
    blocks = []
    for cls in class_order:
        idx = [i for i, c in enumerate(class_of) if c == cls]
        if idx:
            blocks.append((cls, idx[0], idx[-1]))

    # Thin left strip: one colour block per drug row; class labels are in the key.
    ax_strip = fig.add_subplot(gs[0, 0])
    strip_rgb = np.array([colors[c] for c in class_of]).reshape(n_rows, 1, 4)
    ax_strip.imshow(
        strip_rgb,
        aspect="auto",
        interpolation="nearest",
        origin="upper",
        extent=(-0.5, 0.5, n_rows - 0.5, -0.5),
    )
    ax_strip.set_xlim(-0.5, 0.5)
    ax_strip.set_xticks([])
    ax_strip.set_yticks(range(n_rows))
    ax_strip.set_yticklabels(drugs, fontsize=6.5)
    for spine in ax_strip.spines.values():
        spine.set_visible(False)

    # Heatmap panels — colour limits
    if args.norm == "row":
        vmin, vmax = (0.0, 1.0) if args.stat == "abs" else (-1.0, 1.0)
    elif args.stat == "abs":
        vmin, vmax = 0.0, max(np.nanmax(m) for m in plotted.values())
    else:
        vmax = max(np.nanmax(np.abs(m)) for m in plotted.values())
        vmin, vmax = -vmax, vmax

    cmap = colormaps[CMAPS[args.stat]].copy()
    cmap.set_bad(MISSING_COLOR)

    axes = [ax_strip]
    last_im = None
    for col, cl in enumerate(cell_lines, start=1):
        n_cols = n_cols_by_line[cl]
        ax = fig.add_subplot(gs[0, col])
        axes.append(ax)
        last_im = ax.imshow(
            np.ma.masked_invalid(plotted[cl][:, top_idx[cl]]),
            aspect="auto",
            interpolation="nearest",
            origin="upper",
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
        )
        ax.set_xlim(-0.5, n_cols - 0.5)
        ax.set_ylim(n_rows - 0.5, -0.5)
        ax.set_yticks(range(n_rows))
        ax.set_yticklabels([])
        ax.set_xticks(range(n_cols))
        ax.set_xticklabels(
            [str(gene).upper() for gene in top_genes[cl]],
            rotation=90,
            ha="right",
            fontsize=7,
        )
        ax.tick_params(axis="y", left=False)
        style_axes(ax)
        ax.set_title(cl, fontsize=10, fontweight="bold", pad=4)

    # Separate MoA key: colour squares match the thin strip beside each row.
    ax_key = fig.add_subplot(gs[0, 1 + len(cell_lines)])
    ax_key.axis("off")
    moa_handles = [
        Patch(
            facecolor=colors[cls],
            edgecolor="none",
            label=STRIP_LABELS.get(cls, CLASS_LABELS[cls]),
        )
        for cls in class_order
    ]
    ax_key.legend(
        handles=moa_handles,
        title="Mechanism of action",
        title_fontsize=9,
        loc="center left",
        frameon=False,
        fontsize=8,
        handlelength=1.0,
        handleheight=0.9,
        handletextpad=0.5,
        labelspacing=0.7,
        borderaxespad=0,
    )

    # Class separators across every axis
    for _, start, _ in blocks[1:]:
        for ax in axes:
            ax.axhline(start - 0.5, color="black", lw=0.8, zorder=4)

    # Colour bar + captions
    label = {
        ("signed", "row"): "Mean IG, row-normalised per drug",
        ("signed", "none"): "Mean IG (raw)",
        ("abs", "row"): "Mean |IG|, row-normalised per drug",
        ("abs", "none"): "Mean |IG| (raw)",
    }[(args.stat, args.norm)]
    if last_im is None:
        raise ValueError("No cell-line panels plotted")
    cbar_w = 0.26
    heatmap_left = axes[1].get_position().x0
    heatmap_right = axes[-1].get_position().x1
    cbar_x = (heatmap_left + heatmap_right) / 2.0 - cbar_w / 2.0
    cbar_h = max(0.010, 0.12 / fig_h)
    cbar_y = bottom * 0.42
    cax = fig.add_axes((cbar_x, cbar_y, cbar_w, cbar_h))
    cbar = fig.colorbar(last_im, cax=cax, orientation="horizontal")
    cbar.ax.tick_params(labelsize=8)
    cbar.outline.set_linewidth(0.8)
    fig.text(
        cbar_x + cbar_w / 2.0,
        cbar_y + cbar_h + 0.004,
        label,
        ha="center",
        va="bottom",
        fontsize=9,
        fontweight="bold",
    )

    fig.suptitle(
        "MoA-grouped drug x gene IG — "
        + ("Global gene selection" if args.gene_selection == "global"
           else f"Per-drug gene selection — {cell_lines[0]}"),
        fontsize=13,
        fontweight="bold",
        y=0.985,
    )
    # norm_note = (
    #     "each drug's row divided by its max |mean IG| (IG targets differ per drug)"
    #     if args.norm == "row"
    #     else "raw values — magnitudes comparable only within a drug"
    # )
    # fig.text(
    #     0.5,
    #     0.008,
    #     f"Rows = drugs grouped by MoA class; columns = top {n_cols} genes by mean "
    #     f"|IG|; grey = no cells; {norm_note}.",
    #     ha="center",
    #     va="bottom",
    #     fontsize=7.5,
    #     style="italic",
    # )
    if args.gene_selection == "per_drug":
        cell_line_name = re.sub(r"[^\w.-]+", "_", cell_lines[0])
        suffix = f"_per_drug_{cell_line_name}"
    else:
        suffix = ""
    save_fig(fig, output_dir, f"moa_shap_heatmap{suffix}")


# ── Main ───────────────────────────────────────────────────────────────
def main():
    args = parse_args()
    shap_dir = Path(args.shap_dir)
    output_dir = Path(args.output_dir) if args.output_dir else shap_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    moa = load_moa_table(args.moa_csv)
    moa_map = {row["drug"]: row for _, row in moa.iterrows()}

    per_drug, genes = load_shap_dir(shap_dir)

    kept = sorted(d for d in per_drug if d in moa_map)
    dropped = sorted(set(per_drug) - set(moa_map))
    if dropped:
        print(
            f"  WARNING: dropping {len(dropped)} drug(s) missing from the MoA "
            f"table: {dropped}"
        )
    if not kept:
        raise ValueError("No overlapping drugs between shap dir and MoA table")

    class_of = [moa_map[d]["moa_class"] for d in kept]
    present_classes = {c for c in class_of}
    class_order = [c for c in CLASS_LABELS if c in present_classes]
    if args.classes:
        unknown = sorted(set(args.classes) - set(CLASS_LABELS))
        if unknown:
            raise ValueError(
                f"Unknown MoA classes {unknown}; valid: {list(CLASS_LABELS)}"
            )
        class_order = [c for c in class_order if c in set(args.classes)]
        keep_mask = [c in set(args.classes) for c in class_of]
        kept = [d for d, k in zip(kept, keep_mask) if k]
        class_of = [c for c, k in zip(class_of, keep_mask) if k]
    if not kept:
        raise ValueError("Filters removed every drug")

    # Row order: manuscript MoA class order, alphabetical within class
    drugs = [
        d
        for cls in class_order
        for d in sorted(d for d, c in zip(kept, class_of) if c == cls)
    ]
    class_of = [moa_map[d]["moa_class"] for d in drugs]

    present_cell_lines = {cl for d in drugs for cl in per_drug[d]}
    cell_lines = order_cell_lines(present_cell_lines, args.cell_lines)

    signed, absolute, counts = build_matrices(per_drug, drugs, cell_lines, genes.size)
    top_idx = select_genes(absolute, args.top_n, args.gene_selection)
    top_genes = {cl: genes[idx] for cl, idx in top_idx.items()}

    raw = absolute if args.stat == "abs" else signed
    if args.norm == "row":
        plotted, factor = row_normalise(raw)
    else:
        plotted = raw

    print(
        f"  Figure: {len(drugs)} drugs x {len(cell_lines)} cell lines "
        f"({args.stat}, norm={args.norm}, selection={args.gene_selection})"
    )
    for cl in cell_lines:
        print(f"    {cl}: {len(top_idx[cl])} selected genes")

    # Long-format CSV of the plotted values (top genes only)
    records = []
    for cl in cell_lines:
        for row, drug in enumerate(drugs):
            for gene, gene_idx in zip(top_genes[cl], top_idx[cl]):
                records.append(
                    {
                        "drug": drug,
                        "moa_class": class_of[row],
                        "moa_subclass": moa_map[drug]["moa_subclass"],
                        "cell_line": cl,
                        "gene": gene,
                        "n_cells": int(counts[cl][row]),
                        "mean_ig": signed[cl][row, gene_idx],
                        "mean_abs_ig": absolute[cl][row, gene_idx],
                        "mean_ig_plotted": plotted[cl][row, gene_idx],
                    }
                )
    values = pd.DataFrame.from_records(records)
    suffix = "_per_drug" if args.gene_selection == "per_drug" else ""
    csv_path = output_dir / f"moa_shap_values{suffix}.csv"
    values.to_csv(csv_path, index=False)
    print(f"  Saved {csv_path}")

    figure_groups = [[cl] for cl in cell_lines] if args.gene_selection == "per_drug" else [cell_lines]
    for figure_cell_lines in figure_groups:
        # Normalisation is already calculated above across the included cell
        # lines; splitting the figures only changes how they are displayed.
        plot_moa_heatmap(
            plotted,
            drugs,
            class_of,
            class_order,
            figure_cell_lines,
            top_idx,
            top_genes,
            args,
            output_dir,
        )


if __name__ == "__main__":
    main()
