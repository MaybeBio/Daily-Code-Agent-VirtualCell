#!/usr/bin/env python
"""Bump chart of method rank across analysis settings."""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.argv, _argv = [sys.argv[0]], sys.argv          # plot_go_boxplots reads sys.argv
sys.path.insert(0, os.path.join(HERE, "scripts"))
import method_labels as M                                     # noqa: E402
sys.path.insert(0, HERE)          # GNEval.{go,de}_eval for the fixed-universe metrics
import plot_go_boxplots as B                                        # noqa: E402
sys.argv = _argv

ap = argparse.ArgumentParser()
ap.add_argument("--csv", action="store_true", help="also write the rank table as CSV")
ap.add_argument("--no-cache", action="store_true",
                help="recompute the subsample edge-support table instead of reading it")
A = ap.parse_args()

DATASETS = B.DATASETS
METHODS = [m for m in B.METHODS_COEXP if not m.startswith("CSCORE")] + ["CSCORE_stat+raw"]
CONTEXTUAL = [m for m in METHODS if "_ctx" in m or "_attn" in m]     # the 11
MIN_REG = B.MIN_REG

GO_KEYS = ["go_or", "go_auroc", "go_auprc"]
PERT_KEYS = ["de_or", "de_auroc", "enrich_sig_rate"]
GO_COL = {"go_fisher": "%s_fisher_p_all_edges", "go_auroc": "%s_auroc",
          "go_auroc_p": "%s_auroc_p", "go_auprc": "%s_auprc",
          "go_precision": "%s_precision_all_edges"}
NEGLOG10 = {"go_fisher", "go_auroc_p"}
PERK_FILE = {"go": "go_evaluation_per_k.csv", "go03": "go_evaluation_go03_per_k.csv"}


def summary(kind):
    """The sceptre rows of the summary table an axis reads."""
    if kind == "topk":
        d = pd.read_csv(os.path.join(HERE, "results", "topk",
                                     "supported_regulators_summary.csv"))
    elif kind == "cells":
        fs = glob.glob(os.path.join(HERE, "summary_partials", "*_cos_topk_n*_only-*.csv"))
        if not fs:
            raise SystemExit(
                "no *_cos_topk_n<N>_only-*.csv partials -- the cell ladder has not been "
                "re-run at a fixed edge count yet; sbatch run_pert_val_subsample_topk.sbatch")
        d = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
    else:
        d = pd.read_csv(os.path.join(HERE, "results",
                                     "supported_regulators_summary.csv"))
    return d[d["de_test"] == "sceptre"].copy()


def edge_support(kind):
    """dataset x method mean edge support rate, keyed by the axis' sweep value."""
    if kind == "cells":
        d = subsample_edge_support()
    else:
        sub = "topk" if kind == "topk" else ""
        d = pd.read_csv(os.path.join(HERE, "results", sub,
                                     "edge_support_rate_summary.csv"))
    d = d[(d["de_test"] == "sceptre") & (d["n_regulators_testable"] >= MIN_REG)]
    return d.rename(columns={"source": "method"})


def subsample_edge_support():
    """Mean per-regulator edge support rate for the subsample runs."""
    out = os.path.join(HERE, "results", "subsample_sweep",
                       "edge_support_rate_summary.csv")
    if os.path.exists(out) and not A.no_cache:
        return pd.read_csv(out)
    pat = os.path.join(HERE, "*", "results1", "coexpression", "n[0-9]*", "*",
                       "density_*", "best_lam_*", "*", "perturb_validation.csv")
    rows = []
    for p in glob.glob(pat):
        rel = os.path.relpath(p, HERE).split(os.sep)
        srcdir, _, _, n, dataset, dens, _lam, de_test = rel[:8]
        try:
            sr = pd.to_numeric(pd.read_csv(p)["support_rate"], errors="coerce")
        except pd.errors.EmptyDataError:      # no testable regulator at all
            continue
        rows.append({"dataset": dataset,
                     "source": srcdir + ("+raw" if srcdir.endswith("_attn") else "+cos"),
                     "de_test": de_test, "subsample_cells": int(n[1:]),
                     "target_density": float(dens.replace("density_", "").replace("_", ".")),
                     "mean_edge_support_rate": float(sr.mean()),
                     "n_regulators_testable": int(sr.notna().sum()),
                     "n_regulators_total": int(len(sr))})
    d = pd.DataFrame(rows).sort_values(["dataset", "subsample_cells", "target_density",
                                        "source"]).reset_index(drop=True)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    d.to_csv(out, index=False)
    print(f"  computed subsample edge support: {len(d)} rows -> "
          f"{os.path.relpath(out, HERE)}")
    return d


def run_dir(method, dataset, kind, sweep, lam, n=None):
    """The result dir for one run, located by the lam the summary recorded."""
    for suf in ("+cos", "+raw"):
        if method.endswith(suf):
            base = method[: -len(suf)]
            break
    else:
        return None
    src = B.METHOD_DIR.get(base)
    if src is None:
        return None
    parts = [HERE, src, "results1", "coexpression"]
    if n is not None:
        parts.append(f"n{n}")
    dens = f"topk_{int(sweep)}" if kind in ("topk", "cells") else \
        "density_" + ("%g" % sweep).replace(".", "_")
    targets = (float(lam), round(float(lam), 4))
    best, err = None, np.inf
    for c in glob.glob(os.path.join(*parts, dataset, dens, "best_lam_*")):
        m = re.match(r"best_lam_(.+)$", os.path.basename(c))
        try:
            v = float(m.group(1).replace("_", "."))
        except (AttributeError, ValueError):
            continue
        e = min(abs(v - t) for t in targets)
        if e < err:
            best, err = c, e
    return best if err < 1e-6 else None


def fixed_metrics(rows, kind, sweep, prefix, n=None):
    """go_or (fixed universe), de_or and de_auroc for each summary row."""
    key = f"{kind}_{sweep:g}_{prefix}" + (f"_n{n}" if n else "")
    cache = os.path.join(HERE, "results", "rank_stability_fixed", key + ".csv")
    if os.path.exists(cache) and not A.no_cache:
        c = pd.read_csv(cache).set_index("row")
        if "n_positive" in c.columns:
            return _apply_floor(c.reindex(rows.index))

    from GNEval.go_eval import load_go_csv, evaluate_edges_with_go
    from GNEval.de_eval import (load_de_reference, evaluate_edges_with_de,
                               ensure_pair_column)
    TK = [50, 100, 200, 500, 1000, 2000]
    refs, out = {}, []
    for idx, r in rows.iterrows():
        ds = r["dataset"]
        if ds not in refs:
            uni = [l.strip() for l in open(os.path.join(
                HERE, "data", ds, "sceptre_input", "response_ids.txt")) if l.strip()]
            gp = load_go_csv(os.path.join(HERE, "data", ds,
                                          "go.csv" if prefix == "go" else "go_j03.csv"))[1]
            refs[ds] = (uni, gp) + load_de_reference(
                os.path.join(HERE, "data", ds, "sceptre_de.csv"), uni)
        uni, gp, de_pairs, regs, n_test = refs[ds]
        d = run_dir(r["method"], ds, kind, sweep, r["lam"], n)
        path = os.path.join(d, "all_edges.csv") if d else None
        if not path or not os.path.exists(path):
            out.append((idx, np.nan, np.nan, np.nan, 0))
            continue
        e = ensure_pair_column(pd.read_csv(path))
        g = evaluate_edges_with_go(all_edges=e, go_pairs=gp, gene_names=uni,
                                   top_k_list=[k for k in TK if k <= len(e)])
        de = evaluate_edges_with_de(e, de_pairs, regs, n_test, uni, top_k_list=TK)
        out.append((idx, g["all_edges_results"]["fisher_odds_ratio"],
                    de["all_edges_results"]["fisher_odds_ratio"], de["auroc"],
                    de["n_positive_in_edges"]))
    c = pd.DataFrame(out, columns=["row", "go_or", "de_or", "de_auroc",
                                   "n_positive"]).set_index("row")
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    c.to_csv(cache)
    return _apply_floor(c.reindex(rows.index))


def _apply_floor(c):
    """NaN the DE columns below B.MIN_POSITIVES; go_or is unaffected (no DE reference)."""
    c = c.copy()
    thin = c["n_positive"].fillna(0) < B.MIN_POSITIVES
    c.loc[thin, ["de_or", "de_auroc"]] = np.nan
    return c


def medians(kind, sweep, prefix, n=None):
    """-> DataFrame method x metric, each cell the median over the 17 datasets."""
    d = summary(kind)
    if kind == "cells":
        d = d[d["subsample_cells"] == n]
    sel = d["top_k"] if kind in ("topk", "cells") else d["target_density"]
    d = d[np.isclose(pd.to_numeric(sel, errors="coerce"), sweep)]
    d = d[d["method"].isin(METHODS) & d["dataset"].isin(DATASETS)]

    fx = fixed_metrics(d, kind, sweep, prefix, n)
    miss = int(fx["go_or"].isna().sum())
    if miss:
        print(f"    [{kind} {sweep} {prefix}] {miss} of {len(fx)} run(s) with no "
              f"all_edges.csv")
    if len(fx) and miss == len(fx):
        raise SystemExit(
            f"[{kind} {sweep} {prefix}] no all_edges.csv found for ANY of the {len(fx)} "
            f"runs -- run_dir is resolving to the wrong path, not a data gap")

    out = {}
    out["go_or"] = _median(d.assign(_v=fx["go_or"].values))
    for k in ("go_auroc", "go_auprc"):
        out[k] = _median(d.assign(_v=pd.to_numeric(d[GO_COL[k] % prefix],
                                                   errors="coerce")))
    for k in ("de_or", "de_auroc"):
        out[k] = _median(d.assign(_v=fx[k].values))

    de = d[d["reg_tested"] >= MIN_REG]
    out["enrich_sig_rate"] = _median(
        de.assign(_v=pd.to_numeric(de["enrich_sig_rate"], errors="coerce")))
    return pd.DataFrame(out).reindex(METHODS)


def _median(d):
    """One value per (dataset, method), then the median over datasets."""
    d = d.dropna(subset=["_v"])
    wide = d.groupby(["dataset", "method"])["_v"].mean().unstack()
    return wide.reindex(index=DATASETS).median(axis=0, skipna=True)


def overall_rank(med, universe, mode="both"):
    """The heatmap's --sort key, turned into a rank. 1 = best."""
    m = med.reindex(universe)
    rank = m.apply(lambda c: c.rank(ascending=False, na_option="keep"))  # 1 = best
    go = rank[GO_KEYS].mean(axis=1, skipna=True)
    if mode == "go":
        return go.rank()
    pert = rank[PERT_KEYS].mean(axis=1, skipna=True)
    score = pd.concat([go, pert], axis=1).mean(axis=1, skipna=True)
    return score.rank()


BASE_K, BASE_P, BASE_N = 10000, "go03", 1000
SETTINGS = (
    [("GN edge density", lab, "density", d, BASE_P, None)
     for d, lab in [(0.05, "5%"), (0.10, "10%"), (0.15, "15%")]]
    + [("Top-$K$ edges", lab, "topk", k, BASE_P, None)
       for k, lab in [(5000, "5k"), (10000, "10k"), (20000, "20k")]]
    + [("GO Jaccard cutoff", lab, "topk", BASE_K, p, None)
       for p, lab in [("go", "0.1"), ("go03", "0.3")]]
    + [("Cells subsampled", lab, "cells", BASE_K, BASE_P, n)
       for n, lab in [(250, "250"), (500, "500"), (1000, "1k"), (2000, "2k"),
                      (4000, "4k")]])
N_FULL = 8                       # settings the full method universe is scored on
GO_ONLY_BLOCK = "GO Jaccard cutoff"
BLOCK_HEADER = {GO_ONLY_BLOCK: "GO Jaccard cutoff\n(GO rank)"}


def rank_mode(setting):
    return "go" if setting[0] == GO_ONLY_BLOCK else "both"

FAMILY_HUE = {"scGPT": "#2a78d6", "GenePT": "#0e8f9e", "scFoundation": "#12a87a",
              "RegFormer": "#5a9e1f", "gene2vec": "#c08a12", "Geneformer": "#eb6834",
              "UCE_ESM": "#b3122b", "scPRINT": "#d6336c", "GeneCompass": "#7a4fc0",
              "CSCORE": "#52514e"}
STEP = {"static": 0.0, "ctx": 0.0, "attn": 0.0, "baseline": 0.0}
MARKER = {"static": "o", "ctx": "s", "attn": "^", "baseline": "D"}
INK, INK_MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e3e2de", "#ffffff"
WASH = "#f4f3f0"                       # the method legend's backing panel
RENAME = {"UCE_ESM": "ESM"}


def kind_of(m):
    return ("baseline" if m.startswith("CSCORE") else
            "attn" if "_attn" in m else "ctx" if "_ctx" in m else "static")


def family_of(m):
    """The model a method is a reading of -- the three rows of one model share a hue."""
    if m.startswith("CSCORE"):
        return "CSCORE"
    base = m[: -4] if m.endswith(("+cos", "+raw")) else m
    for suf in ("_ctx", "_attn"):
        if base.endswith(suf):
            return base[: -len(suf)]
    return base


def shade(hex_colour, k):
    """k < 0 darkens toward black, k > 0 lightens toward white, 0 leaves the hue."""
    import colorsys
    import matplotlib.colors as mcolors
    h, l, sat = colorsys.rgb_to_hls(*mcolors.to_rgb(hex_colour))
    l = l + k * ((1 - l) if k > 0 else l)
    return mcolors.to_hex(colorsys.hls_to_rgb(h, min(max(l, 0.0), 1.0), sat))


def colour_of(m):
    return shade(FAMILY_HUE[family_of(m)], STEP[kind_of(m)])


def label(m):
    """Model name plus its reading tag (_S / _C / _A)."""
    if m.startswith("CSCORE"):
        return "CS-CORE"
    base = m[: -4] if m.endswith(("+cos", "+raw")) else m
    for suf, tag in M.READINGS:
        if base.endswith(suf):
            return RENAME.get(base[: -len(suf)], base[: -len(suf)]) + tag
    return RENAME.get(base, M.reading(base))


def blocks_of(settings):
    """[(start, stop)] index ranges, one per sensitivity block."""
    bounds, prev = [], None
    for i, s in enumerate(settings):
        if s[0] != prev:
            bounds.append(i)
            prev = s[0]
    bounds.append(len(settings))
    return list(zip(bounds[:-1], bounds[1:]))


def draw(ax, ranks, universe, settings, title):
    """One bump panel: `ranks` is a DataFrame method x setting-index."""
    n_m = len(universe)
    xs = np.arange(len(settings))
    blocks = blocks_of(settings)
    ax.set_facecolor(SURFACE)
    ax.set_axisbelow(True)
    for y in range(1, n_m + 1):
        ax.axhline(y, color=GRID, lw=0.7, zorder=0)

    for m in universe:
        c, mk = colour_of(m), MARKER[kind_of(m)]
        y = ranks.loc[m].values
        for a, b in blocks:
            ax.plot(xs[a:b], y[a:b], color=c, lw=1.8, marker=mk, ms=5.2,
                    mec=SURFACE, mew=1.0, zorder=3, solid_capstyle="round")

    for a, b in blocks[1:]:
        ax.axvline(a - 0.5, color=INK_MUTED, lw=1.2, ls=(0, (4, 3)), zorder=1)
    if len(blocks) > 1:
        for a, b in blocks:
            ax.text((a + b - 1) / 2, 0.22,
                    BLOCK_HEADER.get(settings[a][0], settings[a][0]),
                    ha="center", va="bottom", fontsize=14.4, color=INK_MUTED,
                    linespacing=0.95)
    else:
        ax.set_xlabel(settings[0][0], fontsize=16.2, color=INK_MUTED, labelpad=9)

    ax.set_xticks(xs)
    ax.set_xticklabels([s[1] for s in settings], fontsize=14.4, color=INK)
    ax.set_yticks(range(1, n_m + 1))
    ax.set_yticklabels(range(1, n_m + 1), fontsize=10.8, color=INK_MUTED)
    ax.set_ylim(n_m + 0.6, 0.1)                 # rank 1 at the top
    ax.set_xlim(-0.45, len(settings) - 0.55)
    if title:
        ax.set_title(title, fontsize=14.4, color=INK, loc="left", pad=8)
    ax.tick_params(length=0, colors=INK_MUTED)
    for s in ax.spines.values():
        s.set_visible(False)


def method_legend(fig, universe, span, x, y, ncol=2, span2=None):
    """The one place a line's identity is spelled out, with its rank span alongside."""
    def lab(m):
        t = "%s  \u00b7  %g" % (label(m), span[m])
        if span2 is not None and m in span2.index and np.isfinite(span2[m]):
            t += " (%g)" % span2[m]
        return t

    h = [Line2D([], [], color=colour_of(m), lw=2.0, marker=MARKER[kind_of(m)], ms=6.0,
                mec=SURFACE, mew=1.0, label=lab(m)) for m in universe]
    leg = fig.legend(handles=h, loc="upper left", bbox_to_anchor=(x, y), ncol=ncol,
                     frameon=True, facecolor=WASH, edgecolor="none", framealpha=1,
                     borderpad=0.6, fontsize=13.0, labelcolor=INK, handletextpad=0.5,
                     columnspacing=0.9, labelspacing=0.26, handlelength=1.6,
                     title="Method  \u00b7  Rank span (Cells)", title_fontsize=13.3)
    leg._legend_box.align = "left"
    leg.get_title().set_color(INK_MUTED)
    return leg


def legend(fig, x, y, ncol=4, kinds=None):
    """Marker shape = the kind of reading; hue = the model, which the labels name."""
    kinds = kinds or [("static", "S"), ("ctx", "C"), ("attn", "A"),
                      ("baseline", "CS-CORE")]
    fig.legend(handles=[Line2D([], [], color=INK_MUTED, lw=2.0, marker=MARKER[k],
                               ms=6.0, mec=SURFACE, mew=1.0, label=v)
                        for k, v in kinds],
               loc="lower center", bbox_to_anchor=(x, y), ncol=ncol, frameon=False,
               fontsize=13.7, labelcolor=INK, handletextpad=0.5, columnspacing=2.2,
               labelspacing=0.30, handlelength=1.6)


def main():
    print("collecting \u2026")
    med = {}
    for i, (blk, lab, kind, sweep, prefix, n) in enumerate(SETTINGS):
        print(f"  {blk} = {lab}")
        med[i] = medians(kind, sweep, prefix, n)

    full = pd.DataFrame({i: overall_rank(med[i], METHODS, rank_mode(SETTINGS[i]))
                         for i in range(N_FULL)})
    cells = pd.DataFrame({i: overall_rank(med[i], CONTEXTUAL)
                          for i in range(N_FULL, len(SETTINGS))})
    same = [i for i in range(N_FULL) if rank_mode(SETTINGS[i]) == "both"]
    span = full[same].max(axis=1) - full[same].min(axis=1)

    cell_span = cells.max(axis=1) - cells.min(axis=1)

    fig = plt.figure(figsize=(13.2, 6.4), facecolor=SURFACE)
    ax = fig.add_axes([0.045, 0.265, 0.42, 0.665])
    draw(ax, full, METHODS, SETTINGS[:N_FULL], "")
    leg = method_legend(fig, METHODS, span, 0.50, 0.98, span2=cell_span)
    legend(fig, 0.5, 0.14, ncol=4)

    # Untitled: the x-axis label names it, and the legend above covers its lines.
    ax2 = fig.add_axes([0.545, 0.325, 0.348, 0.23])
    draw(ax2, cells, CONTEXTUAL, SETTINGS[N_FULL:], "")

    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    top = ax.texts[0].get_window_extent(r).y1
    dy = (top - leg.get_title().get_window_extent(r).y1) / fig.bbox.height
    leg.set_bbox_to_anchor((0.50, 0.98 + dy), transform=fig.transFigure)

    out1 = os.path.join(HERE, "paper", "figures", "rank_stability.png")
    fig.savefig(out1, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    print("saved ->", os.path.relpath(out1, HERE))

    cols = [f"{b} {l}" for b, l, *_ in SETTINGS]
    full.columns, cells.columns = cols[:N_FULL], cols[N_FULL:]
    print("\n=== overall rank, all methods ===")
    print(full.rename(index=label).to_string())
    print("\nrank span (max - min):")
    print((full.max(axis=1) - full.min(axis=1)).rename(index=label)
          .sort_values().to_string())
    print("\n=== overall rank, contextual sources, cell ladder ===")
    print(cells.rename(index=label).to_string())
    print("\nrank span (max - min):")
    print((cells.max(axis=1) - cells.min(axis=1)).rename(index=label)
          .sort_values().to_string())
    if A.csv:
        p1 = os.path.join(HERE, "results", "rank_stability_all_methods.csv")
        p2 = os.path.join(HERE, "results", "rank_stability_cells.csv")
        full.rename(index=label).to_csv(p1)
        cells.rename(index=label).to_csv(p2)
        print("\nsaved ->", os.path.relpath(p1, HERE), "&", os.path.relpath(p2, HERE))


if __name__ == "__main__":
    main()
