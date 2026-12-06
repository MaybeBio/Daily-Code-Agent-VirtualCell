#!/usr/bin/env python
"""Method x metric heatmaps of median scores and ranks."""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, QhullError
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

ap = argparse.ArgumentParser()
ap.add_argument("--topk", action="store_true",
                help="fixed-edge-count sweep (results/topk/) instead of the density sweep")
ap.add_argument("--coexp", action="store_true",
                help="coexpression arm (<src>+cos / CSCORE+raw) instead of the glasso arm")
ap.add_argument("--go", action="store_true",
                help="plain GO columns instead of the Jaccard > 0.3 ones (the default)")
ap.add_argument("--sort", action="store_true",
                help="order each figure's rows by that block's mean rank instead of "
                     "the canonical model-block order")
A = ap.parse_args()

sys.argv = [sys.argv[0]] + (["--topk"] if A.topk else [])
sys.path.insert(0, os.path.join(HERE, "scripts"))
import method_labels as M                                     # noqa: E402
import plot_go_boxplots as B                                        # noqa: E402

if A.coexp:
    B.METHODS, B.BASELINE, B.DATASETS = (B.METHODS_COEXP, B.BASELINE_COEXP,
                                         B.DATASETS_COEXP)

CSCORE_KEEP = next((m for m in B.METHODS + [B.BASELINE]
                    if m.startswith("CSCORE_stat")), B.BASELINE)
B.METHODS = [m for m in B.METHODS if not m.startswith("CSCORE")]
B.BASELINE = CSCORE_KEEP


RENAME = {"UCE_ESM": "ESM"}


def label(method):
    """Row label: the model name plus its reading."""
    if method.startswith("CSCORE"):
        return "CS-CORE"
    base = method
    for suf in ("+cos_gauss", "+cos_pc1", "+cos", "+gauss", "+raw"):
        if base.endswith(suf):
            base = base[: -len(suf)]
            break
    return RENAME.get(base, M.reading(base))

GO_COLS = [("go_or", "Fisher OR", "%.2f"),
           ("go_auroc", "AUROC", "%.3f"),
           ("go_auprc", "AUPRC", "%.3f")]
PERT_COLS = [("de_or", "DE\nFisher OR", "%.2f"),
             ("de_auroc", "DE AUROC", "%.3f"),
             ("enrich_sig_rate", "Significant-\noverlap frac.", "%.3f")]

from matplotlib.colors import LinearSegmentedColormap                  # noqa: E402
CMAP_GO = LinearSegmentedColormap.from_list(
    "go", ["#f4f8fd", "#9dc4ec", "#2a78d6", "#123f77"])
CMAP_PERT = LinearSegmentedColormap.from_list(
    "pert", ["#fdf6f2", "#f6bb9c", "#eb6834", "#8a3512"])
INK, INK_MUTED, GRID = "#0b0b0b", "#52514e", "#e3e2de"

FS = 1.0


def fs(size):
    return size * FS


def wides(cfgs, keys):
    """-> {metric: DataFrame (dataset x method)}, each already averaged over the sweep."""
    return {k: B.load(cfgs[k]) for k in keys}


def medians(wide_by_key):
    """-> DataFrame (method x metric) of the raw median across datasets."""
    return pd.DataFrame({k: w.median(axis=0, skipna=True)
                         for k, w in wide_by_key.items()})


def heat_ax(ax, raw, col_pct, cols, cmap, ink_thr, show_values=True):
    """Paint one block's heatmap on `ax`: methods (rows, already ordered) x metrics."""
    methods = raw.index.tolist()
    P, R = col_pct.values, raw.values
    ax.imshow(np.ma.masked_invalid(P), cmap=cmap, vmin=0, vmax=1, aspect="auto")

    for i in range(len(methods)) if show_values else ():
        for j, (_, _, fmt) in enumerate(cols):
            if not np.isfinite(R[i, j]):
                continue
            c = "white" if np.isfinite(P[i, j]) and P[i, j] > ink_thr else INK
            ax.text(j, i, fmt % R[i, j], ha="center", va="center", color=c,
                    fontsize=fs(7.5))

    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([lab for _, lab, _ in cols], fontsize=fs(8), color=INK,
                       rotation=30, ha="right", linespacing=1.1)
    ax.set_yticks(range(len(methods)))
    ax.set_yticklabels([label(m) for m in methods], fontsize=fs(8), color=INK)
    ax.tick_params(length=0, colors=INK)
    for s in ax.spines.values():
        s.set_visible(False)


NULL = {"go_or": 1.0, "go_auroc": 0.5, "de_or": 1.0, "de_auroc": 0.5}

YLAB = {"go_or": "GO Fisher OR", "go_auroc": "GO AUROC", "go_auprc": "GO AUPRC",
        "de_or": "DE Fisher OR", "de_auroc": "DE AUROC",
        "enrich_sig_rate": "Significant-overlap frac."}
PANEL_BG = "#EAEAF2"


def dots(raw, col_pct, cols, cmap, cbar_name, title, subtitle, caveat, out):
    """Cleveland dot plot of one block: one facet per metric, one row per method."""
    methods = raw.index.tolist()
    y = np.arange(len(methods))

    def ds(size):                    # this figure carries no title and no colour bar,
        return fs(size) * 2.25       # so its type can run well above the heatmap's

    fig, axes = plt.subplots(1, len(cols), sharey=True,
                             figsize=(3.0 + 1.8 * len(cols), 1.0 + 0.48 * len(methods)))
    axes = np.atleast_1d(axes)
    for ax, (k, lab, fmt) in zip(axes, cols):
        v, p = raw[k].values.astype(float), col_pct[k].values.astype(float)
        ok = np.isfinite(v)
        lo, hi = np.nanmin(v), np.nanmax(v)
        span = (hi - lo) or abs(hi) or 1.0
        x0 = lo - 0.10 * span
        ax.set_xlim(x0, hi + 0.10 * span)          # the values are read off the axis
        if k in NULL and x0 < NULL[k] < hi + 0.30 * span:
            ax.axvline(NULL[k], color=INK_MUTED, lw=0.9, ls=(0, (4, 3)), zorder=1)
        ax.set_facecolor(PANEL_BG)   # a tinted plate per metric, so the three blocks
                                     # separate on the white gutter between them
        ax.hlines(y[ok], x0, v[ok], color="white", lw=ds(1.3), zorder=2)
        ax.scatter(v[ok], y[ok], c=p[ok], cmap=cmap, vmin=0, vmax=1, s=fs(42) * 3.2,
                   edgecolors=INK, linewidths=0.9, zorder=3)
        ax.set_title(lab, fontsize=ds(8), color=INK, linespacing=1.1)
        ax.tick_params(axis="x", labelsize=ds(7), colors=INK_MUTED, length=2)
        ax.tick_params(axis="y", length=0, colors=INK)
        ax.set_axisbelow(True)
        for sp in ax.spines.values():
            sp.set_visible(False)

    axes[0].set_yticks(y)
    axes[0].set_yticklabels([label(m) for m in methods], fontsize=ds(8), color=INK)
    axes[0].set_ylim(len(methods) - 0.5, -0.5)     # best (row 0) on top
    fig.tight_layout(w_pad=0.6)
    fig.savefig(out, dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))


CS_FILL = "#B39DDB"

BOX_FS_BUMP = 2


BOX_LEGEND = {"static": f"pre-trained embedding ({M.STATIC})",
              "attn": f"attention ({M.ATTN})"}


def bfs(size):
    return fs(size) + BOX_FS_BUMP

EDGE = "#444444"


def box_fill(method):
    c = dict((f[0], f[3]) for f in FAMILY)[family(method)]
    return CS_FILL if c == INK else c


def box_dot(method):
    return box_fill(method)


def box_rows(wide_by_key, cols, order, out):
    """The block transposed: one box ROW per metric, methods across the x axis."""
    n = len(order)
    fig, axes = plt.subplots(len(cols), 1, sharex=True,
                             figsize=(2.4 + 0.60 * n, 1.6 + 2.04 * len(cols)))
    axes = np.atleast_1d(axes)
    rng = np.random.default_rng(0)          # reproducible jitter

    for ax, (k, lab, _) in zip(axes, cols):
        wide = wide_by_key[k]
        vals = [wide[m].dropna().values if m in wide.columns else np.array([])
                for m in order]
        pos = np.arange(n)

        ax.set_axisbelow(True)
        ax.set_facecolor(PANEL_BG)          # a tinted plate, white rules on top of it
        ax.yaxis.grid(True, color="white", lw=1.0)
        ax.xaxis.grid(False)                # the categories are the x axis; a rule per
                                            # method would only add 20 vertical lines
        ax.set_xlim(-0.7, n - 0.3)
        if k in NULL:
            ax.axhline(NULL[k], color="#9b9b97", lw=0.9, ls=(0, (4, 3)), zorder=1)

        bp = ax.boxplot(vals, positions=pos, widths=0.62, showfliers=False,
                        patch_artist=True, zorder=3,
                        medianprops=dict(lw=1.4, color=EDGE),
                        whiskerprops=dict(lw=1.1, color=EDGE),
                        capprops=dict(lw=1.1, color=EDGE))
        for part in ("boxes", "medians", "whiskers", "caps"):
            for art in bp[part]:
                art.set_zorder(3)
        fills = [box_fill(m) for m in order]
        for i, c in enumerate(fills):
            bp["boxes"][i].set(facecolor=c, alpha=0.85, edgecolor=EDGE, lw=1.1)
        colours = [box_dot(m) for m in order]

        for i, v in enumerate(vals):
            if len(v):
                ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v,
                           s=fs(9) * 1.1, color=colours[i], alpha=0.55, linewidths=0,
                           edgecolors="none", zorder=2)

        if k in ("go_or", "de_or"):
            ax.set_yscale("symlog", linthresh=1.0, linscale=0.5)
            ax.set_yticks([0, 1, 10, 100])
            ax.set_yticklabels(["0", "1", "10", "100"])

        ax.set_title(YLAB.get(k, lab.replace("\n", " ")), fontsize=bfs(8.5),
                     color=INK, loc="left", pad=fs(3))
        ax.tick_params(axis="y", labelsize=bfs(7.5), colors=INK_MUTED,
                       length=4, width=1.2)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(INK)
            ax.spines[sp].set_linewidth(1.2)

    axes[-1].set_xticks(np.arange(n))
    axes[-1].set_xticklabels([label(m) for m in order], rotation=35, ha="right",
                             fontsize=bfs(8), color=INK)
    axes[-1].tick_params(axis="x", colors=INK_MUTED, length=4, width=1.2)

    swatches = {}
    for key, lab, *_ in FAMILY:
        if not any(family(m) == key for m in order):
            continue
        name = ("CS-CORE / CellOracle" if key in ("cscore", "celloracle")
                else BOX_LEGEND.get(key, lab))
        swatches.setdefault(name, box_fill(next(m for m in order
                                                 if family(m) == key)))
    fig.tight_layout(h_pad=0.8)
    fig.legend(handles=[Patch(facecolor=c, edgecolor=EDGE, lw=1.1, alpha=0.85)
                        for c in swatches.values()],
               labels=list(swatches), loc="lower center",
               bbox_to_anchor=(0.5, 1.0), ncol=len(swatches), frameon=False,
               fontsize=bfs(7.5), handlelength=1.4, columnspacing=1.4,
               borderaxespad=0)
    fig.savefig(out, dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))


def heat_cbar(fig, ax, cmap, cbar_name, fraction=0.030, aspect=14):
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 1))
    cbar = fig.colorbar(sm, ax=ax, fraction=fraction, pad=0.02, aspect=aspect,
                        ticks=[0, 1])
    cbar.set_label(f"{cbar_name} percentile rank", fontsize=fs(7.5), color=INK_MUTED)
    cbar.ax.set_yticklabels(["worst", "best"], fontsize=fs(7), color=INK_MUTED)
    cbar.outline.set_visible(False)
    cbar.ax.tick_params(length=0)
    return cbar


def draw(raw, col_pct, cols, cmap, ink_thr, cbar_name, title, subtitle, caveat,
         out):
    """The standalone one-block figure."""
    fig, ax = plt.subplots(figsize=(2.6 + 0.86 * len(cols),
                                    1.7 + 0.30 * len(raw)))
    heat_ax(ax, raw, col_pct, cols, cmap, ink_thr)
    heat_cbar(fig, ax, cmap, cbar_name)
    ax.set_title(f"{title}\n{subtitle}", fontsize=10, color=INK, loc="left", pad=10)

    ax.annotate(caveat, xy=(0, 0), xycoords="axes fraction", xytext=(0, -62),
                textcoords="offset points", fontsize=7.5, color=INK_MUTED)

    fig.savefig(out, dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))


FAMILY = [("static", f"{M.LEGEND[M.STATIC]} ({M.STATIC})", M.STATIC, "#4C78A8", "o"),
          ("ctx", f"{M.LEGEND[M.CTX]} ({M.CTX})", M.CTX, "#59A14F", "^"),
          ("attn", f"{M.LEGEND[M.ATTN]} ({M.ATTN})", M.ATTN, "#F2A541", "s"),
          ("cscore", "CS-CORE", "CS-CORE", INK, "D"),
          ("celloracle", "CellOracle", "CellOracle", INK, "P")]


def family(method):
    if method.startswith("CSCORE"):
        return "cscore"
    base = method.split("+")[0]
    if base == "CellOracle":
        return "celloracle"
    return "ctx" if base.endswith("_ctx") else "attn" if base.endswith("_attn") else "static"


def place_labels(ax, xy, texts, lo, hi, fontsize=7, reserved=(), gap=0.8):
    """Place a direct label next to each point, avoiding overlaps."""
    span = hi - lo
    def frac(x, y):                       # data -> axes fraction (both axes inverted)
        return (hi - x) / span, (hi - y) / span
    pts = [frac(x, y) for x, y in xy]
    bb = ax.get_window_extent()
    em_x = (fs(fontsize) / 72) / (bb.width / ax.figure.dpi)   # an em, in axes frac
    em_y = (fs(fontsize) / 72) / (bb.height / ax.figure.dpi)
    r1, r2 = gap * em_x, 1.0 * em_y
    offsets = [o for k in (1.0, 1.9, 2.8, 3.7)
               for o in ((k * r1, 0, "left", "center"),
                         (-k * r1, 0, "right", "center"))]
    offsets += [o for k in (1.0, 1.9)
                for o in ((k * r1, 0.55 * r2, "left", "bottom"),
                          (k * r1, -0.55 * r2, "left", "top"),
                          (-k * r1, 0.55 * r2, "right", "bottom"),
                          (-k * r1, -0.55 * r2, "right", "top"))]
    offsets += [(0, r2, "center", "bottom"), (0, -r2, "center", "top")]
    boxes, out = list(reserved), []
    for (fx, fy), t in sorted(zip(pts, texts), key=lambda p: p[0][1]):
        w = (0.58 * len(t) + 0.6) * em_x
        h = 1.3 * em_y
        cands = []
        for dx, dy, ha, va in offsets:
            cx = fx + dx + (w / 2 if ha == "left" else -w / 2 if ha == "right" else 0)
            cy = fy + dy + (h / 2 if va == "bottom" else -h / 2 if va == "top" else 0)
            box = (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
            hits_box = any(box[0] < b[2] and b[0] < box[2] and
                           box[1] < b[3] and b[1] < box[3] for b in boxes)
            hits_pt = any(box[0] - 0.004 < px < box[2] + 0.004 and
                          box[1] - 0.004 < py < box[3] + 0.004 for px, py in pts)
            outside = not (box[0] > -0.002 and box[2] < 1.002 and
                           box[1] > -0.002 and box[3] < 1.002)
            near = box[0] if ha == "left" else box[2] if ha == "right" else fx
            xa, xb = (fx, near) if fx <= near else (near, fx)
            crosses = any(xa - 0.002 < px < xb + 0.002 and abs(py - fy) < 0.6 * h
                          and not (abs(px - fx) < 1e-9 and abs(py - fy) < 1e-9)
                          for px, py in pts)
            off_line = round(abs(cy - fy), 4)
            cands.append((hits_box or hits_pt, outside, crosses, off_line, box,
                          dx, dy, ha, va))
        _, _, _, _, box, dx, dy, ha, va = min(cands, key=lambda c: c[:4])
        boxes.append(box)
        out.append(ax.annotate(t, xy=(fx + dx, fy + dy), xycoords="axes fraction",
                               ha=ha, va=va, fontsize=fs(fontsize),
                               color=INK_MUTED))
    return out


def axes_box(ax, artist):
    """An artist's extent as an (x0, y0, x1, y1) box in `ax`'s axes fractions."""
    bb = artist.get_window_extent(renderer=ax.figure.canvas.get_renderer())
    (x0, y0), (x1, y1) = ax.transAxes.inverted().transform(
        [[bb.x0, bb.y0], [bb.x1, bb.y1]])
    return (min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))


def hull_patch(ax, pts, colour, lw=1.4, draw=True):
    """Outline one family's points with their convex hull, drawn under the markers."""
    if len(pts) < 3:
        return None
    try:
        h = ConvexHull(pts)
    except QhullError:
        return None
    if draw:
        ring = np.asarray(pts)[h.vertices]
        ax.fill(ring[:, 0], ring[:, 1], facecolor=colour, alpha=0.10, zorder=1,
                linewidth=0)
        ax.plot(np.append(ring[:, 0], ring[0, 0]), np.append(ring[:, 1], ring[0, 1]),
                color=colour, lw=lw, alpha=0.55, zorder=1)
    return h.volume                       # 2-D: .volume is the area, .area the girth


def scatter_ax(ax, go_avg, pert_avg, label_fontsize=7, marker_scale=1.0,
               show_p=True, short_legend=False, legend_plate=False, hulls=False,
               hull_drop=(), legend_out=False, stat_fontsize=8, legend_fontsize=8,
               legend_compact=False, label_gap=0.8, label_points=True):
    """GO mean rank (x) vs perturb-seq mean rank (y) on `ax`, one point per method."""
    d = pd.concat([go_avg.rename("go"), pert_avg.rename("pert")], axis=1).dropna()
    lo, hi = 0.4, max(d.max()) + 0.9

    ax.plot([lo, hi], [lo, hi], color=GRID, lw=1.4, zorder=0)
    eq = ax.annotate("equal rank on both", xy=(lo + 3.6, lo + 3.6), xycoords="data",
                     fontsize=fs(7), color=INK_MUTED, rotation=45,
                     ha="left", va="bottom", rotation_mode="anchor")
    ax.grid(True, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)

    handles, labels = [], []
    for key, lab, short, colour, marker in FAMILY:
        m = [i for i in d.index if family(i) == key]
        if not m:
            continue
        keep = [i for i in m if label(i) not in hull_drop]
        drop = [i for i in m if label(i) in hull_drop]
        if hulls:
            a = hull_patch(ax, d.loc[keep, ["go", "pert"]].values, colour,
                           lw=1.4 * marker_scale ** 0.5)
            if a is not None:
                full = hull_patch(ax, d.loc[m, ["go", "pert"]].values, colour,
                                  draw=False) if drop else None
                note = f"  (all {len(m)}: {full:.1f})" if full else ""
                print(f"  hull {short:>8}: {len(keep):2d} methods, "
                      f"area {a:6.1f} rank^2{note}")
        handles.append(ax.scatter(d.loc[keep, "go"], d.loc[keep, "pert"],
                                  s=54 * marker_scale, marker=marker,
                                  facecolor=colour, edgecolor="white",
                                  linewidth=1.2 * marker_scale ** 0.5, zorder=3))
        if drop:
            ax.scatter(d.loc[drop, "go"], d.loc[drop, "pert"], s=54 * marker_scale,
                       marker=marker, facecolor="white", edgecolor=colour,
                       linewidth=1.4 * marker_scale ** 0.5, zorder=3)
        labels.append(short if short_legend else lab)
    rho, p = spearmanr(d["go"], d["pert"])
    stat = (f"Spearman $\\rho$ = {rho:.2f}  (p = {p:.2g}, n = {len(d)})" if show_p
            else f"Spearman $\\rho$ = {rho:.2f}  (n = {len(d)})")
    rho_ann = ax.annotate(stat, xy=(0.985, 0.02), xycoords="axes fraction",
                          ha="right", fontsize=fs(stat_fontsize), color=INK)

    ax.set_xlim(hi, lo)                     # rank 1 (best) to the right and to the top
    ax.set_ylim(hi, lo)
    ax.set_aspect("equal")
    # "over its 3 metrics" belongs in the caption, not on the axis.
    ax.set_xlabel("GO mean rank  (1 = best)", fontsize=fs(9), color=INK)
    ax.set_ylabel("Perturb-seq mean rank  (1 = best)", fontsize=fs(9), color=INK)
    ax.tick_params(labelsize=fs(8), colors=INK_MUTED, length=0)
    for s_ in ax.spines.values():
        s_.set_color(GRID)
    if legend_out:
        leg = ax.legend(handles, [" " + l for l in labels], loc="lower left", ncol=len(handles),
                        bbox_to_anchor=(0, 1.005), fontsize=fs(legend_fontsize),
                        frameon=False, handletextpad=0.1, columnspacing=1.0,
                        markerscale=1.1, labelcolor=INK_MUTED)
        legend_plate = False
    else:
        tight = dict(labelspacing=0.28, handletextpad=0.3, borderpad=0.35,
                     borderaxespad=0.5, handlelength=1.2) if legend_compact else \
                dict(handletextpad=0.4, borderaxespad=0.8)
        leg = ax.legend(handles, [" " + l for l in labels], loc="upper left",
                        fontsize=fs(legend_fontsize), frameon=legend_plate,
                        labelcolor=INK_MUTED, **tight)
    for t, lab in zip(leg.get_texts(), labels):
        t.set_text(lab)
    leg.set_zorder(4)
    if legend_plate:
        leg.get_frame().set(facecolor="#f2f1ed", edgecolor="none", alpha=0.94)

    ax.figure.canvas.draw()
    if label_points:
        place_labels(ax, list(zip(d["go"], d["pert"])),
                     [label(i) for i in d.index], lo, hi, fontsize=label_fontsize,
                     reserved=[axes_box(ax, a) for a in (leg, rho_ann, eq)],
                     gap=label_gap)
    return d


def scatter(go_avg, pert_avg, title, subtitle, out):
    """The standalone scatter figure."""
    fig, ax = plt.subplots(figsize=(7.2, 6.6))
    d = scatter_ax(ax, go_avg, pert_avg)
    ax.set_title(f"{title}\n{subtitle}", fontsize=10, color=INK, loc="left", pad=10)
    fig.savefig(out, dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))
    print(d.round(2).sort_values("go").to_string())


def row(panels, go_avg, pert_avg, title, subtitle, caveat, out):
    """The two block heatmaps and the rank scatter, side by side."""
    fig = plt.figure(figsize=(16.4, 7.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.65], wspace=0.5,
                          left=0.05, right=0.985, top=0.83, bottom=0.14)
    axes = [fig.add_subplot(gs[0, i]) for i in range(3)]

    for ax, (raw, col_pct, cols, cmap, ink_thr, cbar_name, panel_title) in zip(
            axes, panels):
        heat_ax(ax, raw, col_pct, cols, cmap, ink_thr)
        heat_cbar(fig, ax, cmap, cbar_name, fraction=0.055, aspect=26)
        ax.set_title(panel_title, fontsize=10, color=INK, loc="left", pad=8)

    scatter_ax(axes[2], go_avg, pert_avg, label_fontsize=6.5)
    axes[2].set_title("C  ·  the two ranks against each other", fontsize=10,
                      color=INK, loc="left", pad=8)

    fig.suptitle(f"{title}\n{subtitle}", fontsize=11, color=INK, x=0.05, ha="left",
                 y=0.975)
    fig.text(0.05, 0.025, caveat, fontsize=7.5, color=INK_MUTED)
    fig.savefig(out, dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))


FINAL_DIR = os.path.join(HERE, "paper", "figures", "final")


def final_panels(panels, go_avg, pert_avg, names, box_data=None):
    """Save each of the three panels as a standalone paper figure."""
    global FS
    os.makedirs(FINAL_DIR, exist_ok=True)
    FS = 2.0
    try:
        for i, (((raw, col_pct, cols, cmap, ink_thr, cbar_name, _), name)) in \
                enumerate(zip(panels, names)):
            if box_data and i < len(box_data) and box_data[i] is not None:
                box_rows(box_data[i], cols, raw.index.tolist(),
                         os.path.join(FINAL_DIR, name))
                continue
            fig, ax = plt.subplots(figsize=(3.2 + 1.35 * len(cols),
                                            0.9 + 0.52 * len(raw)))
            heat_ax(ax, raw, col_pct, cols, cmap, ink_thr)
            heat_cbar(fig, ax, cmap, cbar_name, fraction=0.045, aspect=18)
            fig.savefig(os.path.join(FINAL_DIR, name), dpi=600,
                        bbox_inches="tight", facecolor="white")
            plt.close(fig)
            print("saved ->", os.path.relpath(os.path.join(FINAL_DIR, name), HERE))

        fig, ax = plt.subplots(figsize=(9.9, 9.2))
        scatter_ax(ax, go_avg, pert_avg, label_fontsize=7.7, marker_scale=6.0,
                   show_p=False, short_legend=True, hulls=False, legend_out=True,
                   stat_fontsize=9.5, legend_fontsize=9.5, legend_compact=True,
                   label_gap=0.42, label_points=False)
        fig.savefig(os.path.join(FINAL_DIR, names[2]), dpi=600,
                    bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print("saved ->", os.path.relpath(os.path.join(FINAL_DIR, names[2]), HERE))
    finally:
        FS = 1.0


def main():
    go = {k: dict(v) for k, v in
          (B.SELECTED_GO if A.go else B.SELECTED_GO03).items()}
    pert = {k: dict(v) for k, v in B.SELECTED_PERT.items()}

    go_w = wides(go, [k for k, _, _ in GO_COLS])
    pert_w = wides(pert, [k for k, _, _ in PERT_COLS])
    med = pd.concat([medians(go_w), medians(pert_w)], axis=1)
    med = med.reindex(B.METHODS + [B.BASELINE])

    def pct(col):
        r = col.rank(ascending=True, na_option="keep")
        n = col.notna().sum()
        return (r - 1) / (n - 1) if n > 1 else r * 0 + 0.5

    rank = med.apply(lambda c: c.rank(ascending=False, na_option="keep"))  # 1 = best

    arm = "cosine" if A.coexp else "glasso"
    sweep = ("edge counts 5k / 10k / 20k; CellOracle over its own, sparser ladder"
             if A.topk else "densities 0.05 / 0.10 / 0.15")
    gol = "GO" if A.go else "GO (Jaccard > 0.3)"
    subtitle = (f"colour = within-metric percentile rank; text = median across "
                f"{len(B.DATASETS)} datasets, each averaged over {sweep}")
    prefix = ("topk_" if A.topk else "") + ("cos_" if A.coexp else "")
    suffix = "_sorted" if A.sort else ""

    def coverage(ws):
        """How many panel datasets each cell's median is actually taken over."""
        cnt = pd.DataFrame({k: w.reindex(columns=med.index).notna().sum()
                            for k, w in ws.items()})
        full = int(cnt.max().max())
        span = lambda c: (f"{int(c.min())}" if c.min() == c.max()
                          else f"{int(c.min())}\u2013{int(c.max())}")
        short = [m for m in cnt.index if cnt.loc[m].min() < full]
        n = len(B.DATASETS)
        if len(short) == 1:
            return (f"every method covers all {n} panel datasets except "
                    f"{label(short[0])} ({span(cnt.loc[short[0]])})")
        out = f"coverage runs {span(cnt.stack())} of the {n} panel datasets by method"
        if "CellOracle+raw" in cnt.index:
            out += f" (CellOracle {span(cnt.loc['CellOracle+raw'])})"
        return out

    common = ("medians are over the datasets scored for that cell — "
              + coverage(go_w))
    blocks = [(GO_COLS, CMAP_GO, 0.72, "GO",
               f"{gol} validation by method — {arm} arm", common,
               f"{prefix}{'go' if A.go else 'go03'}_rank_heatmap{suffix}.png"),
              (PERT_COLS, CMAP_PERT, 0.62, "perturb-seq",
               f"perturb-seq validation by method — {arm} arm",
               "medians are over the datasets scored for that cell — the reg_tested "
               "$\\geq$ 10 filter applies to every method, so " + coverage(pert_w),
               f"{prefix}pert_rank_heatmap{suffix}.png")]

    panels = []
    for i, (block_cols, cmap, ink_thr, cbar_name, title, caveat, name) in \
            enumerate(blocks):
        keys = [k for k, _, _ in block_cols]
        raw = med[keys]
        col_pct = pd.DataFrame({k: pct(raw[k]) for k in keys})
        if A.sort:
            order = rank[keys].mean(axis=1, skipna=True).sort_values().index.tolist()
            raw, col_pct = raw.loc[order], col_pct.loc[order]
        draw(raw, col_pct, block_cols, cmap, ink_thr, cbar_name, title, subtitle,
             caveat, os.path.join(HERE, "paper", "figures", name))
        dots(raw, col_pct, block_cols, cmap, cbar_name, title, subtitle, caveat,
             os.path.join(HERE, "paper", "figures",
                          name.replace("_rank_heatmap", "_rank_dots")))
        print(raw.round(3).to_string())
        panels.append((raw, col_pct, block_cols, cmap, ink_thr, cbar_name,
                       f"{'AB'[i]}  ·  {gol if i == 0 else 'perturb-seq'}"))

    go_avg = rank[[k for k, _, _ in GO_COLS]].mean(axis=1, skipna=True)
    pert_avg = rank[[k for k, _, _ in PERT_COLS]].mean(axis=1, skipna=True)
    scatter(go_avg, pert_avg,
            f"{gol} rank vs perturb-seq rank by method — {arm} arm",
            f"mean rank over each block's 3 metrics; median across "
            f"{len(B.DATASETS)} datasets, each averaged over {sweep}",
            os.path.join(HERE, "paper", "figures",
                         f"{prefix}{'go' if A.go else 'go03'}_pert_rank_scatter.png"))

    final_panels(panels, go_avg, pert_avg,
                 [f"{prefix}{'go' if A.go else 'go03'}_rank_heatmap{suffix}.png",
                  f"{prefix}pert_rank_heatmap{suffix}.png",
                  f"{prefix}{'go' if A.go else 'go03'}_pert_rank_scatter{suffix}.png"],
                 box_data=[go_w, pert_w])

    row(panels, go_avg, pert_avg,
        f"{gol} and perturb-seq validation by method — {arm} arm",
        f"A, B: colour = within-metric percentile rank, text = median across "
        f"{len(B.DATASETS)} datasets, each averaged over {sweep}; rows ordered by "
        f"that block's mean rank.  C: those two mean ranks, one point per method.",
        blocks[1][5],
        os.path.join(HERE, "paper", "figures",
                     f"{prefix}{'go' if A.go else 'go03'}_pert_rank_row.png"))


if __name__ == "__main__":
    main()
