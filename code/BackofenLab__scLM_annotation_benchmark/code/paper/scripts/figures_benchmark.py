"""Figure 2 and Supplementary Figures S1 to S3: the benchmark results.

Figure 2 ranks every run (A), shows balanced accuracy per family and setting over all datasets (B)
and per dataset (C), and where the cells of each subcategory go from their prediction category
without the list to that with it (D). S1 shows how much of the scores rests on the curated mapping,
S2 the prediction categories per family, per dataset and their change from U to C, and S3 how alike
the metrics rank the methods. The inputs are the benchmark metrics, the confusion pairs and, for
Figure 2D and S2C and D, the stored predictions, mapped and scored per cell; figures.py builds the
figures.
"""
from __future__ import annotations

import functools

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea

import paths
from methods import (ANSWER_TYPES, CATEGORY_TIERS, CHANCE_MODEL, DATASET_ORDER, FAMILIES,
                     MAPPING_ROWS, METRIC_GROUPS, REGIME_SHORT, _answer_shares,
                     _benchmark_pairs, _display, _group_means, _mapping_scores, _needs_mapping,
                     benchmark_cells, categorize_model, category_transitions, dataset_label,
                     derive_mode, model_base, model_tier)
from plot_results import category_sankey
from style import (ANSWER_TYPE_STYLE, FAMILY_COLORS, FS_LABEL, FS_LEGEND, FS_POINT, RC,
                   SETTING_KEY, _family_key, _harmonize, _paired_rows, _panel_letters,
                   _place_point_labels, _save, _stacked_shares, _tier_marker, _tiered_offsets)

# The chance level, black and heavier than the grid so that it reads over the bars.
CHANCE_LINE = dict(linestyle="--", linewidth=1.2, color="black")
# One dot per dataset, light for a score without the curated mapping.
DOT_SIZE, DOT_COLOR, DOT_COLOR_NO_MAPPING = 6, "0.15", "0.6"
# Where _list_effect_panel tries a method's name, in points from its marker, in order.
LABEL_CANDIDATES = [(0, 12, "center", "bottom"), (0, 20, "center", "bottom"),
                    (0, 28, "center", "bottom"), (-12, 0, "right", "center"),
                    (12, 0, "left", "center"), (-10, 8, "right", "bottom"),
                    (10, 8, "left", "bottom"), (0, -12, "center", "top"),
                    (-20, 0, "right", "center"), (20, 0, "left", "center")]
# The subcategories in the order of the figures: (family, subcategory, name).
SUBCATEGORIES = [(family, tier, f"{name}, {label}") for family, name in FAMILIES
                 for tier, label, *_ in CATEGORY_TIERS[family]]
# The categories that S2C pools, with their colours, and the titles of the panels of S2D.
POOLED = [(["exact", "finer", "coarser", "broad"], "#4d9b59"),
          (["other"], ANSWER_TYPE_STYLE["other"][1]), (["none"], ANSWER_TYPE_STYLE["none"][1])]
CHANGE_TITLES = {"exact": "exact\ntype", "coarser": "coarser, specific\n(e.g. T cell)",
                 "broad": "coarser, broad\n(e.g. neuron)", "finer": "finer\ntype",
                 "other": "another\ncell type", "none": "no usable\nprediction"}


def _ranked_panel(ax, df):
    """Balanced accuracy of every run, best first; the dots are the datasets in DATASET_ORDER."""
    runs = df[df["model"].map(categorize_model) != "chance"]
    wide = runs.pivot_table(index="model", columns="dataset", values="balanced_accuracy")
    wide = wide[DATASET_ORDER].loc[wide.mean(axis=1).sort_values(ascending=False).index]
    x = np.arange(len(wide))
    for xi, model in enumerate(wide.index):
        unconstrained = derive_mode(model) == "unconstrained"
        ax.bar(xi, wide.loc[model].mean(), width=0.8, color=FAMILY_COLORS[categorize_model(model)],
               hatch="///" if unconstrained else None, linewidth=0.5,
               edgecolor="black" if unconstrained else "white", zorder=3)
    for offset, dataset in zip(np.linspace(-0.27, 0.27, len(DATASET_ORDER)), DATASET_ORDER):
        ax.scatter(x + offset, wide[dataset], s=DOT_SIZE, color=DOT_COLOR, linewidth=0, zorder=4)
    chance = df.loc[df["model"] == CHANCE_MODEL, "balanced_accuracy"].mean()
    ax.axhline(chance, zorder=5, **CHANCE_LINE)
    ax.set_xticks(x)
    # The hatching gives the setting, so the names carry no U or C.
    ax.set_xticklabels([_display(model_base(m)) for m in wide.index], rotation=45, ha="right",
                       rotation_mode="anchor")
    ax.set_xlim(-0.6, len(wide) - 0.4)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Balanced accuracy")
    ax.grid(axis="y", linestyle=":", alpha=0.5)
    sns.despine(ax=ax)


def _category_layout(family, members):
    """The points of one family: the members ordered by subcategory, their x offsets around the
    family's column, and per subcategory ``(slice of the members, marker, area)``."""
    ordered, segments = [], []
    for tier, _name, marker, size in CATEGORY_TIERS[family]:
        group = sorted(m for m in members if model_tier(m) == tier)
        if group:
            segments.append((slice(len(ordered), len(ordered) + len(group)), marker, size))
            ordered.extend(group)
    offsets = _tiered_offsets([sl.stop - sl.start for sl, _marker, _size in segments])
    return ordered, offsets, segments


def _list_effect_panel(ax, frame, title):
    """Balanced accuracy of every method in ``frame`` in both settings: per family a column of
    each setting, the two runs of a method joined by a line, the chance level dashed and the best
    constrained run of each family named."""
    per_model = frame["balanced_accuracy"].groupby(frame["model"]).mean()
    chance = float(per_model.loc[CHANCE_MODEL])
    scores = {}
    for model, value in per_model.items():
        family = categorize_model(model)
        if family != "chance":
            scores.setdefault((family, model_base(model)), {})[derive_mode(model)] = float(value)

    tick_pos, tick_lab, points = [], [], {}
    for i, (family, _name) in enumerate(FAMILIES):
        ordered, offsets, segments = _category_layout(
            family, sorted(base for (f, base) in scores if f == family))
        offsets = offsets * 0.6  # two columns share the family's slot
        column = {"unconstrained": i - 0.25, "constrained": i + 0.25}
        for j, base in enumerate(ordered):
            run = scores[(family, base)]
            ax.plot([column["unconstrained"] + offsets[j], column["constrained"] + offsets[j]],
                    [run["unconstrained"], run["constrained"]], color="0.62", linewidth=0.7,
                    zorder=2)
        for mode in ("unconstrained", "constrained"):
            for sl, marker, size in segments:
                idx = range(sl.start, sl.stop)
                ax.scatter([column[mode] + offsets[j] for j in idx],
                           [scores[(family, ordered[j])][mode] for j in idx],
                           s=size, marker=marker, color=FAMILY_COLORS[family],
                           edgecolor="white", linewidth=0.5, zorder=4)
                points.update({(ordered[j], mode): (column[mode] + offsets[j],
                                                    scores[(family, ordered[j])][mode],
                                                    np.sqrt(size) / 2) for j in idx})
            tick_pos.append(column[mode])
            tick_lab.append(REGIME_SHORT[mode])

    ax.set_xticks(tick_pos)
    ax.set_xlim(-0.62, len(FAMILIES) - 0.38)
    below = mtransforms.blended_transform_factory(ax.transData, ax.transAxes)
    for i, (_family, name) in enumerate(FAMILIES):
        ax.text(float(i), -0.13, name, transform=below, ha="center", va="top",
                fontsize=FS_POINT + 1)
    ax.set_ylim(0, 1)
    ax.axhline(chance, zorder=3, **CHANCE_LINE)
    ax.grid(axis="y", linestyle=":", alpha=0.5)
    sns.despine(ax=ax)
    _harmonize(ax, text_size=FS_POINT + 1)
    ax.set_xticklabels(tick_lab, fontweight="bold", fontsize=FS_LABEL)
    ax.set_title(title, fontsize=FS_LABEL)

    best = {}
    for (base, mode), (x, y, _r) in points.items():
        family = categorize_model(base)
        if mode == "constrained" and y > best.get(family, ("", 0, -1))[2]:
            best[family] = (base, x, y)

    # A name goes centred above its marker first, then beside it.
    def family_points(family):
        return [(px, py) for (b, _m), (px, py, _r) in points.items()
                if categorize_model(b) == family]

    llm_centre = np.mean([px for px, _py in family_points("LLM")])
    ax.figure.canvas.draw()  # the final axes position, to turn data offsets into points
    to_points = 72.0 / ax.figure.dpi
    labels = []
    for family, (base, x, y) in best.items():
        label = (_display(base), x, y, "0.15")
        if family == "LLM" and y < 0.85:
            (x0, y0), (x1, y1) = ax.transData.transform([(x, y), (llm_centre, y + 0.05)])
            dx, dy = (x1 - x0) * to_points, (y1 - y0) * to_points
            label += ([(dx, dy + lift, "center", "bottom") for lift in (0, 8, 16)]
                      + LABEL_CANDIDATES,)
        elif family == "scLLM":
            scllm = family_points("scLLM")
            top = (np.mean([px for px, _py in scllm]), max(py for _px, py in scllm))
            (x0, y0), (x1, y1) = ax.transData.transform([(x, y), top])
            dx, dy = (x1 - x0) * to_points, (y1 - y0) * to_points
            label += (LABEL_CANDIDATES[:3]
                      + [(dx, dy + lift, "center", "bottom") for lift in (12, 20, 28)]
                      + LABEL_CANDIDATES[3:],)
        labels.append(label)
    _place_point_labels(ax, labels, list(points.values()), FS_POINT,
                        candidates=LABEL_CANDIDATES, leader_min=0)


def _mapping_panel(ax, pairs):
    """Balanced accuracy with the curated mapping (filled) and counting only the predictions that
    needed none (open), per family and setting, averaged over the methods and the datasets."""
    means = _group_means(_mapping_scores(pairs).groupby("model").mean(), MAPPING_ROWS)
    _paired_rows(ax, means, MAPPING_ROWS, "without", "with")
    ax.set_xlim(0, 0.6)
    ax.set_xlabel("Balanced accuracy (averaged over methods and datasets)")
    ax.legend(handles=[
        plt.Line2D([], [], linestyle="none", marker="o", markerfacecolor="white",
                   markeredgecolor="0.3", markersize=7, label="no curated mapping"),
        plt.Line2D([], [], linestyle="none", marker="o", color="0.3", markersize=7,
                   label="with curated mapping")],
        loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, fontsize=FS_LEGEND,
        borderaxespad=0, borderpad=0)


def _lineage_panel(ax, pairs):
    """Where the predictions sit in the Cell Ontology relative to the true type, per family and
    setting, averaged over the methods and the datasets."""
    shares = _group_means(_answer_shares(pairs).groupby("model").mean(), MAPPING_ROWS)
    y = np.arange(len(MAPPING_ROWS))[::-1]
    _stacked_shares(ax, shares, y)
    ax.set_yticks(y)
    ax.set_yticklabels(shares.index)
    ax.set_ylim(-0.6, len(MAPPING_ROWS) - 0.4)
    ax.set_xlabel("Share of cells (averaged over cell types, methods and datasets)")


@functools.cache
def _setting_transitions(runs):
    """Share of the cells per subcategory (``group``), prediction category without the list
    (``category_a``) and with it (``category_b``), averaged over the cell types of each run, then
    over the datasets of each method and over the methods. ``runs`` holds ``(method, dataset)``
    pairs, whose predictions in both settings are mapped and scored per cell."""
    from util.cell_ontology_similarity import load_ontology_context
    label_index, taxonomy = load_ontology_context(paths.REPO / "cache")
    per_run = {}
    for base, dataset in sorted(runs):
        u, c = (benchmark_cells(f"{base}_{mode}", dataset, label_index, taxonomy)
                .set_index("cell_id") for mode in ("unconstrained", "constrained"))
        per_run[base, dataset] = category_transitions(u, c)
    per_method = pd.DataFrame(per_run).T.groupby(level=0).mean()
    names = {(family, tier): name for family, tier, name in SUBCATEGORIES}
    group = per_method.index.map(lambda base: names[categorize_model(base), model_tier(base)])
    return (per_method.groupby(group).mean().rename_axis("group")
            .stack(["category_a", "category_b"], future_stack=True))


def _transitions(df):
    """``_setting_transitions`` of the runs in ``df``."""
    pairs = _benchmark_pairs(df)
    return _setting_transitions(frozenset(zip(pairs["model"].map(model_base), pairs["dataset"])))


def _category_patches(labels):
    """A legend patch per prediction category, named by ``labels``."""
    return [mpatches.Patch(facecolor=ANSWER_TYPE_STYLE[k][1], edgecolor="0.3", linewidth=0.4,
                           label=labels[k]) for k in ANSWER_TYPES]


def _setting_key(ax):
    """The two settings and the chance level, in the top right of ``ax``."""
    ax.legend(handles=[
        mpatches.Patch(facecolor="0.75", edgecolor="white", label=SETTING_KEY["constrained"]),
        mpatches.Patch(facecolor="0.75", edgecolor="black", hatch="///",
                       label=SETTING_KEY["unconstrained"]),
        plt.Line2D([], [], label="chance (random, stratified)", **CHANCE_LINE)],
        loc="upper right", ncol=2, frameon=False, fontsize=FS_LEGEND, columnspacing=1.8,
        handlelength=1.6, borderaxespad=0.3)


def _marker_title(ax, family, tier):
    """The subcategory's marker and the family's name, centred above ``ax``."""
    marker = next(m for t, _label, m, _size in CATEGORY_TIERS[family] if t == tier)
    # One box size for every marker, so that all names sit on the same line.
    area = DrawingArea(13, 13, 0, 0)
    area.add_artist(plt.Line2D([6.5], [6.5], marker=marker, markersize=11 if marker == "*" else 7,
                               color=FAMILY_COLORS[family], linestyle="none"))
    name = TextArea(dict(FAMILIES)[family], textprops=dict(fontsize=FS_LABEL))
    ax.add_artist(AnchoredOffsetbox(loc="lower center", frameon=False, pad=0, borderpad=0,
                                    child=HPacker(children=[area, name], align="center", pad=0,
                                                  sep=4),
                                    bbox_to_anchor=(0.5, 1.1), bbox_transform=ax.transAxes))


def _span_like(fig, gridspec, axes, reference, rounds=3):
    """Widen or narrow ``gridspec`` until ``axes``, labels included, span the same width of the
    figure as what is drawn in the axes of ``reference``, which have no axis lines."""
    for _ in range(rounds):
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        inv = fig.transFigure.inverted()
        boxes = [a.get_tightbbox(renderer).transformed(inv) for a in axes]
        drawn = [item.get_window_extent(renderer).transformed(inv) for a in reference
                 for item in (*a.texts, *a.patches, *a.artists)]
        x0, x1 = min(b.x0 for b in boxes), max(b.x1 for b in boxes)
        t0, t1 = min(b.x0 for b in drawn), max(b.x1 for b in drawn)
        gridspec.update(left=gridspec.left + t0 - x0, right=gridspec.right + t1 - x1)


def _value_labels(ax, y, values):
    """Each change from 0.005 on, signed, at the end of its bar."""
    for yi, value in zip(y, values):
        if abs(value) >= 0.005:
            ax.text(value + (0.008 if value > 0 else -0.008), yi, f"{value:+.2f}",
                    ha="left" if value > 0 else "right", va="center", fontsize=6.5)


def _category_changes(fig, cell, transitions):
    """Into the gridspec ``cell``: the change from U to C per subcategory of the pooled categories
    of POOLED, then one panel per prediction category. Returns the axes."""
    names = [name for *_, name in SUBCATEGORIES]
    margins = [transitions.groupby(level=["group", side]).sum().unstack()
               .reindex(index=names, columns=ANSWER_TYPES)
               for side in ("category_a", "category_b")]
    change = margins[1] - margins[0]
    limit = np.ceil(change.abs().max().max() / 0.05) * 0.05 + 0.05
    rows = np.arange(len(names))[::-1]
    grid = cell.subgridspec(1, 8, width_ratios=[1.5, 0.22, 1, 1, 1, 1, 1, 1], wspace=0.14)
    ax_pooled = fig.add_subplot(grid[0, 0])
    height = 0.8 / len(POOLED)
    for i, (members, color) in enumerate(POOLED):
        y = rows + 0.4 - height * (i + 0.5)
        pooled = change[members].sum(axis=1)
        ax_pooled.barh(y, pooled, height=height * 0.88, color=color, edgecolor="0.3",
                       linewidth=0.4, zorder=2)
        _value_labels(ax_pooled, y, pooled)
    ax_pooled.set_title("exact, finer and coarser\ntypes pooled", fontsize=FS_LEGEND)
    axes = [ax_pooled]
    for j, key in enumerate(ANSWER_TYPES):
        ax = fig.add_subplot(grid[0, j + 2], sharey=ax_pooled)
        ax.barh(rows, change[key], height=0.6, color=ANSWER_TYPE_STYLE[key][1], edgecolor="0.3",
                linewidth=0.4, zorder=2)
        _value_labels(ax, rows, change[key])
        ax.set_title(CHANGE_TITLES[key], fontsize=FS_LEGEND)
        ax.tick_params(labelleft=False)
        axes.append(ax)
    for ax in axes:
        for separator in rows[:-1] - 0.5:
            ax.axhline(separator, color="0.88", linewidth=0.6, zorder=0)
        ax.axvline(0, color="0.2", linewidth=0.8, zorder=1)
        ax.set_xlim(-limit, limit)
        ax.set_xticks([-0.2, 0.0, 0.2])
        ax.set_ylim(-0.55, len(names) - 0.45)
        ax.grid(axis="x", color="0.92", linewidth=0.6, zorder=0)
        ax.tick_params(axis="x", labelsize=FS_POINT)
        ax.tick_params(axis="y", length=0)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    ax_pooled.set_yticks(rows)
    ax_pooled.set_yticklabels(names, fontsize=FS_LEGEND)
    return axes


def figure_benchmark(df, out_path, dpi):
    """Figure 2: every run ranked (A), balanced accuracy per family and setting over all datasets
    (B) and per dataset (C), and where the cells of each subcategory go from their prediction
    category without the list to that with it (D)."""
    transitions = _transitions(df)
    with plt.rc_context(RC):
        fig = plt.figure(figsize=(12.2, 15.4))
        # A, its run names, B and C, their family names, the key of B and C, D's titles, D and its
        # key.
        outer = fig.add_gridspec(9, 1, height_ratios=[3.3, 1.6, 0.6, 2.8, 0.85, 1.2, 0.8, 3.2,
                                                      0.55],
                                 hspace=0, left=0.075, right=0.985)
        ax_a = fig.add_subplot(outer[0])
        _ranked_panel(ax_a, df)
        _setting_key(ax_a)
        ax_key = fig.add_subplot(outer[5])
        ax_key.axis("off")
        _family_key(ax_key, [plt.Line2D([], [], color="0.62", linewidth=0.7, label="same method"),
                             plt.Line2D([], [], label="chance (random, stratified)",
                                        **CHANCE_LINE)], spacing=3.0, loc="upper center")

        middle = outer[3].subgridspec(1, 5, wspace=0.08)
        panels = [fig.add_subplot(middle[0, 0])]
        panels += [fig.add_subplot(middle[0, i], sharey=panels[0]) for i in range(1, 5)]
        _list_effect_panel(panels[0], df, "All four datasets")
        panels[0].set_ylabel("Balanced accuracy")
        for ax, dataset in zip(panels[1:], DATASET_ORDER):
            _list_effect_panel(ax, df[df["dataset"] == dataset], dataset_label(dataset))
            ax.tick_params(labelleft=False)

        # D has no y axis, so it takes the full width of the figure.
        cell = outer[7].get_position(fig)
        flows = fig.add_gridspec(1, len(SUBCATEGORIES), left=0.006, right=0.997, bottom=cell.y0,
                                 top=cell.y1, wspace=0.03)
        sankeys = []
        for i, (family, tier, name) in enumerate(SUBCATEGORIES):
            ax = fig.add_subplot(flows[0, i])
            category_sankey(ax, transitions.loc[name].unstack()
                             .reindex(index=ANSWER_TYPES, columns=ANSWER_TYPES))
            _marker_title(ax, family, tier)
            sankeys.append(ax)
        ax_legend = fig.add_subplot(outer[8])
        ax_legend.axis("off")
        labels = {k: label.replace("\n", " ") for k, (label, _color) in ANSWER_TYPE_STYLE.items()}
        ax_legend.legend(handles=_category_patches({**labels, "exact": "exact cell type"}),
                         loc="lower center", ncol=len(ANSWER_TYPES), frameon=False,
                         fontsize=FS_LEGEND, handlelength=1.6, columnspacing=1.8)
        _span_like(fig, outer, [ax_a, *panels], sankeys)
        _panel_letters(fig, [(ax_a, "A"), (panels[0], "B"), (panels[1], "C")],
                       followers=[(sankeys[0], "D", ax_a)])
        return _save(fig, out_path, dpi)


def figure_harmonization(df, out_path, dpi):
    """Supplementary Figure S1: balanced accuracy without and with the curated mapping per family
    and setting (A), and per method and setting the share of cells whose prediction needed the
    mapping (B) and balanced accuracy without and with it (C), the rows ordered by the gap within
    each setting."""
    pairs = _benchmark_pairs(df)
    scores = _mapping_scores(pairs).rename(columns={"without": "ba_direct", "with": "ba_mapped"})
    scores["needs_mapping"] = _needs_mapping(pairs)
    d = df.merge(scores.reset_index(), on=["model", "dataset"], how="left")
    d["base"] = d["model"].map(model_base)
    d["cat"] = d["model"].map(categorize_model)
    d["regime"] = d["model"].map(derive_mode)
    d = d[d["cat"] != "chance"]

    def _agg(frame):
        out = (frame.groupby(["base", "cat"], as_index=False)
                    .agg(model=("model", "first"), needs=("needs_mapping", "mean"),
                         raw=("ba_direct", "mean"), mapped=("ba_mapped", "mean")))
        out["lift"] = out["mapped"] - out["raw"]
        return out.sort_values("lift", ascending=False).reset_index(drop=True)

    gap = 1.9  # blank rows between the blocks of the two settings, with room for the heading
    blocks, rows, pos = [], [], 0.0
    for mode in ("unconstrained", "constrained"):
        pos += gap
        block = _agg(d[d["regime"] == mode])
        blocks.append((mode, pos - 1.0))
        for _, r in block.iterrows():
            rows.append({**r.to_dict(), "ypos": pos, "regime": mode})
            pos += 1
    agg = pd.DataFrame(rows)

    with plt.rc_context(RC):
        fig = plt.figure(figsize=(12.2, 16.0))
        # A, its axis label, B and C, their axis labels, then the key across the full width.
        outer = fig.add_gridspec(5, 1, height_ratios=[2.3, 1.1, 11.6, 1.25, 0.9], hspace=0,
                                 left=0.15, right=0.985)
        # A leaves room for its key on the right.
        ax_a = fig.add_subplot(outer[0].subgridspec(1, 2, width_ratios=[0.7, 0.3],
                                                     wspace=0.0)[0, 0])
        _mapping_panel(ax_a, pairs)
        # B carries one bounded share and is narrow; C is read off segment lengths and gets the
        # width. The gap keeps B's last tick label clear of C's first.
        top = outer[2].subgridspec(1, 2, width_ratios=[0.52, 1.0], wspace=0.08)
        ax_b = fig.add_subplot(top[0, 0])
        ax_c = fig.add_subplot(top[0, 1], sharey=ax_b)
        ax_key = fig.add_subplot(outer[4])
        ax_key.axis("off")

        y = agg["ypos"].to_numpy()
        colors = [FAMILY_COLORS[c] for c in agg["cat"]]

        def _cells(row, column):
            """The four per-dataset values behind one drawn row, matched on method and setting."""
            return d.loc[(d["base"] == row["base"]) & (d["regime"] == row["regime"]),
                         column].dropna()

        def _dots(ax, values, yy, color):
            ax.scatter(values, np.full(len(values), yy), s=DOT_SIZE, color=color, linewidths=0,
                       zorder=3)

        ax_b.barh(y, agg["needs"], height=0.62, color=colors, alpha=0.85, zorder=2)
        for (_, row), yy in zip(agg.iterrows(), y):
            _dots(ax_b, _cells(row, "needs_mapping"), yy, DOT_COLOR)
        ax_b.set_xlim(0, 1.04)
        ax_b.set_xticks(np.arange(0, 1.01, 0.2))
        ax_b.set_xlabel("Share of cells whose prediction needs\nthe curated mapping")

        # The datasets as dots, light without the curated mapping and dark with it, the dark ones
        # drawn second so that they cover an equal light one.
        for (_, r), yy in zip(agg.iterrows(), y):
            col = FAMILY_COLORS[r["cat"]]
            _dots(ax_c, _cells(r, "ba_direct"), yy, DOT_COLOR_NO_MAPPING)
            _dots(ax_c, _cells(r, "ba_mapped"), yy, DOT_COLOR)
            ax_c.plot([r["raw"], r["mapped"]], [yy, yy], color=col, lw=1.8, alpha=0.95, zorder=2)
            ax_c.scatter(r["raw"], yy, s=34, facecolor="white", edgecolor=col, linewidths=1.3,
                         zorder=4)
            ax_c.scatter(r["mapped"], yy, s=46, marker=_tier_marker(r["model"])[0], color=col,
                         zorder=4)
        ax_c.set_xlabel("Balanced accuracy (averaged over datasets)")
        # Bounded by the per-dataset values, which reach beyond the means.
        ax_c.set_xlim(-0.02, float(np.nanmax([d["ba_direct"].max(), d["ba_mapped"].max()]))
                      + 0.04)

        ax_b.set_yticks(y)
        ax_b.set_yticklabels([_display(b) for b in agg["base"]])
        ax_b.set_ylim(agg["ypos"].max() + 1.0, 0.0)  # inverted: the first block on top
        plt.setp(ax_c.get_yticklabels(), visible=False)
        for ax in (ax_b, ax_c):
            ax.grid(axis="x", color="0.9", lw=0.6, zorder=0)
            ax.set_axisbelow(True)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
        for ax in (ax_a, ax_b, ax_c):
            _harmonize(ax)
        # The headings of the two blocks sit in the blank rows, just right of the left spine.
        trans = mtransforms.blended_transform_factory(ax_b.transAxes, ax_b.transData)
        for title, head_y in blocks:
            ax_b.text(0.02, head_y, title, transform=trans, ha="left", va="center",
                      fontsize=FS_LEGEND, fontweight="bold", color="0.25")

        dot = dict(linestyle="none", marker="o", markersize=np.sqrt(DOT_SIZE))
        _family_key(ax_key, [
            plt.Line2D([], [], linestyle="none", marker="o", markersize=7,
                       markerfacecolor="white", markeredgecolor="0.3", markeredgewidth=1.3,
                       label="no curated mapping"),
            plt.Line2D([], [], linestyle="none", marker="o", markersize=7, color="0.3",
                       label="with curated mapping"),
            plt.Line2D([], [], color=DOT_COLOR, label="one dataset", **dot),
            plt.Line2D([], [], color=DOT_COLOR_NO_MAPPING,
                       label="one dataset, no curated mapping", **dot)], spacing=2.0)

        _panel_letters(fig, [(ax_a, "A"), (ax_b, "B"), (ax_c, "C")])
        return _save(fig, out_path, dpi)


def figure_answer_types(df, out_path, dpi):
    """Supplementary Figure S2: where the predictions sit in the Cell Ontology per family and
    setting (A) and per dataset (B), and their change from U to C per subcategory, pooled (C) and
    per prediction category (D)."""
    pairs = _benchmark_pairs(df)
    per_run = _answer_shares(pairs)
    transitions = _transitions(df)
    with plt.rc_context(RC):
        fig = plt.figure(figsize=(12.2, 15.8))
        # A, its axis label, B, its axis label, C and D, their axis label, then the key.
        outer = fig.add_gridspec(7, 1, height_ratios=[2.0, 0.95, 6.6, 1.7, 3.0, 1.05, 0.45],
                                 hspace=0, left=0.215, right=0.99)
        ax_a = fig.add_subplot(outer[0])
        _lineage_panel(ax_a, pairs)

        # B: the rows of MAPPING_ROWS for each dataset, the dataset's name above its block.
        ax_b = fig.add_subplot(outer[2])
        blocks = [_group_means(per_run.xs(dataset, level="dataset"), MAPPING_ROWS)
                  for dataset in DATASET_ORDER]
        step = len(MAPPING_ROWS) + 1.4
        y = np.concatenate([-(i * step + np.arange(len(MAPPING_ROWS)))
                            for i in range(len(blocks))])
        _stacked_shares(ax_b, pd.concat(blocks), y)
        ax_b.set_yticks(y)
        ax_b.set_yticklabels([row[2] for _ in blocks for row in MAPPING_ROWS])
        heads = mtransforms.blended_transform_factory(ax_b.transAxes, ax_b.transData)
        for i, dataset in enumerate(DATASET_ORDER):
            ax_b.text(0.0, -i * step + 0.75, dataset_label(dataset), transform=heads, ha="left",
                      va="bottom", fontsize=FS_LEGEND, fontweight="bold")
        ax_b.set_ylim(y.min() - 0.6, 1.4)
        ax_b.set_xlabel("Share of cells (averaged over cell types and methods)")
        for ax in (ax_a, ax_b):
            _harmonize(ax, text_size=FS_LEGEND)

        axes = _category_changes(fig, outer[4], transitions)
        cell = outer[4].get_position(fig)
        fig.text((cell.x0 + cell.x1) / 2, cell.y0 - 0.026,
                 "Change in the share of cells from U to C "
                 "(averaged over cell types, methods and datasets)",
                 ha="center", va="top", fontsize=FS_LABEL)
        ax_legend = fig.add_subplot(outer[6])
        ax_legend.axis("off")
        pooled = mpatches.Patch(facecolor=POOLED[0][1], edgecolor="0.3", linewidth=0.4,
                                label="exact, finer or coarser\ntype (pooled)")
        ax_legend.legend(handles=[pooled, *_category_patches(
            {k: label for k, (label, _color) in ANSWER_TYPE_STYLE.items()})], loc="center",
            ncol=len(ANSWER_TYPES) + 1, frameon=False, fontsize=FS_LEGEND, handlelength=1.4,
            columnspacing=1.3)
        _panel_letters(fig, [(ax_a, "A"), (ax_b, "B"), (axes[0], "C"), (axes[1], "D")])
        return _save(fig, out_path, dpi)


def figure_metric_agreement(df, out_path, dpi):
    """Supplementary Figure S3: Spearman correlation of the metrics over the runs within each
    dataset, averaged over the datasets, so that the difficulty of a dataset does not enter."""
    runs = df[df["model"].map(categorize_model) != "chance"]
    keys = [key for _, group in METRIC_GROUPS for key, _ in group]
    names = [name for _, group in METRIC_GROUPS for _, name in group]
    per_dataset = [g[keys].corr(method="spearman") for _, g in runs.groupby("dataset")]
    corr = (sum(per_dataset) / len(per_dataset)).to_numpy()
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(8.0, 6.8))
        image = ax.imshow(np.ma.array(corr, mask=np.triu(np.ones_like(corr, dtype=bool), 1)),
                          cmap="viridis", vmin=0.5, vmax=1.0)
        for i in range(len(keys)):
            for j in range(i + 1):
                ax.text(j, i, f"{corr[i, j]:.2f}", ha="center", va="center",
                        fontsize=FS_POINT + 1, color="white" if corr[i, j] < 0.8 else "black")
        ax.set_xticks(range(len(keys)))
        ax.set_xticklabels(names, rotation=45, ha="right", rotation_mode="anchor")
        ax.set_yticks(range(len(keys)))
        ax.set_yticklabels(names)
        edge = -0.5
        for _, group in METRIC_GROUPS[:-1]:  # white rules between the groups
            edge += len(group)
            ax.axhline(edge, color="white", linewidth=2.5)
            ax.axvline(edge, color="white", linewidth=2.5)
        for spine in ax.spines.values():
            spine.set_visible(False)
        bar = fig.colorbar(image, ax=ax, fraction=0.045, pad=0.03)
        bar.set_label("Spearman correlation")
        return _save(fig, out_path, dpi)
