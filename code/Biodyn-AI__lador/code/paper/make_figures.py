"""Figures for the Lador model paper.

Every number drawn here is quoted in the paper. Each comes from codebase/route_a/scgpt/BENCHMARK.md,
from a JSON file under runs/grn_benchmark/, from the mechinterp/ result files, or from a table of the
paper that cites one of these. No number is computed here; this script only draws.

Figures are drawn at the width at which they are printed (16 cm of text width), so a font size set
here is the printed size, and no text is smaller than 7 pt. Colours: Lador models orange, other
foundation models blue, classical methods dark grey, null baselines light grey. Each group also has
its own marker in dot plots and its own fill in bar plots, so the groups stay apart in black-and-white
print.
"""
import os
from decimal import Decimal, ROUND_HALF_UP
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT, exist_ok=True)

TEXT_W = 6.3   # printed text width in inches (16 cm)

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 200, "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
    "font.family": "DejaVu Sans",
    "axes.edgecolor": "#4C4D4F", "axes.linewidth": 0.9,
    "text.color": "#161616", "axes.labelcolor": "#161616",
    "xtick.color": "#4C4D4F", "ytick.color": "#4C4D4F",
    "hatch.linewidth": 0.8,
    "pdf.fonttype": 42,
})


def strip(ax, left=True):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    if not left:
        ax.spines["left"].set_visible(False)


ORANGE  = "#F15F22"   # Lador models
BLUE    = "#3A82B5"   # other foundation models
GRAY    = "#4C4D4F"   # classical methods
LIGHT   = "#C9CBCE"   # null baselines: random scores, the untrained copy, random directions
NIGHT   = "#161616"   # rules, chance lines, text
ALICE   = "#EDF2F7"   # grid
NEUTRAL = "#8C8E92"   # properties of a dataset, not of a method

# One style per group: colour, marker in dot plots, hatch in bar plots.
GROUPS = {
    "lador":     dict(color=ORANGE, marker="o", hatch=None),
    "other":     dict(color=BLUE,   marker="s", hatch="////"),
    "classical": dict(color=GRAY,   marker="D", hatch=None),
    "null":      dict(color=LIGHT,  marker="^", hatch=None),
}


def bar_kw(group, **extra):
    """Fill of one bar: the group colour, with white hatching for other foundation models."""
    g = GROUPS[group]
    kw = dict(color=g["color"], linewidth=0)
    if g["hatch"]:
        kw.update(hatch=g["hatch"], edgecolor="white")
    kw.update(extra)
    return kw


def dot_kw(group):
    """Marker of one dot: the group colour and shape; light markers get a dark edge."""
    g = GROUPS[group]
    return dict(marker=g["marker"], color=g["color"],
                edgecolor=NIGHT if group == "null" else g["color"], linewidths=0.6)


def title(ax, letter, text):
    """Left-aligned panel title led by a bold panel letter, matching (a), (b), (c) in captions."""
    ax.set_title(r"$\mathbf{" + letter + r"}$   " + text, loc="left")


def fmt3(v):
    """A value rounded half up to three decimals, as in the tables (0.8115 prints as 0.812)."""
    return str(Decimal(str(v)).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))


def bold_lador(labels, groups):
    """Set the tick labels of Lador rows in bold."""
    for t, g in zip(labels, groups):
        if g == "lador":
            t.set_fontweight("bold")


def dots(ax, rows, dx):
    """Horizontal dot plot of (label, group, value) rows, top row first, value written beside each dot."""
    y = np.arange(len(rows))[::-1]
    for yy, (lab, grp, v) in zip(y, rows):
        ax.scatter([v], [yy], s=34, zorder=3, **dot_kw(grp))
        ax.text(v + dx, yy, fmt3(v), va="center", ha="left", fontsize=7)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    bold_lador(ax.get_yticklabels(), [r[1] for r in rows])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=ALICE, lw=0.9)
    ax.tick_params(axis="y", length=0)
    strip(ax, left=False)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=220)
    plt.close(fig)
    print("wrote", name)


# ============================================================================ Figure 1
# (b) The closed form of the bilinear block and the interaction score I(g,h). The two checks are from
# mechinterp/t2_closedform.json: algebraic median relative error 1.2e-15 at layer 10, behavioural
# Pearson r = 1.000000 (central differences along two input coordinates). (c) The exact four-way
# split of Lador-314M's attention score, also from t2_closedform.json ("score_split").
def fig1_architecture():
    fig = plt.figure(figsize=(TEXT_W, 3.15))
    for x0, letter in [(0.0, "a"), (0.255, "b"), (0.595, "c")]:
        fig.text(x0, 0.975, letter, fontsize=9, fontweight="bold", va="top")

    # panel a: the two blocks
    ax = fig.add_axes([0.0, 0.02, 0.245, 0.88]); ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)

    def block(y0, name, attn, ffn, colour):
        ax.add_patch(Rectangle((0.01, y0), 0.98, 0.33, fc=colour, ec="black", lw=0.7, alpha=0.13))
        ax.text(0.50, y0 + 0.25, name, ha="center", fontsize=8, fontweight="bold")
        ax.text(0.50, y0 + 0.15, attn, ha="center", fontsize=7.5)
        ax.text(0.50, y0 + 0.045, ffn, ha="center", fontsize=7.5)

    block(0.60, "standard encoder block", r"$a_{ij}=\mathrm{softmax}_j(s_{ij})$",
          r"$W_2\,\sigma(W_1x)$", BLUE)
    block(0.13, "Lador block", r"$a_{ij}=s_{ij}^2/\sum_{j'}s_{ij'}^2$",
          r"$W_2[(W_{1a}x)\odot(W_{1b}x)]$", ORANGE)
    ax.annotate("", xy=(0.18, 0.47), xytext=(0.18, 0.59),
                arrowprops=dict(arrowstyle="-|>", lw=1.1, color="black"))
    ax.text(0.25, 0.53, "two substitutions", fontsize=7.5, va="center")

    # panel b: closed form and the interaction score
    ax = fig.add_axes([0.255, 0.02, 0.325, 0.88]); ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0.5, 0.95, "the feed-forward block is\nexactly a quadratic form", ha="center",
            va="center", fontsize=8, fontweight="bold", linespacing=1.3)
    ax.text(0.5, 0.82, r"$u\cdot\mathrm{ffn}(x)=x^{\top}B_u\,x+w_u\!\cdot\!x+k_u$",
            ha="center", va="center", fontsize=8)
    ax.text(0.5, 0.715, r"$B_u=\mathrm{sym}(\sum_k c_k\,a_k b_k^{\top})$",
            ha="center", va="center", fontsize=8)
    ax.plot([0.06, 0.94], [0.635, 0.635], color="black", lw=0.6)
    ax.text(0.5, 0.585, "interaction score of genes $g$ and $h$", ha="center", va="center",
            fontsize=7.5)
    ax.text(0.5, 0.465,
            r"$I(g,h)=\frac{1}{2}\,\|W_2[(W_{1a}x_g)\odot(W_{1b}x_h)$" "\n"
            r"$+\,(W_{1a}x_h)\odot(W_{1b}x_g)]\|$",
            ha="center", va="center", fontsize=7.5, linespacing=1.6,
            bbox=dict(fc=ORANGE, alpha=0.12, ec=ORANGE, lw=0.8, pad=3.5))
    ax.text(0.5, 0.32, "$x_g$: gene $g$'s input to the block,\naveraged over the scored cells",
            ha="center", va="center", fontsize=7.5, linespacing=1.3)
    ax.text(0.5, 0.195, "one half alone is the\n" r"directed score $D(g\!\to\!h)$",
            ha="center", va="center", fontsize=7.5, linespacing=1.3)
    ax.text(0.5, 0.055, "algebraic check:\nmedian relative error $1.2{\\times}10^{-15}$\n"
            "behavioural check: $r=1.000000$",
            ha="center", va="center", fontsize=7, color=GRAY, linespacing=1.4)

    # panel c: exact four-way split of the attention score
    ax = fig.add_axes([0.66, 0.22, 0.215, 0.62])
    gg = np.array([0.0049, 0.1763, 0.3014])
    gl = np.array([0.0724, 0.2115, 0.2954])
    lg = np.array([0.0540, 0.2300, 0.2024])
    ll = np.array([0.8688, 0.3823, 0.2009])
    x = np.arange(3)
    w = 0.66
    parts = [("gene $\\times$ gene", gg, dict(color=ORANGE, linewidth=0)),
             ("gene $\\times$ level", gl, dict(facecolor="white", edgecolor=ORANGE, hatch="////",
                                                linewidth=0.6)),
             ("level $\\times$ gene", lg, dict(facecolor="white", edgecolor=GRAY, hatch="....",
                                                linewidth=0.6)),
             ("level $\\times$ level", ll, dict(color=LIGHT, linewidth=0))]
    bottom = np.zeros(3)
    for name, v, kw in parts:
        ax.bar(x, v, w, bottom=bottom, **kw)
        ax.text(x[-1] + w / 2 + 0.15, bottom[-1] + v[-1] / 2, name, va="center", fontsize=7.5,
                clip_on=False)
        bottom = bottom + v
    ax.set_xlim(-0.45, 2.45)
    ax.set_xticks(x)
    ax.set_xticklabels(["L0\n0.49%", "L10\n17.6%", "L23\n30.1%"])
    ax.set_xlabel("layer, with the\ngene $\\times$ gene share", labelpad=2)
    ax.set_ylabel("share of $\\|s\\|^2$", labelpad=1.5)
    ax.set_ylim(0, 1.0)
    ax.set_title("attention score,\nsplit exactly four ways", loc="left", x=-0.3)
    save(fig, "fig1_architecture")


# ============================================================================ Figure 2
# Raw against matched AUROC as a paired dumbbell. Open marker: the score with no control. Filled
# marker: each annotated target compared with a negative matched on co-expression with the same
# factor and on abundance. The line between them is what the control removes. Aging dataset,
# 2,500 cells, 212 paired factors, DoRothEA union TRRUST. Values: GRN_RESULTS_FOR_REPORT.md section 4
# and BENCHMARK.md; the Lador-1.13B row shares the script, cells, mask and matcher of the others.
# Foundation-model rows sit at the layer with the best matched AUROC (caption says so).
def fig2_orthogonal():
    rows = [  # (label, group, raw AUROC, matched AUROC)
        ("Lador-1.13B interaction score", "lador",     0.6853, 0.6623),
        ("Lador-314M interaction score",  "lador",     0.6606, 0.6508),
        ("scGPT attention",               "other",     0.6387, 0.6163),
        ("Lador-314M attention",          "lador",     0.5937, 0.5896),
        ("Pearson co-expression",         "classical", 0.5557, 0.5099),
        ("scGPT cosine",                  "other",     0.5438, 0.5240),
        ("GRNBoost2",                     "classical", 0.5247, 0.4965),
        ("GENIE3",                        "classical", 0.5157, 0.4634),
        ("partial correlation",           "classical", 0.5031, 0.4846),
        ("Lador-314M cosine",             "lador",     0.5029, 0.5037),
    ]
    rows = sorted(rows, key=lambda r: -r[3])
    fig, ax = plt.subplots(figsize=(0.93 * TEXT_W, 3.0), constrained_layout=True)
    y = np.arange(len(rows))[::-1]
    for yy, (name, grp, raw, matched) in zip(y, rows):
        g = GROUPS[grp]
        ax.plot([matched, raw], [yy, yy], color=g["color"], lw=1.8, alpha=0.45, zorder=3,
                solid_capstyle="round")
        # the open (raw) marker is much larger than the filled one, so where the two values are
        # almost equal (Lador-314M cosine) it still shows as a ring around the filled marker
        ax.scatter([raw], [yy], s=72, marker=g["marker"], facecolor="white",
                   edgecolor=g["color"], linewidths=1.2, zorder=4)
        ax.scatter([matched], [yy], s=22, marker=g["marker"], color=g["color"], zorder=5)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=ALICE, lw=0.9)
    ax.axvline(0.5, color=NIGHT, lw=1.0, ls=(0, (5, 4)), zorder=2.5)
    ax.text(0.5025, y[0], "chance", fontsize=7.5, va="center", ha="left")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    bold_lador(ax.get_yticklabels(), [r[1] for r in rows])
    ax.set_xlabel("AUROC against curated edges (DoRothEA $\\cup$ TRRUST, 212 factors)")
    ax.set_xlim(0.44, 0.70)
    handles = [Line2D([], [], ls="", marker="o", ms=8.5, mfc="white", mec=NIGHT, mew=1.2,
                      label="no control (raw AUROC)"),
               Line2D([], [], ls="", marker="o", ms=4.7, color=NIGHT,
                      label="negatives matched on\nco-expression and abundance")]
    ax.legend(handles=handles, loc="lower right", frameon=False, handletextpad=0.4,
              labelspacing=0.8, borderpad=0.2)
    strip(ax, left=False)
    ax.tick_params(axis="y", length=0)
    save(fig, "fig2_orthogonal")


# ============================================================================ Figure 3
# Every model in one evaluation setting: aging dataset, 126 held-out transcription factors. Each
# readout with one score per layer chooses its layer, or its combiner weights, on the other 125
# factors. Negatives are matched on co-expression and abundance. Co-expression and random both give
# 0.501, which shows that the matching worked. Source: GRN_SUMMARY.md section 1 and BENCHMARK.md;
# the paper's Table 4 lists the same rows.
def fig3_board():
    rows = [  # (model, readout, AUROC, group)
        ("Lador-1.13B",        "attention + interaction score", 0.627, "lador"),
        ("Lador-1.13B",        "interaction score, combined",   0.622, "lador"),
        ("Lador-314M",         "interaction score, one layer",  0.613, "lador"),
        ("Lador-314M",         "interaction score, combined",   0.609, "lador"),
        ("Geneformer-V2-316M", "attention, combined",           0.555, "other"),
        ("Geneformer-V2-104M", "attention, combined",           0.552, "other"),
        ("MaxToki-1B",         "attention, combined",           0.548, "other"),
        ("Lador-1.13B",        "attention, combined",           0.543, "lador"),
        ("scGPT",              "attention, combined",           0.539, "other"),
        ("MaxToki-217M",       "attention, combined",           0.538, "other"),
        ("scGPT",              "cosine",                        0.520, "other"),
        ("co-expression",      "",                              0.501, "classical"),
        ("random",             "",                              0.501, "null"),
    ]
    fig, ax = plt.subplots(figsize=(0.95 * TEXT_W, 3.5), constrained_layout=True)
    y = np.arange(len(rows))[::-1]
    for yi, (m, how, v, grp) in zip(y, rows):
        ax.barh(yi, v, 0.68, zorder=3, **bar_kw(grp))
        ax.text(v + 0.0015, yi, f"{v:.3f}", va="center", ha="left", fontsize=7, color=NIGHT)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{m}  {how}" if how else m for m, how, v, grp in rows])
    bold_lador(ax.get_yticklabels(), [r[3] for r in rows])
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=ALICE, lw=0.9)
    ax.axvline(0.501, color=NIGHT, ls=(0, (5, 4)), lw=1.1, zorder=4)
    ax.set_xlim(0.49, 0.665)
    ax.set_xticks([0.50, 0.55, 0.60, 0.65])
    ax.set_xlabel("AUROC against negatives matched on\n"
                  "co-expression and abundance (126 held-out factors)")
    strip(ax, left=False)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.8, 14.0)
    ax.annotate("", xy=(0.5555, 12.75), xytext=(0.6265, 12.75),
                arrowprops=dict(arrowstyle="<|-|>", color=ORANGE, lw=1.3))
    ax.text(0.591, 13.0, "+0.07 over the best other model", fontsize=7.5,
            ha="center", va="bottom", fontweight="bold")
    ax.legend(handles=[Line2D([], [], color=NIGHT, ls=(0, (5, 4)), lw=1.1,
                              label="co-expression and random (0.501)")],
              loc="lower right", frameon=False, borderpad=0.2)
    save(fig, "fig3_board")


# ============================================================================ Figure 4
# (a) Replication against scGPT in six datasets: difference in depth-fair excess, with negatives
# matched on co-expression and abundance, and with readout and layer chosen again inside each dataset
# and each bootstrap resample (nothing is frozen here). Source: BENCHMARK.md six-dataset table and
# paper Table tab:tissues. The three bone-marrow CD34+ datasets are drawn together; aging-MDS has the
# same eight donors as aging plus four MDS patients. (b) Frozen transfer of the forward query: layer
# choice and combiner weights fitted on one dataset and applied unchanged to the other five; mean and
# worst over the six fitting datasets (paper Table tab:frozen). Co-expression and random are
# single-dataset values from the aging dataset (Table 4), not frozen transfer, and are drawn apart
# from the transfer rows.
def fig4_tissues():
    sets = [  # (label, factors, difference, 95% low, 95% high)
        ("aging: marrow CD34$^+$ cells,\nyoung and elderly donors", 212, 0.0317, 0.0130, 0.0507),
        ("aging-MDS: same 8 donors\nplus 4 MDS patients",           213, 0.0505, 0.0313, 0.0705),
        ("CD34: marrow CD34$^+$ cells,\nanother study",              201, 0.0621, 0.0411, 0.0833),
        ("gut (fetal)",                                             145, 0.0159, -0.0062, 0.0406),
        ("lung airway",                                             259, 0.0479, 0.0307, 0.0649),
        ("pancreas (mouse embryo)",                                 145, 0.0452, 0.0233, 0.0659),
    ]
    summary = [  # (label, estimate, 95% low, 95% high)
        ("pooled over 1,175\ndataset $\\times$ factor units", 0.0383, 0.0295, 0.0470),
        ("random effects\nover 6 datasets",                    0.0422, 0.0252, 0.0592),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(TEXT_W, 3.6),
                             gridspec_kw={"width_ratios": [0.95, 1.15]}, constrained_layout=True)

    ax = axes[0]
    y = np.arange(len(sets))[::-1] + 2.3
    for yy, (lab, nf, m, lo, hi) in zip(y, sets):
        ax.plot([lo, hi], [yy, yy], color=ORANGE, lw=1.6)
        ax.scatter([m], [yy], s=30, marker="o", zorder=3, linewidths=1.3, edgecolor=ORANGE,
                   facecolor=ORANGE if lo > 0 else "white")
        ax.text(0.106, yy, f"{nf}", fontsize=7, va="center", ha="right", color="0.3")
    ax.text(0.106, y[0] + 0.8, "factors", fontsize=7, va="center", ha="right", color="0.3")
    ys = [1.0, 0.0]
    for yy, (lab, m, lo, hi) in zip(ys, summary):
        ax.plot([lo, hi], [yy, yy], color=NIGHT, lw=2.0)
        ax.scatter([m], [yy], s=40, marker="D", color=NIGHT, zorder=3)
    ax.axhline(1.65, color="0.7", lw=0.6)
    ax.axvline(0, color=NIGHT, lw=0.8, ls=":")
    ax.set_yticks(list(y) + ys)
    ax.set_yticklabels([s[0] for s in sets] + [s[0] for s in summary])
    for lab in ax.get_yticklabels()[-2:]:
        lab.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.6, y[0] + 1.25)
    ax.set_xlim(-0.012, 0.108)
    ax.set_xlabel("difference in depth-fair excess\n(Lador-314M minus scGPT)")
    title(ax, "a", "Six datasets")

    ax = axes[1]
    rows = [  # (label, group, mean P@20, worst P@20)
        ("Lador-1.13B interaction\nscore, combined", "lador",     0.167, 0.157),
        ("Lador-314M interaction\nscore, combined",  "lador",     0.150, 0.139),
        ("scGPT cosine",                             "other",     0.112, 0.111),
        ("co-expression\n(aging only)",              "classical", 0.067, None),
        ("random\n(aging only)",                     "null",      0.052, None),
    ]
    y = np.array([5.0, 4.0, 3.0, 1.5, 0.5])
    for yy, (lab, grp, mean, worst) in zip(y, rows):
        ax.barh(yy, mean, 0.62, **bar_kw(grp))
        ax.text(mean + 0.003, yy, f"{mean:.3f}", va="center", ha="left", fontsize=7)
        if worst is not None:
            ax.plot([worst, worst], [yy - 0.31, yy + 0.31], color="white", lw=1.6)
            ax.plot([worst, worst], [yy - 0.31, yy + 0.31], color=NIGHT, lw=0.9, ls="--")
    ax.axhline(2.25, color="0.7", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    bold_lador(ax.get_yticklabels(), [r[1] for r in rows])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.1, 5.6)
    ax.set_xlim(0, 0.205)
    ax.set_xlabel("forward-query P@20 over the\n6 fitting datasets: bar = mean,\n"
                  "dashed line = worst", fontsize=7.5)
    title(ax, "b", "Frozen transfer")
    save(fig, "fig4_tissues")


# ============================================================================ Figure 6
# Edge direction on 14,141 strictly one-way DoRothEA factor-to-factor edges. Light bars: single
# pairs, D(g->h) against D(h->g). Dark bars: factors ordered by up(g) = mean_h[D(g->h) - D(h->g)],
# about 652 comparisons per factor. Only the Lador-314M factor ranking has an interval (cluster
# bootstrap over source factors). Values: paper Table tab:direction. (b) lists the top and bottom of
# the Lador-314M ranking (layer 9), as given in the text; no enrichment test is reported for them.
def fig6_direction():
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_W, 3.1),
                             gridspec_kw={"width_ratios": [1.5, 1]}, constrained_layout=True)
    ax = axes[0]
    rows = [  # (label, group, single pairs, factor ranking)
        ("Lador-314M directed score",    "lador",     0.5193, 0.5510),
        ("Lador-1.13B directed score",   "lador",     0.5267, 0.5502),
        ("MaxToki-1B attention",         "other",     0.4977, 0.5041),
        ("Lador-314M attention",         "lador",     0.4961, 0.4644),
        ("Geneformer-V2-316M attention", "other",     0.4998, 0.4809),
        ("scGPT attention",              "other",     0.5023, 0.4611),
        ("Geneformer-V2-104M attention", "other",     0.4884, 0.4546),
        ("Pearson correlation",          "classical", 0.5000, 0.5000),
    ]
    y = np.arange(len(rows))[::-1]
    for yy, (lab, grp, pair, rank) in zip(y, rows):
        ax.barh(yy + 0.19, pair - 0.5, 0.36, left=0.5, alpha=0.45, **bar_kw(grp))
        ax.barh(yy - 0.19, rank - 0.5, 0.36, left=0.5, **bar_kw(grp))
    ax.plot([0.5052, 0.5968], [y[0] - 0.19, y[0] - 0.19], color=NIGHT, lw=1.1,
            marker="|", ms=5)
    ax.axvline(0.5, color=NIGHT, lw=0.9)
    ax.text(0.503, y[-1], "exactly 0.5000 (symmetric)", fontsize=7, va="center", color="0.3")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    bold_lador(ax.get_yticklabels(), [r[1] for r in rows])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0.44, 0.615)
    ax.set_xticks([0.45, 0.50, 0.55, 0.60])
    ax.set_xlabel("AUROC for orienting 14,141 one-way\nfactor-to-factor edges")
    handles = [Patch(fc="0.55", alpha=0.45, label="single pairs"),
               Patch(fc="0.3", label="ordered by up($g$)"),
               Line2D([], [], color=NIGHT, lw=1.1, marker="|", ms=5, label="95% interval")]
    ax.legend(handles=handles, loc="center right", bbox_to_anchor=(1.0, 0.47), frameon=False,
              handlelength=1.2, borderpad=0.2)
    title(ax, "a", "Orienting regulatory edges")

    ax = axes[1]
    ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    title(ax, "b", "Lador-314M factor ranking up($g$)")
    ax.text(0.0, 0.95, "highest ranked (upstream)", fontsize=8, fontweight="bold", va="top")
    ax.text(0.0, 0.84, "FOSL2 · REL · ATF5 · ZFP36\nKLF5 · KLF2 · JUND · JUN",
            fontsize=7.5, va="top", linespacing=1.4)
    ax.text(0.0, 0.65, "AP-1 members: FOSL2, JUN, JUND\nNF-$\\kappa$B member: REL",
            fontsize=7, va="top", color="0.3", linespacing=1.4)
    ax.text(0.0, 0.47, "lowest ranked (downstream)", fontsize=8, fontweight="bold", va="top")
    ax.text(0.0, 0.36, "UHRF1 · BRCA2 · SSB · SNW1\nPCBD1 · REST · TFEB",
            fontsize=7.5, va="top", linespacing=1.4)
    ax.text(0.0, 0.16, "The ranking used no information about\ncascade position. Abundance alone "
            "gives\n0.4688 on these edges, below chance.",
            fontsize=7, va="top", color="0.3", linespacing=1.35)
    save(fig, "fig6_direction")


# ============================================================================ Figure 7
# Two published interpretability measurements rerun with control arms.
# (a) Causal circuit tracing on Lador-314M at six depths: edges called causal when real features are
# ablated, against ablating a random direction of equal norm (mechinterp/RESULTS.md: 379,591 against
# 293,678, so 77%). (b) Sparse-autoencoder features on Geneformer-30M, layer 12, Reactome, against a
# null matched on the number of distinct genes per feature (mechinterp/RESULTS.md, section S2: 9.3%
# annotated against a 4.2% floor). The published 52.4% came from a different setup and is not drawn.
def fig7_controls():
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_W, 2.7), constrained_layout=True)

    ax = axes[0]
    edges = [379591, 293678]
    ax.bar([0], [edges[0] / 1000], 0.55, **bar_kw("lador"))
    ax.bar([1], [edges[1] / 1000], 0.55, **bar_kw("null"))
    for xi, v in enumerate(edges):
        ax.text(xi, v / 1000 + 6, f"{v:,}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["real features\nablated", "random direction\nof equal norm"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 440)
    ax.set_ylabel("edges called causal (thousands)")
    title(ax, "a", "Lador-314M circuit tracing: a random\ndirection gives 77% as many edges")

    ax = axes[1]
    rates = [9.3, 4.2]
    ax.bar([0], [rates[0]], 0.55, **bar_kw("other"))
    ax.bar([1], [rates[1]], 0.55, **bar_kw("null"))
    for xi, v in enumerate(rates):
        ax.text(xi, v + 0.15, f"{v}%", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["trained\nautoencoder", "null matched on the\nnumber of distinct genes"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 11)
    ax.set_ylabel("% of features annotated")
    title(ax, "b", "Sparse-autoencoder features of\nGeneformer-30M (layer 12), Reactome")
    save(fig, "fig7_controls")


# ============================================================================ Figure 8
# (a) Mean accuracy over eight cell-level tasks, each model read at its best cell-type layer (paper
# Table tab:cell). (b) Mean AUROC over four gene-level tasks, each model read at the layer chosen
# leave-one-task-out on the gene tasks (paper Table tab:genelayer; the untrained copy of Lador-314M
# picks layer 0). (c) The Lador models by size (paper Table tab:scale): cell tasks at the cell-type
# layer; gene tasks at the gene-task layer for the 314M and 1.13B and at the cell-type layer for the
# 52M models, whose gene-task layer was not swept. Filled 52M markers: 3M training cells; open: 1M.
def fig8_bench():
    fig, axes = plt.subplots(1, 3, figsize=(TEXT_W, 2.9), constrained_layout=True,
                             gridspec_kw={"width_ratios": [0.95, 1.0, 1.2]})

    ax = axes[0]
    dots(ax, [("log1p + PCA",    "classical", 0.8494),
              ("Lador-314M",     "lador",     0.8384),
              ("Lador-1.13B",    "lador",     0.8366),
              ("HVG + PCA",      "classical", 0.8163),
              ("scGPT",          "other",     0.8115),
              ("Geneformer-30M", "other",     0.7911)], dx=0.006)
    ax.set_xlim(0.78, 0.872)
    ax.set_xticks([0.79, 0.82, 0.85])
    ax.set_xlabel("mean accuracy,\n8 cell-level tasks")
    title(ax, "a", "Cell level")

    ax = axes[1]
    dots(ax, [("scGPT",               "other",     0.8452),
              ("Lador-1.13B",         "lador",     0.8083),
              ("Lador-314M",          "lador",     0.7976),
              ("Geneformer-30M",      "other",     0.7778),
              ("expression baseline", "classical", 0.6448),
              ("untrained copy",      "null",      0.5688)], dx=0.024)
    ax.axvline(0.5, color=NIGHT, lw=0.8, ls=":")
    ax.set_xlim(0.48, 0.93)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9])
    ax.set_xlabel("mean AUROC,\n4 gene-level tasks")
    title(ax, "b", "Gene level, layer chosen\non the gene tasks")

    ax = axes[2]
    sizes = np.array([52.4, 315.2, 1135.9])
    shift = np.array([1.07, 1.0, 1.0])     # moves the filled 52M markers clear of the open ones
    cell = [0.7799, 0.8384, 0.8366]
    gene = [0.7243, 0.7976, 0.8083]
    ax.semilogx(sizes * shift, cell, "o-", color=ORANGE, lw=1.4, ms=4.5)
    ax.semilogx(sizes * shift, gene, "s--", color=ORANGE, lw=1.4, ms=4.5)
    ax.scatter([52.4 / 1.07], [0.7815], s=24, marker="o", facecolor="white", edgecolor=ORANGE,
               linewidths=1.1, zorder=4)
    ax.scatter([52.4 / 1.07], [0.6563], s=24, marker="s", facecolor="white", edgecolor=ORANGE,
               linewidths=1.1, zorder=4)
    handles = [Line2D([], [], color=ORANGE, marker="o", ls="-", lw=1.4, ms=4.5,
                      label="cell tasks"),
               Line2D([], [], color=ORANGE, marker="s", ls="--", lw=1.4, ms=4.5,
                      label="gene tasks"),
               Line2D([], [], color=ORANGE, marker="o", ls="", ms=4.5, mfc="white", mew=1.1,
                      label="52M, 1M cells")]
    ax.legend(handles=handles, loc="lower right", frameon=False, borderpad=0.1,
              handlelength=1.8, handletextpad=0.5)
    ax.set_xlim(40, 1600)
    ax.set_ylim(0.59, 0.86)
    ax.set_xticks([52.4, 315.2, 1135.9])
    ax.set_xticklabels(["52M", "314M", "1.13B"])
    ax.minorticks_off()
    ax.set_xlabel("parameters")
    ax.set_ylabel("cell: mean accuracy\ngene: mean AUROC")
    title(ax, "c", "Lador, by size")
    save(fig, "fig8_bench")


# ============================================================================ Figure 5
# (a) Papalexi CRISPR screen, 13 scored transcription factors (the perturbed genes that are factors,
# out of 25 perturbed genes with at least 25 cells, guides pooled): raw AUROC against measured |dE|,
# with 95% bootstrap intervals over factors. Every row comes from runs/grn_benchmark/
# papalexi_perturb2.json, the one run that holds the Lador-1.13B arms, so all rows share factors.
# (b) Reagent-split reliability r (two independent guides against the same gene) and the attenuation
# ceiling sqrt(r) of each screen, from kendiukhov2026audit as quoted in Supplementary Section S4. The
# ceiling bounds a correlation, not an AUROC, so it is not drawn on the AUROC axis of (a). Factor
# counts are the factors scored in this paper on each screen (paper Tables tab:crispr, tab:papalexi).
def fig5_ceiling():
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_W, 2.9), constrained_layout=True,
                             gridspec_kw={"width_ratios": [1, 1.7]})
    ax = axes[0]
    rows = [  # (label, group, AUROC, 95% low, 95% high)
        ("Lador-314M attention",          "lador",     0.7232, 0.660, 0.773),
        ("Lador-314M interaction score",  "lador",     0.6896, 0.638, 0.730),
        ("co-expression",                 "classical", 0.6841, 0.638, 0.732),
        ("Lador-1.13B interaction score", "lador",     0.6662, 0.620, 0.704),
        ("scGPT attention",               "other",     0.6654, 0.615, 0.715),
        ("Lador-1.13B attention",         "lador",     0.6246, 0.589, 0.658),
        ("MaxToki-217M attention",        "other",     0.5840, 0.538, 0.626),
        ("random",                        "null",      0.4975, 0.492, 0.502),
    ]
    y = np.arange(len(rows))[::-1]
    for yy, (lab, grp, v, lo, hi) in zip(y, rows):
        ax.plot([lo, hi], [yy, yy], color=GROUPS[grp]["color"] if grp != "null" else GRAY,
                lw=1.5, zorder=2)
        ax.scatter([v], [yy], s=32, zorder=3, **dot_kw(grp))
    ax.axvline(0.5, color=NIGHT, lw=0.9, ls=":")
    ax.text(0.503, y[0], "chance", fontsize=7.5, va="center", ha="left")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    bold_lador(ax.get_yticklabels(), [r[1] for r in rows])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=ALICE, lw=0.9)
    ax.tick_params(axis="y", length=0)
    strip(ax, left=False)
    ax.set_xlim(0.46, 0.80)
    ax.set_xlabel("AUROC against measured perturbation effect $|\\Delta E|$,\n"
                  "with 95% intervals over factors")
    title(ax, "a", "Papalexi screen, 13 factors")

    ax = axes[1]
    screens = [  # (screen, factors scored here, reagent-split reliability r, ceiling sqrt(r))
        ("Replogle K562\ngenome-wide", 460, 0.0078, 0.088),
        ("Replogle\nRPE1",             130, 0.0834, 0.289),
        ("Papalexi",                    13, 0.3437, 0.586),
    ]
    x = np.arange(len(screens))
    ax.bar(x, [s[3] for s in screens], 0.55, color=NEUTRAL, linewidth=0)
    for xi, (lab, nf, r, c) in zip(x, screens):
        ax.text(xi, c + 0.015, f"{c:.3f}\n$r$ = {r:.4f}", ha="center", va="bottom", fontsize=7,
                linespacing=1.3)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lab}\n{nf} factors" for lab, nf, r, c in screens])
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(0, 0.75)
    ax.set_ylabel("attenuation ceiling $\\sqrt{r}$\n($r$: reagent-split reliability)")
    title(ax, "b", "Reliability of each screen")
    save(fig, "fig5_ceiling")


if __name__ == "__main__":
    fig1_architecture()
    fig2_orthogonal()
    fig3_board()
    fig4_tissues()
    fig6_direction()
    fig7_controls()
    fig8_bench()
    fig5_ceiling()
