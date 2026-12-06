"""Graphical abstract for the CBC submission.

A re-rendering of the data in Figure 2 at the size Elsevier asks for (at least 1328 x 531 pixels,
readable at 13 x 5 cm). No number is computed here; the values are the ones plotted in Figure 2
(make_figures.py, fig2_orthogonal) and quoted in the main text.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "Upload_files")

ORANGE, OURS2, BLUE, GRAY, NIGHT, ALICE = "#F15F22", "#F79463", "#3A82B5", "#4C4D4F", "#161616", "#EDF2F7"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.5, "axes.edgecolor": GRAY, "axes.linewidth": 0.8,
    "text.color": NIGHT, "xtick.color": GRAY, "ytick.color": GRAY, "pdf.fonttype": 42,
})

# (label, AUROC with random negatives, AUROC with negatives matched on co-expression and abundance)
rows = [
    ("Lador 1.13B, interaction score", 0.6853, 0.6623, ORANGE),
    ("Lador 314M, interaction score",  0.6606, 0.6508, OURS2),
    ("scGPT, attention",                0.6387, 0.6163, BLUE),
    ("Pearson co-expression",           0.5557, 0.5099, GRAY),
    ("GRNBoost2",                       0.5247, 0.4965, GRAY),
    ("partial correlation",             0.5031, 0.4846, GRAY),
    ("GENIE3",                          0.5157, 0.4634, GRAY),
]

W_CM, H_CM = 13.28, 5.31
fig, ax = plt.subplots(figsize=(W_CM / 2.54, H_CM / 2.54))
y = np.arange(len(rows))[::-1]
for yy, (name, raw, matched, c) in zip(y, rows):
    ax.plot([matched, raw], [yy, yy], color=c, lw=1.6, alpha=0.45, solid_capstyle="round", zorder=2)
    ax.scatter([raw], [yy], s=22, facecolor="white", edgecolor=c, lw=1.2, zorder=3)
    ax.scatter([matched], [yy], s=28, color=c, zorder=4)
ax.axvline(0.5, color=NIGHT, lw=0.9, ls=(0, (4, 3)), zorder=1)
ax.text(0.498, len(rows) - 0.45, "chance", fontsize=6.5, va="top", ha="right")
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], fontsize=7)
for t, r in zip(ax.get_yticklabels(), rows):
    if r[3] in (ORANGE, OURS2):
        t.set_color(ORANGE)
        t.set_fontweight("bold")
ax.set_xlim(0.44, 0.70)
ax.set_ylim(-0.7, len(rows) - 0.3)
ax.set_xlabel("AUROC for curated regulatory edges (DoRothEA and TRRUST; Lador at its best layer)", fontsize=6.6)
ax.tick_params(axis="x", labelsize=6.8)
ax.tick_params(axis="y", length=0)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.grid(axis="x", color=ALICE, lw=0.8, zorder=0)
ax.scatter([], [], s=22, facecolor="white", edgecolor=NIGHT, lw=1.1, label="random negatives")
ax.scatter([], [], s=28, color=NIGHT, label="negatives matched on\nco-expression and abundance")
ax.legend(loc="lower right", frameon=False, fontsize=6.5, handletextpad=0.4, labelspacing=0.6,
          borderpad=0.1)
fig.tight_layout(pad=0.3)

os.makedirs(OUT, exist_ok=True)
png = os.path.join(OUT, "Graphical_abstract.png")
fig.savefig(png, dpi=400)
fig.savefig(os.path.join(OUT, "Graphical_abstract.pdf"))
print("wrote", png)
