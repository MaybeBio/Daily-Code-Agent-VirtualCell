"""Crop captions from author-generated figures and replace Fig. 5j with exact statistics."""
from pathlib import Path
import fitz
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(r"C:\Users\Red\ZCodeProject\GPB")
OUT = ROOT / "一返/figures"
OUT.mkdir(exist_ok=True)
STATS = ROOT / "一返/results/final/biology_stats"
WORK = ROOT / "一返/audit/figure_work"
WORK.mkdir(exist_ok=True)


def compact_panel_j():
    stats = pd.read_csv(STATS / "triad_stats.csv")
    stats = stats[stats["scope"] == "pooled"].set_index("pair")
    keys = ["Macrophage_Suppression vs T_Cell_Exhaustion",
            "CAF_Remodeling vs T_Cell_Exhaustion"]
    labels = ["TAM suppression", "CAF remodeling"]
    colors = ["#4C78A8", "#F58518"]
    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(2.30, 1.93))
    for y, (key, label, color) in enumerate(zip(keys, labels, colors)):
        row = stats.loc[key]
        rho = row["rho"]
        ax.errorbar(rho, 1 - y,
                    xerr=[[rho - row["ci_lo_fisher"]], [row["ci_hi_fisher"] - rho]],
                    fmt="o", markersize=3.2, color=color, ecolor=color,
                    elinewidth=0.8, capsize=2.0, capthick=0.7)
        ax.text(0.98, 0.82 - 0.48 * y,
                f"P={row['p']:.3f}; q={row['BH_q']:.3f}; n={int(row['n_samples'])}",
                transform=ax.transAxes, ha="right", va="center", fontsize=4.3)
    ax.axvline(0, color="#999999", linewidth=0.45, linestyle="--")
    ax.set_yticks([1, 0], labels, fontsize=4.7)
    ax.set_ylim(-0.65, 1.65)
    ax.set_xlim(-1, 1)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1])
    ax.tick_params(axis="x", labelsize=4.2, length=1.3, pad=0.7)
    ax.tick_params(axis="y", length=0, pad=1.0)
    ax.set_xlabel("Spearman $\\rho$ with T-cell exhaustion (95% CI)", fontsize=4.7)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.4)
    fig.text(0.01, 0.99, "j", fontsize=7, fontweight="bold", va="top")
    fig.subplots_adjust(left=0.25, right=0.99, bottom=0.19, top=0.90)
    path = WORK / "Figure5j_compact.pdf"
    fig.savefig(path, dpi=600)
    fig.savefig(WORK / "Figure5j_compact.png", dpi=600)
    plt.close(fig)
    return path


def crop_only(source, target, height):
    src = fitz.open(source)
    page = src[0]
    width = page.rect.width
    clip = fitz.Rect(0, 0, width, height)
    out = fitz.open()
    dest = out.new_page(width=width, height=height)
    dest.show_pdf_page(dest.rect, src, 0, clip=clip)
    out.save(target, garbage=4, deflate=True)
    out.close(); src.close()


def replace_figure5(compact):
    source = fitz.open(ROOT / "Figure5.pdf")
    page = source[0]
    width, height = page.rect.width, 710
    out = fitz.open()
    dest = out.new_page(width=width, height=height)
    dest.show_pdf_page(dest.rect, source, 0, clip=fitz.Rect(0, 0, width, height))
    panel = fitz.Rect(374, 564, 542, 707)
    dest.draw_rect(panel, color=None, fill=(1, 1, 1), overlay=True)
    new_panel = fitz.open(compact)
    dest.show_pdf_page(panel, new_panel, 0, keep_proportion=False, overlay=True)
    out.save(OUT / "Figure5.pdf", garbage=4, deflate=True)
    new_panel.close(); out.close(); source.close()


def render_png(pdf_path, dpi=450):
    doc = fitz.open(pdf_path)
    pix = doc[0].get_pixmap(matrix=fitz.Matrix(dpi / 72, dpi / 72), alpha=False)
    pix.save(str(Path(pdf_path).with_suffix(".png")))
    doc.close()


compact = compact_panel_j()
for number, height in [(2, 516), (3, 795), (4, 772)]:
    crop_only(ROOT / f"Figure{number}.pdf", OUT / f"Figure{number}.pdf", height)
replace_figure5(compact)
for number in range(1, 6):
    render_png(OUT / f"Figure{number}.pdf")
print("Prepared Figures 1–5 in", OUT)
