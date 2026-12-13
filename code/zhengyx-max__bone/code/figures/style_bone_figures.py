#!/usr/bin/env python3
"""Shared vector publication styling, color palettes, and composite layout primitives for Main Figures 1-8 and Supplementary Figures S1-S5."""
import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "2"

from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import DATA_ROOT, FONT_DIR, OUTPUT_ROOT

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, to_hex, to_rgb
from matplotlib.patches import FancyBboxPatch, PathPatch, Rectangle
from matplotlib.path import Path as MplPath
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory
import numpy as np
from scipy.cluster.hierarchy import dendrogram
from scipy.stats import gaussian_kde

BONE_ROOT = DATA_ROOT
SPRINT_OUT = OUTPUT_ROOT
EXP_OUT = OUTPUT_ROOT / "scfoundation_probing"
FIG_BASE = OUTPUT_ROOT / "figures"
FIG_DIR = FIG_BASE / "output"
AUDIT_DIR = FIG_BASE / "audit"
DATA_DIR = DATA_ROOT / "figure_source_tables"
ASSET_DIR = DATA_ROOT / "figure_assets"

WIDTH_MM = 183.0
MM_TO_IN = 1.0 / 25.4
X_PLUMB_L = 2.0

MY_PALETTE = {
    "black": "#000000",
    "charcoal": "#222222",
    "white": "#FFFFFF",
    "hero": "#C82423",
    "red": "#C82423",
    "red_dark": "#9E1B1A",
    "red_soft": "#E06666",
    "blue": "#2867A8",
    "blue_dark": "#1B4978",
    "sky": "#5698C6",
    "green": "#2E8B57",
    "green_dark": "#1E633C",
    "purple": "#6F4E8B",
    "purple_dark": "#4D3463",
    "ochre": "#D9822B",
    "ochre_dark": "#A85F18",
    "teal": "#2A8C82",
    "sand": "#DEC49A",
    "grey": "#8E949A",
    "light_grey": "#CFCFD2",
    "null_band": "#ECEFF3",
    "dash_stroke": "#6E7781",
    "ref_dash": "#9AA0A6",
}

SOURCES = [
    "GSE162454",
    "GSE299023",
    "NCC_Zheng2024_CodeOcean9535428",
    "GSE152048",
]

COLORS = {
    "GSE162454": MY_PALETTE["blue"],
    "GSE299023": MY_PALETTE["purple"],
    "NCC_Zheng2024_CodeOcean9535428": MY_PALETTE["green"],
    "NCC": MY_PALETTE["green"],
    "GSE152048": MY_PALETTE["ochre"],
}

DARK_COLORS = {
    "GSE162454": MY_PALETTE["blue_dark"],
    "GSE299023": MY_PALETTE["purple_dark"],
    "NCC_Zheng2024_CodeOcean9535428": MY_PALETTE["green_dark"],
    "NCC": MY_PALETTE["green_dark"],
    "GSE152048": MY_PALETTE["ochre_dark"],
}

CANCER_COLORS = {
    "Breast": MY_PALETTE["red"],
    "Lung": MY_PALETTE["purple"],
    "Renal": MY_PALETTE["blue"],
    "Esophageal": MY_PALETTE["ochre"],
    "Healthy BM": MY_PALETTE["green"],
}

CANCER_DARK = {
    "Breast": MY_PALETTE["red_dark"],
    "Lung": MY_PALETTE["purple_dark"],
    "Renal": MY_PALETTE["blue_dark"],
    "Esophageal": MY_PALETTE["ochre_dark"],
    "Healthy BM": MY_PALETTE["green_dark"],
}

COHORT_NAMES = {
    "GSE162454": "GSE162454",
    "GSE299023": "GSE299023",
    "NCC_Zheng2024_CodeOcean9535428": "NCC",
    "NCC": "NCC",
    "GSE152048": "Post-chemo",
}

STATE_COLORS = {
    "C0": MY_PALETTE["blue"],
    "C1": MY_PALETTE["green"],
    "C2": MY_PALETTE["ochre"],
    "C3": MY_PALETTE["purple"],
    "C4": MY_PALETTE["red"],
    "Unassigned": MY_PALETTE["light_grey"],
}
STATES = ["C0", "C1", "C2", "C3", "C4", "Unassigned"]

PATIENT_ORDER = (
    [f"GSE162454:OS_{i}" for i in range(1, 7)]
    + ["GSE299023::001_BX_COM", "GSE299023::003_BX_COM", "GSE299023::010_BX_COM", "GSE299023::OS.C.33.BX"]
    + [f"NCC2024::Patient{i}" for i in [1, 2, 4, 12]]
    + [f"GSE152048:BC{i}" for i in [2, 3, 5, 6, 16, 21, 22]]
)

DIV_CMAP = LinearSegmentedColormap.from_list("bone_div_cmap", ["#2867A8", "#F5F6F8", "#C82423"], N=256)
DIV_CMAP.set_bad("#F1F3F5")

_blues_base = matplotlib.colormaps["Blues"]
SCORE_CMAP = LinearSegmentedColormap.from_list("bone_blues_cmap", [_blues_base(v) for v in np.linspace(0.08, 0.82, 256)], N=256)
CRIMSON_CMAP = LinearSegmentedColormap.from_list("bone_crimson_cmap", ["#F4F5F7", "#E4837E", "#C82423"], N=256)
EMERALD_CMAP = LinearSegmentedColormap.from_list("bone_emerald_cmap", ["#F4F6F5", "#6FB391", "#1F6E46"], N=256)


def tint(color: str, white_fraction: float) -> str:
    rgb = np.asarray(to_rgb(color))
    return to_hex(rgb * (1.0 - white_fraction) + white_fraction)


def uminus(s: str) -> str:
    return str(s).replace("-", "\u2212")


def short_patient(patient: str) -> str:
    if patient.startswith("GSE162454"):
        return patient.split(":")[-1].replace("_", "")
    if patient.startswith("GSE299023"):
        val = patient.split("::")[-1]
        return "J033" if val == "OS.C.33.BX" else "J" + val.split("_")[0]
    if patient.startswith("NCC"):
        return "N" + patient.split("Patient")[-1]
    return patient.split(":")[-1]


def configure_rc() -> None:
    for d in (FIG_DIR, AUDIT_DIR, DATA_DIR, ASSET_DIR):
        d.mkdir(parents=True, exist_ok=True)
    candidates = []
    for search_dir in (FONT_DIR, Path("/usr/share/fonts"), Path.home() / ".local/share/fonts"):
        if search_dir.is_dir():
            candidates.extend(sorted(search_dir.rglob("*.ttf")))
            candidates.extend(sorted(search_dir.rglob("*.TTF")))
    has_arial = False
    seen = set()
    for fpath in candidates:
        if "arial" in fpath.name.lower() and fpath.is_file() and fpath.resolve() not in seen:
            seen.add(fpath.resolve())
            font_manager.fontManager.addfont(str(fpath))
            has_arial = True
    primary_sans = ["Arial"] if has_arial else ["Liberation Sans", "DejaVu Sans"]

    rc_updates = {
        "font.family": "sans-serif",
        "font.sans-serif": primary_sans,
        "font.size": 6.2,
        "axes.titlesize": 6.5,
        "axes.titleweight": "normal",
        "axes.labelsize": 6.4,
        "axes.labelweight": "normal",
        "xtick.labelsize": 5.8,
        "ytick.labelsize": 5.8,
        "legend.fontsize": 5.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.bottom": True,
        "axes.spines.left": True,
        "axes.linewidth": 0.50,
        "axes.edgecolor": "#000000",
        "axes.labelcolor": "#000000",
        "xtick.color": "#000000",
        "ytick.color": "#000000",
        "text.color": "#000000",
        "xtick.major.width": 0.50,
        "ytick.major.width": 0.50,
        "xtick.major.size": 2.0,
        "ytick.major.size": 2.0,
        "xtick.major.pad": 1.7,
        "ytick.major.pad": 1.7,
        "axes.labelpad": 2.0,
        "axes.titlepad": 2.6,
        "axes.grid": False,
        "axes.unicode_minus": True,
        "legend.frameon": False,
        "legend.handletextpad": 0.25,
        "legend.columnspacing": 0.55,
        "legend.handlelength": 0.85,
        "legend.borderaxespad": 0.10,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "figure.facecolor": "#FFFFFF",
        "axes.facecolor": "#FFFFFF",
        "savefig.facecolor": "#FFFFFF",
    }
    if has_arial:
        rc_updates.update({
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.sf": "Arial",
            "mathtext.tt": "Arial",
            "mathtext.cal": "Arial",
            "mathtext.fallback": None,
        })
    else:
        rc_updates["mathtext.fontset"] = "dejavusans"
    plt.rcParams.update(rc_updates)


def style_open_l(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_visible(True)
        ax.spines[sp].set_linewidth(0.50)
        ax.spines[sp].set_color("#000000")
    ax.grid(False)
    ax.set_facecolor("#FFFFFF")
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", colors="#000000", direction="out", width=0.50, length=2.0)


def style_closed_box(ax: plt.Axes, lw: float = 0.50, color: str = "#000000") -> None:
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(lw)
        sp.set_color(color)
    ax.grid(False)
    ax.set_facecolor("#FFFFFF")
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", colors="#000000", direction="out", width=0.50, length=2.0)


def make_ax(fig: plt.Figure, W_mm: float, H_mm: float, x_mm: float, y_mm: float, w_mm: float, h_mm: float, mode: str = "open_l") -> plt.Axes:
    ax = fig.add_axes([x_mm / W_mm, y_mm / H_mm, w_mm / W_mm, h_mm / H_mm])
    if mode == "open_l":
        style_open_l(ax)
    elif mode == "closed_box":
        style_closed_box(ax)
    elif mode == "frameless":
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.grid(False)
        ax.set_facecolor("#FFFFFF")
        ax.set_xticks([])
        ax.set_yticks([])
    elif mode == "off":
        ax.axis("off")
    return ax


def add_panel_letter(fig: plt.Figure, W_mm: float, H_mm: float, x_mm: float, y_mm: float, letter: str, tag: str = "", tag_dx_mm: float = 4.0) -> None:
    fig.text(
        x_mm / W_mm, y_mm / H_mm, letter,
        fontsize=8.5, fontweight="bold", color="#000000", ha="left", va="top",
    )
    if tag:
        fig.text(
            (x_mm + tag_dx_mm) / W_mm, (y_mm - 0.35) / H_mm, tag,
            fontsize=6.2, fontweight="normal", color="#000000", ha="left", va="top",
        )


def draw_ref_line(ax: plt.Axes, val: float = 0.0, axis: str = "h") -> None:
    kw = dict(color=MY_PALETTE["ref_dash"], lw=0.50, linestyle=(0, (3, 2.4)), zorder=0)
    if axis == "h":
        ax.axhline(val, **kw)
    else:
        ax.axvline(val, **kw)


def draw_sig_bracket(ax: plt.Axes, x0: float, x1: float, y: float, text: str, tick_drop: float = 0.03, text_pad: float = 0.015, fontsize: float = 5.8) -> None:
    ax.plot([x0, x0, x1, x1], [y - tick_drop, y, y, y - tick_drop], color="#000000", lw=0.50, zorder=6, clip_on=False)
    ax.text(0.5 * (x0 + x1), y + text_pad, text, ha="center", va="bottom", fontsize=fontsize, fontweight="normal", color="#000000", zorder=6, clip_on=False)


def draw_block_diagonal_boxes(ax: plt.Axes, blocks, lw: float = 0.70, color: str = "#000000", zorder: int = 8) -> None:
    for x0, y0, w, h in blocks:
        ax.add_patch(Rectangle((x0, y0), w, h, facecolor="none", edgecolor=color, lw=lw, joinstyle="miter", clip_on=False, zorder=zorder))


def draw_broken_dashed_header(ax_mm: plt.Axes, x: float, y: float, w: float, h: float, title: str, fill_color: str = "#F6F8FA") -> None:
    ax_mm.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.2", facecolor=fill_color, edgecolor="none", zorder=1))
    est_w = min(w - 5.0, len(title) * 1.18 + 2.5)
    gx0, gx1 = x + 2.5, x + 2.5 + est_w
    ax_mm.plot([gx0, x, x, x + w, x + w, gx1], [y + h, y + h, y, y, y + h, y + h],
               color=MY_PALETTE["dash_stroke"], lw=0.52, linestyle=(0, (3.0, 2.0)), zorder=2)
    ax_mm.text(gx0 + 0.8, y + h, title, fontsize=5.9, fontweight="normal", color="#000000", ha="left", va="center", zorder=4)


def draw_corner_umap_axes(ax: plt.Axes, xlab: str = "UMAP1", ylab: str = "UMAP2", x0: float = 0.02, y0: float = 0.03, length: float = 0.19, fontsize: float = 5.7) -> None:
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])
    arrow_kw = dict(arrowstyle="-|>,head_width=0.18,head_length=0.30", lw=0.55, color="#000000", shrinkA=0, shrinkB=0)
    ax.annotate("", xy=(x0 + length, y0), xytext=(x0, y0), xycoords="axes fraction", textcoords="axes fraction", arrowprops=arrow_kw)
    ax.annotate("", xy=(x0, y0 + length), xytext=(x0, y0), xycoords="axes fraction", textcoords="axes fraction", arrowprops=arrow_kw)
    if xlab:
        ax.text(x0 + length * 0.50, y0 - 0.024, xlab, transform=ax.transAxes, ha="center", va="top", fontsize=fontsize, color="#000000")
    if ylab:
        ax.text(x0 - 0.024, y0 + length * 0.50, ylab, transform=ax.transAxes, ha="right", va="center", rotation=90, fontsize=fontsize, color="#000000")


def draw_alluvial_ribbon(fig: plt.Figure, W_mm: float, H_mm: float, x0_mm: float, y0_bot_mm: float, y0_top_mm: float, x1_mm: float, y1_bot_mm: float, y1_top_mm: float, color: str, alpha: float = 0.20) -> None:
    x0, x1 = x0_mm / W_mm, x1_mm / W_mm
    xm = 0.5 * (x0 + x1)
    yb0, yt0 = y0_bot_mm / H_mm, y0_top_mm / H_mm
    yb1, yt1 = y1_bot_mm / H_mm, y1_top_mm / H_mm
    verts = [(x0, yt0), (xm, yt0), (xm, yt1), (x1, yt1), (x1, yb1), (xm, yb1), (xm, yb0), (x0, yb0), (x0, yt0)]
    codes = [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4, MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4, MplPath.CLOSEPOLY]
    fig.patches.append(PathPatch(MplPath(verts, codes), facecolor=color, edgecolor="none", alpha=alpha, transform=fig.transFigure, zorder=1))


def plot_dendrogram_clean(ax: plt.Axes, Z, orientation: str = "top", lw: float = 0.45):
    ddata = dendrogram(Z, ax=ax, orientation=orientation, no_labels=True, color_threshold=0, above_threshold_color="#000000")
    for coll in ax.collections:
        coll.set_linewidth(lw); coll.set_color("#000000")
    for ln in ax.lines:
        ln.set_linewidth(lw); ln.set_color("#000000")
    ax.axis("off")
    return ddata


def smooth_kde_curve(vals: np.ndarray, grid: np.ndarray, bw: float | None = None) -> np.ndarray:
    vals = np.asarray(vals, dtype=float)
    vals = vals[np.isfinite(vals)]
    kde = gaussian_kde(vals, bw_method=bw)
    y = kde(grid)
    return y / max(y.max(), 1e-12)


def add_top_cohort_brackets(ax: plt.Axes, groups, y_bracket: float = 1.05, y_text: float = 1.09, lw: float = 0.50, fontsize: float = 5.8, tick_drop: float = 0.025) -> None:
    btrans = blended_transform_factory(ax.transData, ax.transAxes)
    for start, end, name in groups:
        x0 = start - 0.35; x1 = end + 0.35
        ax.plot([x0, x1], [y_bracket, y_bracket], transform=btrans, color="#000000", lw=lw, clip_on=False)
        ax.plot([x0, x0], [y_bracket - tick_drop, y_bracket], transform=btrans, color="#000000", lw=lw, clip_on=False)
        ax.plot([x1, x1], [y_bracket - tick_drop, y_bracket], transform=btrans, color="#000000", lw=lw, clip_on=False)
        ax.text((x0 + x1) / 2.0, y_text, name, transform=btrans, fontsize=fontsize, fontweight="normal", color="#000000", ha="center", va="bottom", clip_on=False)


def add_frameless_colorbar(
    fig: plt.Figure, W: float, H: float, x: float, y: float, w: float, h: float,
    title: str = "", cmap=None, vmin: float = -1.0, vmax: float = 1.0,
    ticks=(-1.0, 0.0, 1.0), tick_labels=("\u22121", "0", "1"), horizontal: bool = False,
) -> plt.Axes:
    cmap = DIV_CMAP if cmap is None else cmap
    cbax = fig.add_axes([x / W, y / H, w / W, h / H])
    n_seg = 128
    vals = np.linspace(vmin, vmax, n_seg)
    step = (vmax - vmin) / n_seg
    if horizontal:
        for val in vals:
            rgba = cmap((val - vmin) / max(vmax - vmin, 1e-8))
            cbax.add_patch(Rectangle((val - step * 0.02, 0.0), step * 1.04, 1.0, facecolor=rgba, edgecolor="none"))
        cbax.set_xlim(vmin, vmax); cbax.set_ylim(0.0, 1.0)
        cbax.set_yticks([])
        cbax.set_xticks(list(ticks))
        cbax.set_xticklabels([uminus(str(t)) for t in tick_labels], fontsize=5.5, color="#000000")
        if title:
            cbax.set_title(title, fontsize=5.8, fontweight="normal", color="#000000", pad=2.0)
    else:
        for val in vals:
            rgba = cmap((val - vmin) / max(vmax - vmin, 1e-8))
            cbax.add_patch(Rectangle((0.0, val - step * 0.02), 1.0, step * 1.04, facecolor=rgba, edgecolor="none"))
        cbax.set_xlim(0.0, 1.0); cbax.set_ylim(vmin, vmax)
        cbax.set_xticks([])
        cbax.yaxis.tick_right()
        cbax.set_yticks(list(ticks))
        cbax.set_yticklabels([uminus(str(t)) for t in tick_labels], fontsize=5.6, color="#000000")
        if title:
            cbax.set_title(title, fontsize=5.8, fontweight="normal", color="#000000", pad=2.2, loc="center")
    cbax.tick_params(length=1.5, width=0.50, pad=1.2, color="#000000")
    for sp in cbax.spines.values():
        sp.set_visible(False)
    return cbax


def export_and_audit(fig: plt.Figure, stem: str, extra_meta: dict | None = None) -> dict:
    pdf_path = FIG_DIR / f"{stem}.pdf"
    svg_path = FIG_DIR / f"{stem}.svg"
    png_path = FIG_DIR / f"{stem}.png"
    fig.savefig(pdf_path, format="pdf")
    fig.savefig(svg_path, format="svg")
    fig.savefig(png_path, format="png", dpi=500)
    plt.close(fig)

    pdf_bytes = pdf_path.read_bytes()
    mb = re.findall(rb"/MediaBox\s*\[\s*([\d.\s-]+)\]", pdf_bytes)
    fonts = sorted({f.decode().split("+")[-1] for f in re.findall(rb"/BaseFont\s*/([^\s/<>\[\]()]+)", pdf_bytes)})
    n_images = len(re.findall(rb"/Subtype\s*/Image", pdf_bytes))
    vals = [float(v) for v in mb[0].split()]
    w_mm = round((vals[2] - vals[0]) * 25.4 / 72.0, 2)
    h_mm = round((vals[3] - vals[1]) * 25.4 / 72.0, 2)
    assert abs(w_mm - WIDTH_MM) < 0.3, f"{stem} width {w_mm} != {WIDTH_MM}"

    info = {
        "stem": stem,
        "pdf_path": str(pdf_path),
        "svg_path": str(svg_path),
        "png_path": str(png_path),
        "size_mm": [w_mm, h_mm],
        "embedded_fonts": fonts,
        "embedded_raster_images": n_images,
    }
    if extra_meta:
        info.update(extra_meta)
    return info
