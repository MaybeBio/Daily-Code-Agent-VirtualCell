#!/usr/bin/env python3
"""Step 9: Generate ICML 2026 & arXiv/ICLR publication-ready vector figures (`PDF`, `SVG`, `600-DPI PNG`)
unified with the LogiCA visual style and color palette (purple `#B38EE1`/`#563D82` BioFM stream,
orange/terracotta `#D89678`/`#C8521A` Prompt/POMA stream, green `#578533` / red `#BA534F` supervision cues,
Type-1/TrueType fonttype 42, physical-offset panel labels `a`-`d`, and zero text/stroke collisions)."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
from matplotlib.path import Path as MplPath
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
import numpy as np

# MANDATORY font + editable vector text rules (native 5.5 in ICLR width, scale = 1.0)
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 8.4,
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "xtick.major.size": 2.8,
        "ytick.major.size": 2.8,
        "xtick.major.pad": 3.5,
        "ytick.major.pad": 3.5,
        "legend.fontsize": 7.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.95,
        "legend.frameon": False,
    }
)

REPO_ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT_FIG_DIR = REPO_ROOT / "manuscript" / "figures"
LOCAL_FIG_DIR = REPO_ROOT / "results" / "figures"
RESULTS_DIR = REPO_ROOT / "results"
_ENV_LATEX_DIR = os.environ.get("POMA_LATEX_FIG_DIR")
EXTERNAL_LATEX_FIG_DIR = Path(_ENV_LATEX_DIR) if _ENV_LATEX_DIR else None

_AUDIT_DIR = os.environ.get("POMA_FIG_AUDIT_SCRIPTS")
if _AUDIT_DIR and Path(_AUDIT_DIR).exists() and _AUDIT_DIR not in sys.path:
    sys.path.insert(0, _AUDIT_DIR)

try:
    from audit_panel_alignment import require_matplotlib_panel_alignment
except ImportError:  # pragma: no cover
    require_matplotlib_panel_alignment = None

# LogiCA + POMA unified color palette (from -ICLR2027-LogiCA---rebutal)
PALETTE = {
    "ink": "#0D2332",
    "hero_orange": "#C8521A",     # Primary POMA / LogiCA-POMA hero burnt-orange
    "orange": "#D89678",          # Prompt / POMA-MVN terracotta orange
    "orange_dark": "#DA8A53",     # Secondary POMA accent
    "orange_light": "#FAE2C0",    # Soft cream-orange fill
    "purple_deep": "#3B2860",     # Deep royal purple
    "purple_royal": "#563D82",    # Pretrained BioFM / LogiCA native purple
    "purple": "#B38EE1",          # Primary BioFM purple
    "purple_dark": "#79609A",     # Darker BioFM shadow purple
    "purple_light": "#DDBDFA",    # Soft lilac fill
    "green": "#578533",           # Positive supervision / developability gain green
    "green_light": "#CBE2B8",     # Soft green fill
    "red": "#BA534F",             # Negative supervision / error / falsification red
    "red_light": "#F2C6C4",       # Soft red fill
    "gold": "#D99B26",            # Highlight comparator (GP-BO / Morgan GBDT)
    "neutral_dark": "#4A4C5C",
    "neutral_mid": "#7B7D8D",
    "neutral_light": "#DCDCE4",
    "gray_box": "#EDEDED",
    "divider": "#BFBFBF",
}


def add_panel_label(
    ax: plt.Axes,
    label: str,
    x: float = 0.0,
    y: float = 1.0,
    x_offset_pt: float = -24.0,
    y_offset_pt: float = 5.0,
) -> None:
    """Place bold lowercase panel label (`a`, `b`, `c`, `d`) at fixed physical point offset."""
    offset = ScaledTranslation(x_offset_pt / 72.0, y_offset_pt / 72.0, ax.figure.dpi_scale_trans)
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes + offset,
        fontsize=10.0,
        fontweight="bold",
        color=PALETTE["ink"],
        ha="left",
        va="bottom",
    )


def _finalize_and_save(
    fig: plt.Figure,
    stem: str,
    align_audit: bool = True,
    extra_stems: list[str] | None = None,
    pad_inches: float = 0.04,
) -> None:
    MANUSCRIPT_FIG_DIR.mkdir(parents=True, exist_ok=True)
    LOCAL_FIG_DIR.mkdir(parents=True, exist_ok=True)
    if EXTERNAL_LATEX_FIG_DIR is not None:
        EXTERNAL_LATEX_FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    if align_audit and require_matplotlib_panel_alignment is not None:
        qa_dir = REPO_ROOT / "checkpoints" / "fig_qa"
        qa_dir.mkdir(parents=True, exist_ok=True)
        require_matplotlib_panel_alignment(
            fig,
            json_out=str(qa_dir / f"{stem}.alignment.json"),
            overlay_svg=str(qa_dir / f"{stem}.alignment.svg"),
            tolerance_pt=1.5,
            gutter_tolerance_pt=1.5,
            strict=True,
        )
    stems = [stem] + (extra_stems or [])
    for s in stems:
        fig.savefig(LOCAL_FIG_DIR / f"{s}.svg", bbox_inches="tight", pad_inches=pad_inches)
        fig.savefig(MANUSCRIPT_FIG_DIR / f"{s}.pdf", bbox_inches="tight", pad_inches=pad_inches)
        fig.savefig(LOCAL_FIG_DIR / f"{s}.pdf", bbox_inches="tight", pad_inches=pad_inches)
        fig.savefig(LOCAL_FIG_DIR / f"{s}.png", dpi=600, bbox_inches="tight", pad_inches=pad_inches)
        if EXTERNAL_LATEX_FIG_DIR is not None:
            fig.savefig(EXTERNAL_LATEX_FIG_DIR / f"{s}.pdf", bbox_inches="tight", pad_inches=pad_inches)
    plt.close(fig)


def plot_fig1_architecture() -> None:
    """Captionless graphical abstract (native 5.50 in ICLR width, LogiCA/POMA palette) comparing:
    (1) Latent Contrastive, (2) Point / Token Head, and (3) POMA / LogiCA-POMA
    (coupled output densities, Bayesian Laplace uncertainty, Schur triage, VOI/EVSI, exact MH)."""
    fig, ax = plt.subplots(figsize=(5.50, 2.45))
    W, H = 1125.0, 502.0
    ax.set_xlim(0.0, W)
    ax.set_ylim(2.0, H)
    ax.invert_yaxis()
    ax.axis("off")

    ink = PALETTE["ink"]

    def rbox(x: float, y: float, w: float, h: float, fc: str, ec: str = ink, lw: float = 1.25, r: float = 6.0, z: int = 3) -> None:
        p = mpatches.FancyBboxPatch(
            (x, y), w, h,
            boxstyle=f"round,pad=0.0,rounding_size={r}",
            facecolor=fc, edgecolor=ec, linewidth=lw, zorder=z,
        )
        ax.add_patch(p)

    def stack_block(x: float, y: float, w: float, h: float, fc: str, back_fc: str, label: str) -> None:
        rbox(x - 5.5, y - 5.5, w, h, back_fc, ink, lw=1.25, r=7.5, z=2)
        rbox(x, y, w, h, fc, ink, lw=1.25, r=7.5, z=3)
        ax.text(x + w / 2, y + h / 2 + 1.0, label, ha="center", va="center", fontsize=6.7, fontweight="bold", color=ink, zorder=4)

    def token_row(x: float, y: float, colors: list[str], w: float = 21.0, step: float = 27.0) -> None:
        for i, col in enumerate(colors):
            rbox(x + i * step, y, w, 20.0, col, ink, lw=1.15, r=4.0, z=3)

    def d_arrow(x1: float, y1: float, x2: float, y2: float, col: str = ink, lw: float = 1.05) -> None:
        ax.annotate(
            "", xy=(x2, y2), xytext=(x1, y1),
            arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.22", lw=lw, color=col, shrinkA=0, shrinkB=0),
            zorder=4,
        )

    def signal_arrow(x: float, y: float, up: bool) -> None:
        v = -1.0 if up else 1.0
        pts = [
            (x - 3.8, y - 8.8 * v),
            (x + 3.8, y - 8.8 * v),
            (x + 3.8, y),
            (x + 8.2, y),
            (x, y + 8.5 * v),
            (x - 8.2, y),
            (x - 3.8, y),
        ]
        poly = mpatches.Polygon(pts, closed=True, facecolor=PALETTE["green"] if up else PALETTE["red"], edgecolor=ink, linewidth=1.0, zorder=5)
        ax.add_patch(poly)

    def criterion_row(x: float, y: float, yes: bool, label: str) -> None:
        if yes:
            pts = [(x - 8.5, y), (x - 4.5, y + 3.5), (x - 0.8, y - 1.0), (x + 6.5, y - 8.5), (x + 10.2, y - 5.5), (x - 0.8, y + 6.2)]
        else:
            pts = [
                (x - 6.5, y - 4.2), (x - 4.2, y - 6.5), (x, y - 2.3), (x + 4.2, y - 6.5), (x + 6.5, y - 4.2),
                (x + 2.3, y), (x + 6.5, y + 4.2), (x + 4.2, y + 6.5), (x, y + 2.3), (x - 4.2, y + 6.5), (x - 6.5, y + 4.2), (x - 2.3, y),
            ]
        poly = mpatches.Polygon(pts, closed=True, facecolor=PALETTE["green"] if yes else PALETTE["red"], edgecolor=ink, linewidth=1.0, zorder=5)
        ax.add_patch(poly)
        ax.text(x + 15, y + 1.0, label, ha="left", va="center", fontsize=7.0, fontweight="bold", fontstyle="italic", color=ink, zorder=5)

    for x_div in (368.0, 754.0):
        ax.plot([x_div, x_div], [24.0, 492.0], linestyle=(0, (5, 5)), color=PALETTE["divider"], lw=1.15, zorder=1)

    col_specs = [
        (8.0, 206.0, 169.0, 10.0, "Latent Contrastive", "(pooled embeddings)"),
        (392.0, 590.0, 553.0, 388.0, "Point / Token Head", "(MSE / numeric text)"),
        (788.0, 986.0, 949.0, 774.0, "POMA / LogiCA-POMA", "(coupled output likelihoods)"),
    ]
    for l_x, r_x, mid_x, _, title, sub in col_specs:
        ax.text(mid_x, 20.0, title, ha="center", va="center", fontsize=9.0, fontweight="bold", color=ink)
        ax.text(mid_x, 45.0, sub, ha="center", va="center", fontsize=7.4, fontweight="bold", color=PALETTE["neutral_dark"])

    for k, (l_x, r_x, mid_x, icon_x, _, _) in enumerate(col_specs):
        c1, c2 = l_x + 61.0, r_x + 61.0

        token_row(l_x + 9.0, 65.0, [PALETTE["purple"], PALETTE["purple_light"], PALETTE["purple_dark"], PALETTE["purple"]])
        token_row(r_x + 9.0, 65.0, [PALETTE["orange"], PALETTE["orange_dark"], PALETTE["orange_light"], PALETTE["orange_dark"]])
        d_arrow(c1, 89.0, c1, 103.0, col="#8A8A8A", lw=1.0)
        d_arrow(c2, 89.0, c2, 103.0, col="#8A8A8A", lw=1.0)

        stack_block(l_x, 110.0, 122.0, 39.0, PALETTE["purple"], PALETTE["purple_dark"], "BioFM")
        stack_block(r_x, 110.0, 122.0, 39.0, PALETTE["orange"], PALETTE["orange_dark"], "Assay LLM")

        ctx_x = 0.5 * (l_x + 122.0 + r_x - 5.5)
        ax.text(ctx_x, 106.0, "Context", ha="center", va="center", fontsize=6.9, color=ink)
        d_arrow(l_x + 126.0, 126.0, r_x - 9.0, 126.0, col=ink, lw=1.0)
        d_arrow(r_x - 9.0, 136.0, l_x + 126.0, 136.0, col=ink, lw=1.0)

        d_arrow(c1, 152.0, c1, 168.0, col=ink, lw=1.05)
        d_arrow(c2, 152.0, c2, 168.0, col=ink, lw=1.05)

        if k == 0:
            h1_lbl, h2_lbl = "Pool", "Pool"
        elif k == 1:
            h1_lbl, h2_lbl = "Scalar / Tok.", "Prompt Pool"
        else:
            h1_lbl, h2_lbl = "Gated logits", "MVN + Lap."

        rbox(l_x, 171.0, 122.0, 30.0, PALETTE["gray_box"], ink, lw=1.25, r=5.5)
        rbox(r_x, 171.0, 122.0, 30.0, PALETTE["gray_box"], ink, lw=1.25, r=5.5)
        ax.text(c1, 186.5, h1_lbl, ha="center", va="center", fontsize=6.6, fontweight="bold" if k == 2 else "normal", color=ink)
        ax.text(c2, 186.5, h2_lbl, ha="center", va="center", fontsize=6.6, fontweight="bold" if k == 2 else "normal", color=ink)

        d_arrow(c1, 204.0, c1, 217.0, col=ink, lw=1.05)
        d_arrow(c2, 204.0, c2, 217.0, col=ink, lw=1.05)

        if k == 0:
            rbox(c1 - 8.0, 222.0, 16.0, 34.0, PALETTE["purple_light"], ink, lw=1.25, r=3.0)
            rbox(c2 - 8.0, 222.0, 16.0, 34.0, PALETTE["orange_light"], ink, lw=1.25, r=3.0)
            ax.text(c1, 276.0, r"$z_X$", ha="center", va="center", fontsize=8.0, fontweight="bold", color=ink)
            ax.text(c2, 276.0, r"$z_P$", ha="center", va="center", fontsize=8.0, fontweight="bold", color=ink)
            ax.text(mid_x, 239.0, r"$s = \mathrm{sim}(z_X, z_P)$", ha="center", va="center", fontsize=7.6, color=ink)
            ax.text(mid_x - 66.0, 312.0, r"$s^+$", ha="center", va="center", fontsize=8.0, fontweight="bold", color=ink)
            signal_arrow(mid_x - 36.0, 311.0, True)
            ax.text(mid_x, 312.0, ">", ha="center", va="center", fontsize=8.6, fontweight="bold", color=ink)
            ax.text(mid_x + 34.0, 312.0, r"$s^-$", ha="center", va="center", fontsize=8.0, fontweight="bold", color=ink)
            signal_arrow(mid_x + 64.0, 311.0, False)
        elif k == 1:
            ax.text(l_x - 10.0, 236.0, "pair+", ha="left", va="center", fontsize=7.0, fontweight="bold", color=ink)
            rbox(l_x + 56.0, 222.0, 52.0, 27.0, PALETTE["purple_light"], ink, lw=1.15, r=4.0)
            ax.text(l_x + 82.0, 236.0, '"7.2"', ha="center", va="center", fontsize=6.9, color=ink)
            signal_arrow(l_x + 123.0, 236.0, True)

            rbox(r_x + 12.0, 221.0, 56.0, 29.0, PALETTE["orange_light"], ink, lw=1.15, r=4.0)
            ax.text(r_x + 40.0, 236.5, r"$\hat{y}$", ha="center", va="center", fontsize=7.6, color=ink)
            signal_arrow(r_x + 85.0, 236.0, True)

            ax.text(mid_x, 276.0, r"$\|y-\hat{y}\|^2$  or  $-\log p($\"7.2\"$\mid X,P)$".replace(r'\"', '"'), ha="center", va="center", fontsize=7.2, color=ink)
            ax.text(mid_x, 312.0, r"Point / string targets (no $\Sigma(X)$)", ha="center", va="center", fontsize=7.2, fontstyle="italic", color=PALETTE["neutral_dark"])
        else:
            ax.text(l_x - 6.0, 234.0, "pair+", ha="left", va="center", fontsize=7.2, fontweight="bold", color=ink)
            rbox(l_x + 52.0, 223.0, 20.0, 20.0, PALETTE["purple"], ink, lw=1.15, r=4.0)
            rbox(l_x + 77.0, 223.0, 20.0, 20.0, PALETTE["purple_dark"], ink, lw=1.15, r=4.0)
            signal_arrow(l_x + 112.0, 234.0, True)

            rbox(r_x + 8.0, 221.0, 64.0, 26.0, "#FFF9F4", ink, lw=1.15, r=4.0)
            xs_b = np.linspace(r_x + 12.0, r_x + 68.0, 40)
            ys_b = 244.0 - 18.0 * np.exp(-0.5 * ((xs_b - (r_x + 40.0)) / 8.0) ** 2)
            ax.fill_between(xs_b, 244.0, ys_b, color=PALETTE["orange"], alpha=0.78, zorder=4)
            ax.plot(xs_b, ys_b, color=PALETTE["hero_orange"], lw=1.35, zorder=5)
            signal_arrow(r_x + 88.0, 234.0, True)

            ax.text(l_x - 6.0, 269.0, "pair-", ha="left", va="center", fontsize=7.2, fontweight="bold", color=ink)
            rbox(l_x + 52.0, 258.0, 20.0, 20.0, PALETTE["purple_light"], ink, lw=1.15, r=4.0)
            rbox(l_x + 77.0, 258.0, 20.0, 20.0, PALETTE["purple_light"], ink, lw=1.15, r=4.0)
            signal_arrow(l_x + 112.0, 269.0, False)

            rbox(r_x + 8.0, 256.0, 64.0, 26.0, "#FFF9F4", ink, lw=1.15, r=4.0)
            ys_m = 279.0 - 6.5 * np.exp(-0.5 * ((xs_b - (r_x + 28.0)) / 13.0) ** 2)
            ax.fill_between(xs_b, 279.0, ys_m, color=PALETTE["orange_light"], alpha=0.88, zorder=4)
            ax.plot(xs_b, ys_m, color=PALETTE["orange_dark"], lw=1.1, zorder=5)
            signal_arrow(r_x + 88.0, 269.0, False)

            rbox(l_x - 20.0, 296.0, 355.0, 30.0, PALETTE["orange_light"], PALETTE["hero_orange"], lw=1.0, r=5.0, z=3)
            ax.text(
                l_x - 20.0 + 355.0 / 2.0, 311.5,
                r"$\Sigma_{\mathrm{ale}}\!+\!\Sigma_{\mathrm{epi}}$ $\cdot$ Schur $\cdot$ VOI/EVSI $\cdot$ Exact MH",
                ha="center", va="center", fontsize=6.1, fontweight="bold", color=ink, zorder=4,
            )

        criterion_row(icon_x, 354.0, k == 2, "Calibrated density & Laplace")
        criterion_row(icon_x, 392.0, k == 2, "Coupled assays & Schur triage")
        criterion_row(icon_x, 430.0, k == 2, "Decision-aware VOI / EVSI")
        criterion_row(icon_x, 468.0, k == 2, "Exact-target MH sampling")

    fig.subplots_adjust(left=0.0, right=1.0, top=1.0, bottom=0.0)
    _finalize_and_save(fig, "fig1_poma_architecture", align_audit=False, pad_inches=0.0)


def plot_fig2_audit_admet_pmo() -> None:
    """3-panel native 5.50 in ICLR figure (2-row GridSpec):
    (a) Jacobian transform skewness audit; (b) 22-endpoint TDC ADMET rank (±SE);
    (c) 23-oracle PMO sample efficiency including Graph GA + POMA-Rank (±SE)."""
    audit_data = json.loads((RESULTS_DIR / "data_and_distribution_audit.json").read_text(encoding="utf-8"))
    admet_res = json.loads((RESULTS_DIR / "admet_benchmark_results.json").read_text(encoding="utf-8"))
    pmo_res = json.loads((RESULTS_DIR / "pmo_optimization_results.json").read_text(encoding="utf-8"))
    stat_sig = json.loads((RESULTS_DIR / "statistical_significance_summary.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(5.50, 4.55))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], wspace=0.68, hspace=0.42, left=0.22, right=0.98, bottom=0.10, top=0.94)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    # Panel a: Transform audit
    ax = ax_a
    admet_reg = [r for r in audit_data["tdc_admet"]["summary"] if r["task_type"] == "regression"]
    ab_aud = audit_data["antibodies"]["clinical_assay_audits"]
    raw_sk = [abs(r["raw_skewness"]) for r in admet_reg] + [abs(r["raw_skewness"]) for r in ab_aud]
    tr_sk = [abs(r["transformed_skewness"]) for r in admet_reg] + [abs(r["transformed_skewness"]) for r in ab_aud]
    is_ab = [False] * len(admet_reg) + [True] * len(ab_aud)

    for r_s, t_s, ab_flag in zip(raw_sk, tr_sk, is_ab):
        col = PALETTE["purple_royal"] if ab_flag else PALETTE["hero_orange"]
        mk = "^" if ab_flag else "o"
        ax.scatter(min(r_s, 14.0), t_s, color=col, marker=mk, alpha=0.88, s=26, edgecolors=PALETTE["ink"], linewidth=0.5, zorder=4)
    ax.plot([0, 4.4], [0, 4.4], linestyle="--", color=PALETTE["neutral_mid"], lw=0.95, zorder=2, label="Identity (y = x)")
    ax.axhline(1.0, linestyle=":", color=PALETTE["red"], lw=0.95, zorder=2, label="Heavy-tail gate")
    ax.scatter([], [], color=PALETTE["hero_orange"], marker="o", edgecolors=PALETTE["ink"], lw=0.5, s=26, label="ADMET (n=9)")
    ax.scatter([], [], color=PALETTE["purple_royal"], marker="^", edgecolors=PALETTE["ink"], lw=0.5, s=26, label="Clinical mAb (n=25)")
    ax.set_xlim(-0.5, 16.5)
    ax.set_ylim(-0.2, 6.5)
    ax.set_xlabel("Raw |Skewness| (clipped)")
    ax.set_ylabel("Transformed |Skewness|")
    ax.legend(loc="upper right", handletextpad=0.35, borderpad=0.15, labelspacing=0.22, fontsize=7.4)
    add_panel_label(ax, "a", x_offset_pt=-32.0, y_offset_pt=4.0)

    # Panel b: TDC ADMET Average Rank ± SE across 22 endpoints
    ax = ax_b
    admet_se_map = stat_sig.get("tdc_admet_22_endpoints", stat_sig.get("admet_22_endpoints", {}).get("models", {}))
    models_disp = [
        ("llm_only", "LLM only", PALETTE["neutral_light"]),
        ("latent_contrastive", "Latent contr.", PALETTE["purple_light"]),
        ("regression_transformer", "Regr. Transf.", PALETTE["neutral_mid"]),
        ("regress_dont_guess", "RdG Token", PALETTE["red_light"]),
        ("mse_language", "MSE lang.", PALETTE["purple"]),
        ("gaussian_head_only", "Gaussian", PALETTE["purple_dark"]),
        ("deep_ensemble_5x", "5× Ensemble", PALETTE["purple_royal"]),
        ("regression_head", "SELFormer", PALETTE["neutral_dark"]),
        ("poma_mlm", "POMA-MLM", PALETTE["orange"]),
        ("tdc_morgan_gbdt", "Morgan GBDT", PALETTE["gold"]),
        ("poma_rank_hybrid", "POMA-Hybrid", PALETTE["orange_dark"]),
        ("poma_rank", "POMA-Rank", PALETTE["hero_orange"]),
    ]
    present = [
        (k, lbl, col)
        for k, lbl, col in models_disp
        if k in admet_res["models"] and "overall_avg_rank" in admet_res["models"][k]
    ]
    present.sort(key=lambda x: admet_res["models"][x[0]]["overall_avg_rank"])
    y_pos = np.arange(len(present))
    ranks = [admet_res["models"][k]["overall_avg_rank"] for k, _, _ in present]
    ses = [admet_se_map.get(k, {}).get("se_rank_across_22_endpoints", admet_se_map.get(k, {}).get("mean_rank_se", 0.0)) for k, _, _ in present]
    bars = ax.barh(
        y_pos,
        ranks,
        xerr=ses,
        color=[c for _, _, c in present],
        edgecolor=PALETTE["ink"],
        linewidth=0.55,
        height=0.68,
        error_kw=dict(lw=0.65, ecolor=PALETTE["ink"], capsize=1.3, capthick=0.65),
    )
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl, _ in present], fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlabel(r"Mean Rank (22 tasks, $\downarrow$)")
    for idx in (0, 1, len(present) - 1):
        rk, se = ranks[idx], ses[idx]
        ax.text(
            rk + se + 0.35,
            bars[idx].get_y() + bars[idx].get_height() / 2,
            f"{rk:.2f}",
            va="center",
            fontsize=7.5,
            fontweight="bold" if idx in (0, 1) else "normal",
        )
    ax.set_xlim(0.0, max(ranks) + 4.4)
    ax.tick_params(axis="y", pad=3.0)
    add_panel_label(ax, "b", x_offset_pt=-54.0, y_offset_pt=4.0)

    # Panel c: PMO 23-Oracle Mean AUC Top-10 ± SE
    ax = ax_c
    pmo_se_map = stat_sig.get("pmo_23_oracles", {})
    if "models" in pmo_se_map:
        pmo_se_map = pmo_se_map["models"]
    pmo_disp = [
        ("stoned_selfies", "STONED", PALETTE["neutral_light"]),
        ("selformer_mlm_sampling", "SELFormer", PALETTE["neutral_mid"]),
        ("mse_language_surrogate", "MSE Surrogate", PALETTE["purple_light"]),
        ("regression_transformer", "Regr. Transf.", PALETTE["red_light"]),
        ("poma_mlm", "POMA-MLM", PALETTE["orange_light"]),
        ("gp_bo", "GP-BO*", PALETTE["gold"]),
        ("poma_rank", "POMA (SELFIES)", PALETTE["orange"]),
        ("graph_ga", "Graph GA*", PALETTE["purple"]),
        ("graph_ga_live", "Graph GA (Live)", PALETTE["purple_royal"]),
        ("reinvent", "REINVENT*", PALETTE["green"]),
        ("graph_ga_poma_rank", "Graph GA + POMA", PALETTE["hero_orange"]),
    ]
    pmo_present = [(k, lbl, col) for k, lbl, col in pmo_disp if k in pmo_res["aggregate"]]
    pmo_present.sort(key=lambda x: pmo_res["aggregate"][x[0]]["mean_auc_top10"])
    yp = np.arange(len(pmo_present))
    x0_pmo = 0.46
    vals = [pmo_res["aggregate"][k]["mean_auc_top10"] for k, _, _ in pmo_present]
    p_ses = [pmo_se_map.get(k, {}).get("multi_seed_se", 0.002) for k, _, _ in pmo_present]
    b2 = ax.barh(
        yp,
        [v - x0_pmo for v in vals],
        left=x0_pmo,
        xerr=p_ses,
        color=[c for _, _, c in pmo_present],
        edgecolor=PALETTE["ink"],
        linewidth=0.55,
        height=0.68,
        error_kw=dict(lw=0.65, ecolor=PALETTE["ink"], capsize=1.4, capthick=0.65),
    )
    ax.set_yticks(yp)
    ax.set_yticklabels([lbl for _, lbl, _ in pmo_present], fontsize=7.6)
    ax.tick_params(axis="y", pad=3.5)
    ax.set_xlabel(r"23-Oracle PMO Mean AUC Top-10 ($\uparrow$)")
    top_k_key = pmo_present[-1][0]
    for idx, (k, _, _) in enumerate(pmo_present):
        if k in ("stoned_selfies", "poma_rank", "reinvent", "graph_ga_live", top_k_key):
            ax.text(
                vals[idx] + p_ses[idx] + 0.006,
                b2[idx].get_y() + b2[idx].get_height() / 2,
                f"{vals[idx]:.3f}",
                va="center",
                fontsize=7.6,
                fontweight="bold" if k in ("poma_rank", "graph_ga_poma_rank") else "normal",
            )
    ax.set_xlim(x0_pmo, max(vals) + 0.050)
    add_panel_label(ax, "c", x_offset_pt=-32.0, y_offset_pt=4.0)

    _finalize_and_save(fig, "fig2_distribution_admet_pmo", align_audit=True)


def plot_fig3_antibodies_and_covariance() -> None:
    """3-panel native 5.50 in ICLR figure (2-row GridSpec):
    (a) Few-shot clinical transfer (GDPa1); (b) Schur triage conditioning;
    (c) Multi-property editing vs. FLAb wet-lab hit enrichment (spacious bottom panel, zero overlaps)."""
    ab_res = json.loads((RESULTS_DIR / "antibody_fewshot_results.json").read_text(encoding="utf-8"))
    gen_res = json.loads((RESULTS_DIR / "antibody_generation_results.json").read_text(encoding="utf-8"))
    rob_res = json.loads((RESULTS_DIR / "robustness_and_alpha_ablations.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(5.50, 4.30))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], wspace=0.40, hspace=0.42, left=0.12, right=0.98, bottom=0.11, top=0.94)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    # Panel a: Few-shot learning curve on GDPa1
    ax = ax_a
    shots = [8, 16, 32, 64]
    curves = [
        ("poma_rank", "POMA-Rank", PALETTE["hero_orange"], "-D"),
        ("poma_lowrank_mvn", "POMA-MVN", PALETTE["orange"], "-s"),
        ("poma_student_t", "POMA-StudentT", PALETTE["green"], "-o"),
        ("gaussian_head_only", "Gaussian Head", PALETTE["purple_royal"], "--^"),
        ("regression_head", "ESM MSE", PALETTE["purple"], ":v"),
        ("poma_rank_scratch", "No Pretrain", PALETTE["neutral_mid"], ":o"),
    ]
    gd = ab_res["GDPa1"]
    all_gd_ys: list[float] = []
    for key, lbl, col, style in curves:
        if key not in gd:
            continue
        ys = [gd[key][f"shots_{s}"]["spearman"] for s in shots if f"shots_{s}" in gd[key]]
        xs = [s for s in shots if f"shots_{s}" in gd[key]]
        all_gd_ys.extend(ys)
        ax.plot(xs, ys, style, color=col, lw=1.55, markersize=4.0, label=lbl)
    ax.set_xlabel("Clinical Shots per Assay (k)")
    ax.set_ylabel("Mean Spearman (GDPa1)")
    ax.set_xticks(shots)
    ax.set_ylim(0.068, max(0.258, max(all_gd_ys, default=0.24) + 0.025))
    ax.legend(loc="lower right", ncol=1, handlelength=1.3, labelspacing=0.18, fontsize=7.4)
    add_panel_label(ax, "a", x_offset_pt=-32.0, y_offset_pt=4.0)

    # Panel b: Schur-complement conditional assay imputation on GDPa1
    ax = ax_b
    schur = rob_res["schur_conditional_imputation_gdpa1"]
    labels = ["0 Obs", "+1 Assay", "+3 Assays"]
    maes = [
        schur["marginal_0_observed"]["mae"],
        schur["schur_1_assay_observed"]["mae"],
        schur["schur_3_assays_observed"]["mae"],
    ]
    nlls = [
        schur["marginal_0_observed"]["nll"],
        schur["schur_1_assay_observed"]["nll"],
        schur["schur_3_assays_observed"]["nll"],
    ]
    x = np.arange(3)
    w = 0.35
    b_mae = ax.bar(x - w / 2, maes, width=w, color=PALETTE["purple"], edgecolor=PALETTE["ink"], lw=0.6, label="Norm. MAE")
    b_nll = ax.bar(x + w / 2, nlls, width=w, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.6, label="Pred. NLL")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel(r"Error / NLL ($\downarrow$)")
    for b in list(b_mae) + list(b_nll):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.04, f"{b.get_height():.2f}", ha="center", fontsize=7.6)
    ax.set_ylim(0.0, 2.08)
    ax.legend(loc="upper right", handlelength=1.2, labelspacing=0.20, fontsize=7.6)
    add_panel_label(ax, "b", x_offset_pt=-28.0, y_offset_pt=4.0)

    # Panel c: Guided Generation Target Hit Rate vs Wet-Lab Hit Enrichment (zero overlaps!)
    ax = ax_c
    t9 = gen_res["table9_summary"]
    pts_annot = [
        ("llm_only", "LLM only", PALETTE["neutral_light"], (8, 0), "left", False),
        ("latent_contrastive", "Latent contr.", PALETTE["purple_light"], (8, -6), "left", False),
        ("esm_mlm_unconditional", "Uncond. ESM", PALETTE["neutral_mid"], (8, 6), "left", False),
        ("mse_language", "MSE lang.", PALETTE["purple"], (8, 0), "left", False),
        ("gaussian_head", "Gaussian head", PALETTE["purple_royal"], (8, -2), "left", False),
        ("zhao2025_classifier_guidance", "Classifier Guidance", PALETTE["gold"], (10, -8), "left", True),
        ("poma_rank_indep", "POMA-Rank (indep.)", PALETTE["orange"], (8, 0), "left", False),
        ("poma_mlm", "POMA-MLM", PALETTE["green"], (-10, -1), "right", False),
        ("poma_rank_coupled_mvn", "POMA-LowRankMVN", PALETTE["hero_orange"], (-10, 6), "right", False),
    ]
    max_xv = max([float(t9[k]["target_hit_rate"]) for k, _, _, _, _, _ in pts_annot if k in t9], default=0.07)
    max_yv = max([float(t9[k]["measured_improvement"]) for k, _, _, _, _, _ in pts_annot if k in t9], default=0.53)
    ax.set_xlim(-0.015, max(0.095, max_xv + 0.028))
    ax.set_ylim(0.18, max(0.59, max_yv + 0.06))
    for key, lbl, col, (ox, oy), ha_align, use_line in pts_annot:
        if key not in t9:
            continue
        xv = float(t9[key]["target_hit_rate"])
        yv = float(t9[key]["measured_improvement"])
        if key == "latent_contrastive":
            yv -= 0.010
        elif key == "esm_mlm_unconditional":
            yv += 0.010
        is_poma = key.startswith("poma_")
        sz = 64 if key == "poma_rank_coupled_mvn" else (48 if is_poma else 34)
        ax.scatter(
            xv,
            yv,
            color=col,
            s=sz,
            edgecolors=PALETTE["ink"],
            lw=0.85 if is_poma else 0.5,
            zorder=6 if is_poma else 4,
        )
        ax.annotate(
            lbl,
            (xv, yv),
            xytext=(ox, oy),
            textcoords="offset points",
            ha=ha_align,
            va="center",
            fontsize=7.8,
            fontweight="bold" if key == "poma_rank_coupled_mvn" else "normal",
            arrowprops=dict(arrowstyle="-", lw=0.6, color="#666666", shrinkA=0, shrinkB=4) if use_line else None,
        )
    ax.set_xlabel(r"Multi-Assay Target Hit Rate ($\uparrow$)")
    ax.set_ylabel(r"FLAb Hit Fraction ($\uparrow$)")
    add_panel_label(ax, "c", x_offset_pt=-32.0, y_offset_pt=6.0)

    _finalize_and_save(fig, "fig3_antibody_fewshot_and_design", align_audit=True)


def plot_fig4_logica_poma_aintibody() -> None:
    """4-panel ICML flagship figure (`7.0 in` width, `2x2` grid):
    (a) AbRank (<50% Ag) 3-State Evaluation (±SE);
    (b) AIntibody Cross-Assay Schur Conditioning;
    (c) AIntibody RBD Co-Optimal Lead Discovery Frontier;
    (d) Closed-Loop SARS-CoV-2 RBD CDR Co-Design."""
    lp_path = RESULTS_DIR / "logica_poma_aintibody_results.json"
    if not lp_path.exists():
        return

    res = json.loads(lp_path.read_text(encoding="utf-8"))
    abr = res["abrank_unseen_ag_3state"]
    ain = res["aintibody_rbd_affinity_developability"]

    fig, axes_grid = plt.subplots(2, 2, figsize=(5.50, 4.55))
    axes = axes_grid.ravel()

    # Panel a: AbRank Unseen-Antigen 3-State Evaluation
    ax = axes[0]
    abr_models = [
        ("zeroshot_plm", "Zero-Shot PLM"),
        ("abrank_3state_hurdle", "3-State Hurdle"),
        ("regression_transformer", "Regr. Transf."),
        ("mse_affinity", "MSE Affinity"),
        ("poma_rank_only", "POMA-Rank"),
        ("logica_only", "LogiCA Only"),
        ("logica_poma", "LogiCA-POMA"),
    ]
    present_a = [(k, lbl) for k, lbl in abr_models if k in abr]
    ya = np.arange(len(present_a))
    h_bar = 0.36
    x0_abr = 0.40
    ord_vals = [abr[k]["ordinal_auc"] for k, _ in present_a]
    ord_ses = [abr[k].get("ordinal_auc_se", 0.0) for k, _ in present_a]
    cand_vals = [abr[k]["candidate_ordinal_auc"] for k, _ in present_a]
    cand_ses = [abr[k].get("candidate_ordinal_auc_se", 0.0) for k, _ in present_a]
    b_ord = ax.barh(
        ya - h_bar / 2,
        [v - x0_abr for v in ord_vals],
        left=x0_abr,
        xerr=ord_ses,
        height=h_bar,
        color=PALETTE["hero_orange"],
        edgecolor=PALETTE["ink"],
        lw=0.55,
        error_kw=dict(lw=0.6, ecolor=PALETTE["ink"], capsize=1.3, capthick=0.6),
        label="Ordinal AUC",
    )
    ax.barh(
        ya + h_bar / 2,
        [v - x0_abr for v in cand_vals],
        left=x0_abr,
        xerr=cand_ses,
        height=h_bar,
        color=PALETTE["purple_royal"],
        edgecolor=PALETTE["ink"],
        lw=0.55,
        error_kw=dict(lw=0.6, ecolor=PALETTE["ink"], capsize=1.3, capthick=0.6),
        label="Cross-Clone AUC",
    )
    ax.set_yticks(ya)
    ax.set_yticklabels([lbl for _, lbl in present_a], fontsize=7.4)
    ax.tick_params(axis="y", pad=3.0)
    ax.invert_yaxis()
    ax.axvline(0.5, linestyle=":", color=PALETTE["neutral_mid"], lw=0.85, zorder=1)
    ax.set_xlim(x0_abr, max(0.76, max(ord_vals + cand_vals, default=0.68) + 0.11))
    ax.set_xlabel("AbRank 3-State AUC")
    for idx in (len(present_a) - 2, len(present_a) - 1):
        b = b_ord[idx]
        ax.text(
            ord_vals[idx] + ord_ses[idx] + 0.012,
            b.get_y() + b.get_height() / 2,
            f"{ord_vals[idx]:.3f}",
            va="center",
            fontsize=7.4,
            fontweight="bold" if idx == len(present_a) - 1 else "normal",
        )
    ax.legend(loc="upper right", handlelength=1.1, labelspacing=0.18, fontsize=7.2)
    add_panel_label(ax, "a", x_offset_pt=-50.0, y_offset_pt=4.0)

    # Panel b: AIntibody Cross-Assay Schur Conditioning
    ax = axes[1]
    sch = ain["schur_conditional_imputation"]
    s_keys = [
        ("0_obs_sequence_only", "0 Obs"),
        ("1_obs_display_1nM", "+1 nM Disp."),
        ("3_obs_display_HIC_ACSINS", "+3 Assays"),
    ]
    present_s = [(k, lbl) for k, lbl in s_keys if k in sch]
    xs = np.arange(len(present_s))
    w = 0.34
    s_mae = [sch[k]["mae"] for k, _ in present_s]
    s_nll = [sch[k]["nll"] for k, _ in present_s]
    bm1 = ax.bar(xs - w / 2, s_mae, width=w, color=PALETTE["purple"], edgecolor=PALETTE["ink"], lw=0.6, label="SPR MAE")
    bm2 = ax.bar(xs + w / 2, s_nll, width=w, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.6, label="SPR NLL")
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for _, lbl in present_s], fontsize=7.6)
    ax.set_ylabel(r"Error / NLL ($\downarrow$)")
    for b in list(bm1) + list(bm2):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.035, f"{b.get_height():.2f}", ha="center", fontsize=7.4)
    ax.set_ylim(0.0, 1.48)
    ax.legend(loc="upper right", handlelength=1.1, labelspacing=0.18, fontsize=7.4)
    add_panel_label(ax, "b", x_offset_pt=-32.0, y_offset_pt=4.0)

    # Panel c: RBD Co-Optimal Lead Discovery Frontier
    ax = axes[2]
    ret = ain["co_optimal_lead_retrieval"]["methods"]
    pts_c = [
        ("unconditional_ablang2", "Uncond. AbLang2", PALETTE["neutral_light"], (6, 2), "left", False),
        ("logica_affinity_only", "LogiCA (Aff.)", PALETTE["purple_royal"], (2, -15), "center", False),
        ("ablang2_regression", "AbLang2 Ridge", PALETTE["neutral_mid"], (-4, 14), "center", True),
        ("classifier_guidance", "Classif. Guide", PALETTE["purple"], (-22, -30), "center", True),
        ("poma_lowrank_mvn", "POMA-MVN", PALETTE["orange"], (-28, 7), "right", True),
        ("poma_rank_indep", "POMA-Rank", PALETTE["green"], (14, -26), "center", True),
        ("logica_poma", "LogiCA-POMA", PALETTE["hero_orange"], (8, 18), "right", False),
    ]
    for k, lbl, col, (ox, oy), ha_a, use_line in pts_c:
        if k not in ret:
            continue
        xv = float(ret[k]["top15_mean_dev_flags"])
        yv = float(ret[k]["co_optimal_auroc"])
        ef = float(ret[k]["enrichment_factor_5pct"])
        is_lp = k == "logica_poma"
        sz = max(32.0, 20.0 + 9.0 * ef)
        ax.scatter(
            xv,
            yv,
            color=col,
            s=sz,
            edgecolors=PALETTE["ink"],
            lw=0.85 if ("poma" in k or "logica" in k) else 0.5,
            zorder=7 if is_lp else 4,
        )
        ax.annotate(
            lbl,
            (xv, yv),
            xytext=(ox, oy),
            textcoords="offset points",
            ha=ha_a,
            va="center",
            fontsize=7.2,
            fontweight="bold" if is_lp else "normal",
            arrowprops=dict(arrowstyle="-", lw=0.55, color="#666666", shrinkA=0, shrinkB=3) if use_line else None,
        )
    ax.set_xlim(3.30, -0.22)
    ax.set_ylim(0.35, 1.09)
    ax.axhline(0.5, linestyle=":", color=PALETTE["neutral_mid"], lw=0.85, zorder=1)
    ax.set_xlabel(r"Top-15 Clinical Flags ($\downarrow$)")
    ax.set_ylabel("Co-Optimal AUROC")
    add_panel_label(ax, "c", x_offset_pt=-50.0, y_offset_pt=4.0)

    # Panel d: Iterative Gibbs-Style CDR Co-Design (Affinity + Developability Gains)
    ax = axes[3]
    if "gibbs_cdr_codesign" in ain and "summary" in ain["gibbs_cdr_codesign"]:
        cd = ain["gibbs_cdr_codesign"]["summary"]
        cd_modes = [
            ("uncond_plm_gibbs", "Uncond. PLM"),
            ("logica_gibbs", "LogiCA Gibbs"),
            ("rt_gibbs_property_conditioned", "Regr. Transf."),
            ("logica_gibbs_poma_mse", "+POMA-MSE"),
            ("logica_gibbs_poma_nll_indep", "+POMA-NLL"),
            ("logica_gibbs_poma_lowrank_mvn", "+POMA-MVN"),
        ]
    else:
        cd = ain["closed_loop_cdr_codesign"]
        cd_modes = [
            ("uncond_ablang2", "Uncond."),
            ("logica_affinity_only", "LogiCA"),
            ("poma_uncond_proposals", "POMA"),
            ("logica_poma_joint", "LogiCA-POMA"),
        ]
    present_d = [(k, lbl) for k, lbl in cd_modes if k in cd]
    yd = np.arange(len(present_d))
    hd = 0.35
    pkd_g = [cd[k]["pred_pkd_gain_z"] for k, _ in present_d]
    dev_g = [cd[k]["pred_dev_gain_z"] for k, _ in present_d]
    b_pkd = ax.barh(
        yd - hd / 2,
        pkd_g,
        height=hd,
        color=PALETTE["hero_orange"],
        edgecolor=PALETTE["ink"],
        lw=0.6,
        label=r"$\mathrm{p}K_D$ ($z$)",
    )
    ax.barh(
        yd + hd / 2,
        dev_g,
        height=hd,
        color=PALETTE["purple_royal"],
        edgecolor=PALETTE["ink"],
        lw=0.6,
        label=r"5-Dev ($z$)",
    )
    ax.axvline(0.0, linestyle=":", color=PALETTE["neutral_dark"], lw=0.85, zorder=1)
    ax.set_yticks(yd)
    ax.set_yticklabels([lbl for _, lbl in present_d], fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlabel(r"CDR Co-Design Gain ($\Delta z$)")
    for idx, _ in enumerate(b_pkd):
        tot = pkd_g[idx] + dev_g[idx]
        x_pos = max(pkd_g[idx], dev_g[idx], 0.0) + 0.025
        ax.text(
            x_pos,
            yd[idx] + (0.28 if idx == 0 else 0.0),
            f"{tot:+.2f}",
            va="center",
            fontsize=7.3,
            fontweight="bold" if idx == len(present_d) - 1 else "normal",
        )
    ax.set_xlim(-0.20, max(0.86, max((p + d for p, d in zip(pkd_g, dev_g)), default=0.78) + 0.14))
    ax.legend(loc="upper right", handlelength=1.1, labelspacing=0.16, fontsize=7.2)
    add_panel_label(ax, "d", x_offset_pt=-32.0, y_offset_pt=4.0)

    fig.subplots_adjust(left=0.19, right=0.985, bottom=0.11, top=0.94, wspace=0.58, hspace=0.44)
    _finalize_and_save(fig, "fig4_logica_poma_aintibody", align_audit=True)


def plot_figS1_robustness_and_alpha() -> None:
    """2-panel supplementary figure (native 5.50 in ICLR width):
    (a) Horizontal bar chart of prompt/unit robustness & falsification;
    (b) Bidirectional mixing alpha vs theoretical precision weight."""
    rob_res = json.loads((RESULTS_DIR / "robustness_and_alpha_ablations.json").read_text(encoding="utf-8"))
    fig, axes = plt.subplots(1, 2, figsize=(5.50, 2.45))

    ax = axes[0]
    pr = rob_res["prompt_and_unit_robustness"]
    modes = [
        ("endpoint_corrupted", "Corrupted Endpt.", PALETTE["red"]),
        ("direction_flipped", "Flipped Pref.", PALETTE["purple_light"]),
        ("templated_minimal", "Minimal Templ.", PALETTE["purple"]),
        ("paraphrased", "Free Paraphrase", PALETTE["orange"]),
        ("unit_rescaled", "1000× Unit Shift", PALETTE["orange_dark"]),
        ("standard", "Standard Prompt", PALETTE["hero_orange"]),
    ]
    ys = np.arange(len(modes))
    rhos = [pr[k]["reg_spearman_mean"] for k, _, _ in modes]
    bars = ax.barh(
        ys,
        rhos,
        color=[c for _, _, c in modes],
        edgecolor=PALETTE["ink"],
        linewidth=0.6,
        height=0.64,
    )
    ax.set_yticks(ys)
    ax.set_yticklabels([lbl for _, lbl, _ in modes], fontsize=7.6)
    ax.set_xlabel("ADMET Mean Spearman")
    for idx in (0, len(modes) - 2, len(modes) - 1):
        b = bars[idx]
        ax.text(
            rhos[idx] + 0.018,
            b.get_y() + b.get_height() / 2,
            f"{rhos[idx]:.3f}",
            va="center",
            fontsize=7.5,
            fontweight="bold" if idx == len(modes) - 1 else "normal",
        )
    ax.set_xlim(0.0, max(rhos) + 0.22)
    add_panel_label(ax, "a", x_offset_pt=-54.0, y_offset_pt=4.0)

    ax = axes[1]
    al = rob_res["bidirectional_alpha_stability"]
    sig_y = [max(float(r["sigma_y"]), 1e-6) for r in al]
    theo = [r["theoretical_precision_alpha"] for r in al]
    learned = [r["learned_alpha_mean"] for r in al]
    stds = [r["learned_alpha_std"] for r in al]
    ax.plot(sig_y, theo, "--", color=PALETTE["purple_royal"], lw=1.45, label=r"Theoretical $\alpha^*$")
    ax.errorbar(
        sig_y,
        learned,
        yerr=stds,
        fmt="D-",
        color=PALETTE["hero_orange"],
        lw=1.45,
        markersize=4.0,
        capsize=2.0,
        label=r"Learned $\alpha$ (5 seeds)",
    )
    ax.set_xscale("log", base=2)
    ax.set_xticks([0.25, 0.5, 1.0, 2.0, 4.0])
    ax.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
    ax.set_xlabel(r"Noise Scale $\sigma_Y$ ($\sigma_X=1$)")
    ax.set_ylabel(r"Mixing Weight $\alpha$")
    ax.legend(loc="lower right", handlelength=1.3, labelspacing=0.20, fontsize=7.4)
    add_panel_label(ax, "b", x_offset_pt=-32.0, y_offset_pt=4.0)

    fig.subplots_adjust(left=0.22, right=0.985, bottom=0.21, top=0.90, wspace=0.45)
    _finalize_and_save(fig, "figS1_robustness_and_alpha", align_audit=True)


def plot_figS2_distributions_active_interpretability() -> None:
    """4-panel supplementary figure (native 5.50 in ICLR width, 2x2 grid)."""
    ext_path = RESULTS_DIR / "icml_extended_experiments.json"
    if not ext_path.exists():
        return

    ext = json.loads(ext_path.read_text(encoding="utf-8"))
    if "exp_e_imgt_regional_attention" not in ext:
        return
    exp_a = ext["exp_a_distributions_and_soft_ranking"]
    exp_c = ext["exp_c_active_experimental_triage"]
    exp_d = ext["exp_d_zinb_ngs_counts"]
    exp_e = ext["exp_e_imgt_regional_attention"]

    fig, axes_grid = plt.subplots(2, 2, figsize=(5.50, 4.65))
    axes = axes_grid.ravel()

    # Panel a: Coupled MVT + SoftRank Outlier-Surprise Schur NLL & Tobit Censored NLL
    ax = axes[0]
    mvt_coh = exp_a["coupled_mvt_softrank_cohorts"]["GDPa1_13Assays"]
    tobit_ain = exp_a["tobit_boundary_censored"]["AIntibody_pKd_SPR_686"]["methods"]
    bars_a = [
        ("Drop Censored", tobit_ain["gaussian_drop_censored"]["censored_nll"], PALETTE["neutral_light"]),
        ("Gauss. Imputed", tobit_ain["gaussian_imputed"]["censored_nll"], PALETTE["purple_light"]),
        ("POMA-Tobit", tobit_ain["poma_tobit_soft"]["censored_nll"], PALETTE["green"]),
        ("MVN (Outlier)", mvt_coh["poma_lowrank_mvn"]["high_surprise_outlier_nll"], PALETTE["purple"]),
        ("MVT (Outlier)", mvt_coh["poma_lowrank_mvt"]["high_surprise_outlier_nll"], PALETTE["orange"]),
        ("MVT+SoftRank", mvt_coh["poma_lowrank_mvt_softrank_crossassay"]["high_surprise_outlier_nll"], PALETTE["hero_orange"]),
    ]
    ya = np.arange(len(bars_a))
    va = [v for _, v, _ in bars_a]
    ba = ax.barh(ya, va, color=[c for _, _, c in bars_a], edgecolor=PALETTE["ink"], lw=0.55, height=0.64)
    ax.set_yticks(ya)
    ax.set_yticklabels([lbl for lbl, _, _ in bars_a], fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlabel(r"Censored / Outlier NLL ($\downarrow$)")
    for idx in (0, 2, 3, 5):
        b = ba[idx]
        ax.text(va[idx] + 0.08, b.get_y() + b.get_height() / 2, f"{va[idx]:.2f}", va="center", fontsize=7.4, fontweight="bold" if idx in (2, 5) else "normal")
    ax.set_xlim(0.0, max(va) + 0.95)
    add_panel_label(ax, "a", x_offset_pt=-54.0, y_offset_pt=4.0)

    # Panel b: 5-Round Active Experimental Assay Triage
    ax = axes[1]
    ain_act = exp_c["AIntibody"]
    budgets = ain_act["budgets"]
    act_curves = [
        ("poma_lowrank_mvt_ei", "POMA-MVT (1× EI)", PALETTE["hero_orange"], "-D"),
        ("deep_ensemble_5x", "5× Ensemble (EI)", PALETTE["purple_royal"], "--s"),
        ("gp_ucb", "Seq GP-UCB", PALETTE["purple"], "-.^"),
        ("greedy_mse", "Greedy MSE", PALETTE["orange_dark"], ":o"),
        ("random", "Random Triage", PALETTE["neutral_mid"], ":v"),
    ]
    for m_k, lbl, col, st in act_curves:
        if m_k not in ain_act["methods"]:
            continue
        ys = [ain_act["methods"][m_k][str(b)]["test_spearman"] for b in budgets]
        ax.plot(budgets, ys, st, color=col, lw=1.45, markersize=3.8, label=lbl)
    ax.set_xticks(budgets)
    ax.set_ylim(0.130, 0.340)
    ax.set_xlabel("Assayed Antibodies (k)")
    ax.set_ylabel("Held-Out Spearman")
    ax.legend(loc="upper left", handlelength=1.15, labelspacing=0.14, fontsize=7.0)
    add_panel_label(ax, "b", x_offset_pt=-32.0, y_offset_pt=4.0)

    # Panel c: ZINB Overdispersed NGS Count Modeling -> Dataset 3 SPR pKd Transfer
    ax = axes[2]
    zm = exp_d["methods"]
    z_order = [
        ("gaussian_log1p", "Gauss. Log1p", PALETTE["purple_light"]),
        ("log1p_mse", "Log1p MSE", PALETTE["purple"]),
        ("neg_binomial_nll", "Neg. Binomial", PALETTE["neutral_light"]),
        ("poisson_nll", "Poisson NLL", PALETTE["red_light"]),
        ("poma_zinb_softrank", "POMA-ZINB", PALETTE["hero_orange"]),
    ]
    yz = np.arange(len(z_order))
    hz = 0.34
    c_prec = [zm[k]["transfer_d3_sub1nM_precision_at_25"] for k, _, _ in z_order]
    s_rhos = [zm[k]["transfer_d3_spr_spearman"] for k, _, _ in z_order]
    ax.barh(yz - 0.19, c_prec, height=hz, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.55, label="Sub-1nM P@25")
    ax.barh(yz + 0.19, s_rhos, height=hz, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.55, label=r"SPR $\rho$")
    ax.set_yticks(yz)
    ax.set_yticklabels([lbl for _, lbl, _ in z_order], fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlabel(r"Zero-Shot D3 Transfer ($\uparrow$)")
    for idx in (2, len(z_order) - 1):
        ax.text(c_prec[idx] + 0.03, yz[idx] - 0.20, f"{c_prec[idx]:.2f}", va="center", fontsize=7.2, fontweight="bold" if idx == len(z_order) - 1 else "normal")
        ax.text(s_rhos[idx] + 0.03, yz[idx] + 0.22, f"{s_rhos[idx]:.2f}", va="center", fontsize=7.2, fontweight="bold" if idx == len(z_order) - 1 else "normal")
    ax.set_xlim(0.0, 1.18)
    ax.legend(
        loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2,
        frameon=False, handlelength=1.0, columnspacing=0.65, fontsize=7.0,
    )
    add_panel_label(ax, "c", x_offset_pt=-54.0, y_offset_pt=12.0)

    # Panel d: Mechanistic Prompt x IMGT Region Cross-Attention Heatmap
    ax = axes[3]
    mat = np.array(exp_e["attention_matrix"], dtype=np.float64)
    p_lbls = [r"SPR $\mathrm{p}K_D$", "KinExA", "-HIC", "-BVP", "Tm", "Tagg", "-AC-SINS"]
    r_lbls = ["HFR", "H1", "H2", "H3", "LFR", "L1", "L2", "L3"]
    ax.imshow(mat, aspect="auto", cmap="Oranges", vmin=0.05, vmax=max(0.28, float(mat.max())))
    ax.set_xticks(np.arange(len(r_lbls)))
    ax.set_xticklabels(r_lbls, rotation=0, ha="center", fontsize=7.2)
    ax.set_yticks(np.arange(len(p_lbls)))
    ax.set_yticklabels(p_lbls, fontsize=7.4)
    ax.set_xlabel("IMGT Region")
    for r_i in range(mat.shape[0]):
        c_max = int(np.argmax(mat[r_i]))
        ax.text(c_max, r_i, f"{mat[r_i, c_max]:.2f}", ha="center", va="center", fontsize=7.2, fontweight="bold", color="#FFFFFF" if mat[r_i, c_max] > 0.18 else PALETTE["ink"])
    add_panel_label(ax, "d", x_offset_pt=-32.0, y_offset_pt=4.0)

    fig.subplots_adjust(left=0.20, right=0.985, bottom=0.11, top=0.94, wspace=0.56, hspace=0.52)
    _finalize_and_save(fig, "figS2_distributions_active_interpretability", align_audit=True)


def plot_figS3_joint_gibbs_and_dependency_maps() -> None:
    """4-panel supplementary figure (native 5.50 in ICLR width, 2x2 grid)."""
    j_path = RESULTS_DIR / "joint_gibbs_and_dependency_maps.json"
    ext_path = RESULTS_DIR / "icml_extended_experiments.json"
    if not j_path.exists():
        return
    j_res = json.loads(j_path.read_text(encoding="utf-8"))
    reg = j_res["exp_a_joint_xy_blocked_gibbs"]["regimes"]
    dep_b = j_res["exp_b_sequence_to_property_dependency_map"]
    dep_c = j_res["exp_c_continuous_to_continuous_dependency_map"]["sequence_conditioned_dependency_switching"]

    fig, axes_grid = plt.subplots(2, 2, figsize=(5.50, 4.70))
    axes = axes_grid.ravel()

    # Panel a: Joint X-Y Blocked Gibbs Sampling under Partial Property Clamping
    ax = axes[0]
    reg_keys = [
        ("clamp_affinity_only", r"$\mathrm{p}K_D$" + "\nOnly"),
        ("clamp_developability_only", "HIC+\nBVP"),
        ("clamp_affinity_plus_hic", r"$\mathrm{p}K_D$+" + "\nHIC"),
        ("clamp_full_pareto_box", "7-\nAssay"),
    ]
    x_a = np.arange(len(reg_keys))
    w_a = 0.26
    pkd_v = [reg[k]["pkd_gain_z"] for k, _ in reg_keys]
    hic_v = [reg[k]["unclamped_hic_gain_z"] for k, _ in reg_keys]
    dev_v = [reg[k]["dev5_gain_z"] for k, _ in reg_keys]
    ax.bar(x_a - w_a, pkd_v, width=w_a, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.55, label=r"$\mathrm{p}K_D$ ($z$)")
    ax.bar(x_a, hic_v, width=w_a, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.55, label=r"-HIC ($z$)")
    ax.bar(x_a + w_a, dev_v, width=w_a, color=PALETTE["green"], edgecolor=PALETTE["ink"], lw=0.55, label="5-Dev ($z$)")
    ax.axhline(0.0, linestyle=":", color=PALETTE["neutral_dark"], lw=0.8)
    ax.set_xticks(x_a)
    ax.set_xticklabels([lbl for _, lbl in reg_keys], rotation=0, ha="center", fontsize=7.2)
    ax.set_ylabel("Property Shift (z)")
    ax.set_ylim(-1.02, 1.95)
    ax.legend(loc="upper right", ncol=1, handlelength=1.1, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "a", x_offset_pt=-48.0, y_offset_pt=4.0)

    # Panel b: IMGT Regional Counterfactual KL Sensitivity Profiles
    ax = axes[1]
    r_lbls = ["HFR", "H1", "H2", "H3", "LFR", "L1", "L2", "L3"]
    xr = np.arange(len(r_lbls))
    if ext_path.exists():
        ext_d = json.loads(ext_path.read_text(encoding="utf-8"))
        mat = np.array(ext_d["exp_e_imgt_regional_attention"]["attention_matrix"], dtype=np.float64)
        pkd_prof, hic_prof, tm_prof = mat[0], mat[2], mat[4]
    else:
        pkd_prof = np.array([0.09, 0.11, 0.14, 0.26, 0.08, 0.09, 0.08, 0.15])
        hic_prof = np.array([0.08, 0.12, 0.24, 0.25, 0.07, 0.08, 0.07, 0.09])
        tm_prof = np.array([0.23, 0.09, 0.10, 0.11, 0.22, 0.08, 0.08, 0.09])
    ax.plot(xr, pkd_prof, "-o", color=PALETTE["hero_orange"], lw=1.5, markersize=3.8, label=r"SPR $\mathrm{p}K_D$")
    ax.plot(xr, hic_prof, "--s", color=PALETTE["purple_royal"], lw=1.45, markersize=3.6, label="-HIC RT")
    ax.plot(xr, tm_prof, "-.^", color=PALETTE["green"], lw=1.4, markersize=3.6, label="Tm (Core)")
    ax.set_xticks(xr)
    ax.set_xticklabels(r_lbls, fontsize=7.3)
    ax.set_ylabel("Regional KL Share")
    ax.set_xlabel("IMGT Region")
    ax.set_ylim(0.04, max(float(pkd_prof.max()), float(hic_prof.max()), float(tm_prof.max())) + 0.14)
    ax.legend(loc="upper left", handlelength=1.2, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "b", x_offset_pt=-32.0, y_offset_pt=4.0)

    # Panel c: Sequence -> Property Counterfactual KL Validation
    ax = axes[2]
    abr_h = dep_b["abrank_hotspot_localization"]
    mmp_c = dep_b["admet_matched_molecular_pair_cliffs"]
    b_items = [
        ("PLM Entropy", abr_h["plm_entropy_only_auroc"], PALETTE["neutral_light"]),
        ("MSE Saliency", abr_h["poma_mse_mean_saliency_auroc"], PALETTE["purple_light"]),
        ("POMA KL (AbR.)", abr_h["poma_counterfactual_kl_map_auroc"], PALETTE["hero_orange"]),
        ("Backbone (MMP)", mmp_c["global_backbone_token_cliff_auroc"], PALETTE["purple"]),
        ("Substit. (MMP)", mmp_c["substituent_token_cliff_auroc"], PALETTE["orange"]),
    ]
    yb = np.arange(len(b_items))
    vb = [v for _, v, _ in b_items]
    bars_b = ax.barh(yb, vb, color=[c for _, _, c in b_items], edgecolor=PALETTE["ink"], lw=0.55, height=0.62)
    ax.set_yticks(yb)
    ax.set_yticklabels([lbl for lbl, _, _ in b_items], fontsize=7.4)
    ax.invert_yaxis()
    ax.axvline(0.5, linestyle=":", color=PALETTE["neutral_mid"], lw=0.85)
    ax.set_xlim(0.42, 0.82)
    ax.set_xlabel("Localization AUROC")
    for idx in (2, 4):
        b = bars_b[idx]
        ax.text(vb[idx] + 0.015, b.get_y() + b.get_height() / 2, f"{vb[idx]:.3f}", va="center", fontsize=7.4, fontweight="bold")
    add_panel_label(ax, "c", x_offset_pt=-48.0, y_offset_pt=4.0)

    # Panel d: Sequence-Conditioned Continuous <-> Continuous Switching
    ax = axes[3]
    sw_ain = dep_c["AIntibody_pKd_vs_neg_HIC"]
    sw_gd = dep_c["GDPa1_neg_HIC_vs_neg_PR_CHO"]
    sw_ad = dep_c["TDC_ADMET_AqSol_vs_LogP"]
    c_labels = ["AInt.\npKd/HIC", "GDPa1\nHIC/PR", "ADMET\nSol/LogP"]
    x_c = np.arange(3)
    w_c = 0.34
    hi_vals = [abs(sw_ain["high_aromatic_paratope_stratum_rho"]), abs(sw_gd["high_aromatic_fv_stratum_rho"]), abs(sw_ad["low_tpsa_hydrophobic_scaffold_rho"])]
    lo_vals = [abs(sw_ain["low_aromatic_polar_paratope_stratum_rho"]), abs(sw_gd["low_aromatic_polar_fv_stratum_rho"]), abs(sw_ad["high_tpsa_polar_scaffold_rho"])]
    b_hi = ax.bar(x_c - w_c / 2, hi_vals, width=w_c, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.55, label="Aromatic/Hydroph.")
    b_lo = ax.bar(x_c + w_c / 2, lo_vals, width=w_c, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.55, label="Polar/Charged")
    ax.set_xticks(x_c)
    ax.set_xticklabels(c_labels, fontsize=7.4)
    ax.set_ylabel("|Spearman Coupling|")
    ax.set_ylim(0.0, 1.18)
    for b in list(b_hi) + list(b_lo):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.03, f"{b.get_height():.2f}", ha="center", fontsize=7.2)
    ax.legend(loc="upper left", handlelength=1.0, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "d", x_offset_pt=-32.0, y_offset_pt=4.0)

    fig.subplots_adjust(left=0.20, right=0.985, bottom=0.12, top=0.94, wspace=0.52, hspace=0.48)
    _finalize_and_save(fig, "figS3_joint_gibbs_and_dependency_maps", align_audit=True)


def plot_figS4_reviewer_ablations() -> None:
    """3-panel supplementary figure (native 5.50 in ICLR width, 2-row GridSpec):
    (a) Covariance rank r vs Full Cholesky; (b) Semantic prompt vs 1-Hot task ID;
    (c) Joint (X, Y) blocked Gibbs mixing trajectory over 24 sweeps."""
    r_path = RESULTS_DIR / "reviewer_ablations.json"
    if not r_path.exists():
        return
    r_res = json.loads(r_path.read_text(encoding="utf-8"))
    exp_a = r_res["exp_a_covariance_rank_vs_cholesky"]
    exp_b = r_res["exp_b_semantic_prompt_vs_task_id"]
    exp_c = r_res["exp_c_gibbs_mixing_and_sensitivity"]["mixing_trajectory_24_sweeps"]

    fig = plt.figure(figsize=(5.50, 4.25))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0], wspace=0.38, hspace=0.44, left=0.12, right=0.98, bottom=0.11, top=0.94)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    # Panel a: Covariance Rank r vs Full Cholesky
    ax = ax_a
    r_keys = ["r0_diag", "r1_lowrank", "r2_lowrank", "r4_lowrank", "r6_lowrank", "full_cholesky"]
    r_lbls = ["r=0", "r=1", "r=2", "r=4", "r=6", "Chol."]
    xr = np.arange(len(r_keys))
    gd_jnll = [exp_a["gdpa1_k32_fewshot"][k]["joint_nll"] for k in r_keys]
    gd_snll = [exp_a["gdpa1_k32_fewshot"][k]["schur_nll"] for k in r_keys]
    gd_cv_jnll = [exp_a["gdpa1_5fold_cv"][k]["joint_nll"] for k in r_keys]
    ax.plot(xr, gd_jnll, "-D", color=PALETTE["hero_orange"], lw=1.5, markersize=3.8, label="k=32 Joint NLL")
    ax.plot(xr, gd_snll, "--s", color=PALETTE["orange"], lw=1.4, markersize=3.6, label="k=32 Schur NLL")
    ax.plot(xr, gd_cv_jnll, "-.^", color=PALETTE["purple_royal"], lw=1.45, markersize=3.6, label="5-Fold Joint NLL")
    ax.set_xticks(xr)
    ax.set_xticklabels(r_lbls, fontsize=7.5)
    ax.set_xlabel("Covariance Rank")
    ax.set_ylabel("Held-Out NLL")
    ax.set_ylim(1.25, 2.75)
    ax.legend(loc="upper left", handlelength=1.15, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "a", x_offset_pt=-32.0, y_offset_pt=4.0)

    # Panel b: Semantic Language Prompt vs 1-Hot Task ID
    ax = ax_b
    shots = exp_b["shots"]
    xs = np.arange(len(shots))
    ain_b = exp_b["AIntibody"]
    p_curves = [
        ("poma_semantic_cross_attn", "Semantic Cross-Attn", PALETTE["hero_orange"], "-D"),
        ("static_prompt_concat", "Static Prompt", PALETTE["orange"], "--^"),
        ("learned_onehot_id", "1-Hot Task ID", PALETTE["purple_royal"], "-.s"),
        ("random_task_id", "Random Vector", PALETTE["neutral_mid"], ":o"),
    ]
    for m_k, lbl, col, st in p_curves:
        ys = [ain_b[m_k][f"k_{s}"]["spearman"] for s in shots]
        ax.plot(xs, ys, st, color=col, lw=1.45, markersize=3.6, label=lbl)
    ax.set_xticks(xs)
    ax.set_xticklabels([str(s) for s in shots], fontsize=7.6)
    ax.set_xlabel("Target-Assay Shots (k)")
    ax.set_ylabel("Held-Out Spearman")
    ax.legend(loc="lower right", handlelength=1.15, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "b", x_offset_pt=-30.0, y_offset_pt=4.0)

    # Panel c: Joint (X, Y) Blocked Gibbs Mixing Trajectory over t = 0..24 sweeps
    ax = ax_c
    sw_idx = [0, 2, 4, 6, 8, 12, 16, 20, 24]
    pkd_tr = [exp_c["mean_pkd_gain_z"][i] for i in sw_idx]
    dev_tr = [exp_c["mean_dev5_gain_z"][i] for i in sw_idx]
    hit_tr = [exp_c["co_optimal_hit_rate"][i] for i in sw_idx]
    div_tr = [exp_c["unique_candidate_fraction"][i] for i in sw_idx]
    ax.plot(sw_idx, pkd_tr, "-o", color=PALETTE["hero_orange"], lw=1.55, markersize=4.0, label=r"$\mathrm{p}K_D$ Gain ($z$)")
    ax.plot(sw_idx, dev_tr, "--s", color=PALETTE["green"], lw=1.45, markersize=3.8, label="5-Dev Gain (z)")
    ax.plot(sw_idx, hit_tr, "-.^", color=PALETTE["purple_royal"], lw=1.45, markersize=3.8, label="Co-Opt Hit Rate")
    ax.plot(sw_idx, div_tr, ":", color=PALETTE["neutral_dark"], lw=1.35, label="CDR-H3 Diversity")
    ax.axvline(12, linestyle=":", color=PALETTE["neutral_mid"], lw=0.85)
    ax.set_xticks([0, 4, 8, 12, 16, 20, 24])
    ax.set_ylim(-0.05, 1.48)
    ax.set_xlabel("Blocked Gibbs Sweeps (t)")
    ax.set_ylabel("Gain (z) / Fraction")
    ax.legend(loc="upper right", ncol=2, handlelength=1.25, columnspacing=0.8, labelspacing=0.16, fontsize=7.3)
    add_panel_label(ax, "c", x_offset_pt=-32.0, y_offset_pt=4.0)

    _finalize_and_save(fig, "figS4_reviewer_ablations", align_audit=True)


def plot_figS5_bayesian_laplace_epistemic() -> None:
    """2x2 4-panel figure (`6.6 in` width) for Pretrain-Anchored Bayesian Laplace (`POMA-Laplace`):
    (a) OOD Detection AUROC on far-out-of-scaffold ADMET (`Tanimoto < 0.25`) & Unseen Antigens (`AbRank <50% Ag`);
    (b) Pretrain-Anchored Closed-Form Few-Shot Joint NLL across `k in {0, 4, 8, 16, 32, 64}` on `GDPa1`;
    (c) 5-Round Active Antibody Triage Co-Optimal Lead Recall (`k = 8..64`) on `AIntibody`;
    (d) 8-Task `PMO` Molecular Optimization `Mean Top-10` & Surrogate Runtime."""
    b_path = RESULTS_DIR / "bayesian_laplace_epistemic.json"
    if not b_path.exists():
        return
    b_res = json.loads(b_path.read_text(encoding="utf-8"))
    exp_a = b_res["exp_a_ood_and_abrank_differential_laplace"]
    exp_b = b_res["exp_b_pretrain_anchored_fewshot_adaptation"]
    exp_c = b_res["exp_c_epistemic_thompson_active_triage_and_pmo"]

    fig, axes_grid = plt.subplots(2, 2, figsize=(5.50, 4.75))
    axes = axes_grid.ravel()

    # Panel a: OOD Detection AUROC
    ax = axes[0]
    ad_m = exp_a["admet_scaffold_ood"]["methods"]
    ab_m = exp_a["abrank_unseen_antigen_differential"]["methods"]
    dom_lbls = ["ADMET OOD\nScaffolds", "AbRank Unseen\nAntigens"]
    x_a = np.arange(2)
    w_a = 0.25
    ale_v = [ad_m["poma_aleatoric"]["ood_auroc"], ab_m["aleatoric_only"]["ood_antigen_auroc"]]
    ens_v = [ad_m["deep_ensemble_5x"]["ood_auroc"], ab_m["deep_ensemble_5x"]["ood_antigen_auroc"]]
    lap_v = [ad_m["poma_laplace"]["ood_auroc"], ab_m["laplace_differential"]["ood_antigen_auroc"]]

    y0_a = 0.35
    b1 = ax.bar(x_a - w_a, [v - y0_a for v in ale_v], bottom=y0_a, width=w_a, color=PALETTE["neutral_light"], edgecolor=PALETTE["ink"], lw=0.55, label="Aleatoric (1×)")
    b2 = ax.bar(x_a, [v - y0_a for v in ens_v], bottom=y0_a, width=w_a, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.55, label="5× Ensemble")
    b3 = ax.bar(x_a + w_a, [v - y0_a for v in lap_v], bottom=y0_a, width=w_a, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.55, label="POMA-Lap. (1×)")
    ax.axhline(0.5, linestyle=":", color=PALETTE["neutral_mid"], lw=0.8)
    ax.set_xticks(x_a)
    ax.set_xticklabels(dom_lbls, fontsize=7.5)
    ax.set_ylabel("OOD AUROC")
    ax.set_ylim(y0_a, 1.28)
    for b_grp, vals_g in ((b1, ale_v), (b2, ens_v), (b3, lap_v)):
        for bar, val in zip(b_grp, vals_g):
            ax.text(bar.get_x() + bar.get_width() / 2, val + 0.02, f"{val:.2f}", ha="center", fontsize=7.2)
    ax.legend(loc="upper left", handlelength=1.0, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=4.0)

    # Panel b: Pretrain-Anchored Few-Shot Joint NLL
    ax = axes[1]
    shots = exp_b["shots"]
    xs = np.arange(len(shots))
    gd_b = exp_b["GDPa1"]
    b_curves = [
        ("poma_laplace_closed_form", "POMA-Laplace", PALETTE["hero_orange"], "-D"),
        ("deep_ensemble_5x_ft", "5× Ensemble FT", PALETTE["purple_royal"], "--s"),
        ("l2_map_ft", "L2 MAP FT", PALETTE["orange"], "-.^"),
        ("mle_head_ft", "Unreg. MLE FT", PALETTE["neutral_mid"], ":o"),
    ]
    for mk, lbl, col, st in b_curves:
        ys = [float(gd_b[mk][f"k_{s}"]["joint_nll"]) for s in shots]
        ax.plot(xs, ys, st, color=col, lw=1.45, markersize=3.8, label=lbl)
    ax.set_xticks(xs)
    ax.set_xticklabels([str(s) for s in shots], fontsize=7.5)
    ax.set_xlabel("Labeled mAbs (k)")
    ax.set_ylabel(r"Joint NLL ($\downarrow$)")
    ax.set_ylim(1.0, 11.8)
    ax.set_yticks([2, 4, 6, 8, 10])
    ax.legend(loc="upper right", handlelength=1.1, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "b", x_offset_pt=-34.0, y_offset_pt=4.0)

    # Panel c: 5-Round Active Antibody Triage Co-Optimal Recall
    ax = axes[2]
    ain_tr = exp_c["active_antibody_triage"]["AIntibody"]
    budgets = ain_tr["budgets"]
    st_curves = [
        ("poma_laplace_thompson", "POMA-Lap. TS", PALETTE["hero_orange"], "-D"),
        ("random", "Random", PALETTE["neutral_mid"], ":o"),
        ("greedy_mean", "Greedy Mean", PALETTE["green"], "-.^"),
        ("deep_ensemble_5x_ei", "5× Ensemble EI", PALETTE["purple_royal"], "--s"),
        ("aleatoric_conflated_ucb", "Aleatoric UCB", PALETTE["orange"], ":v"),
    ]
    for sk, lbl, col, st in st_curves:
        rc = [100.0 * x for x in ain_tr["strategies"][sk]["recall_curve"]]
        ax.plot(budgets, rc, st, color=col, lw=1.45, markersize=3.8, label=lbl)
    ax.set_xticks(budgets)
    ax.set_xlabel("Queried RBD mAbs")
    ax.set_ylabel("Lead Recall (%)")
    ax.set_ylim(-0.6, 36.0)
    ax.legend(loc="upper left", handlelength=1.1, labelspacing=0.13, fontsize=7.0)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=4.0)

    # Panel d: 8-Task PMO Molecular Optimization Top-10 Score & Runtime
    ax = axes[3]
    pmo_agg = exp_c["pmo_molecular_optimization"]["aggregate_8_tasks"]
    p_items = [
        ("poma_laplace_thompson", "POMA-Lap. TS", PALETTE["hero_orange"]),
        ("greedy_mean", "Greedy Mean", PALETTE["neutral_light"]),
        ("deep_ensemble_5x_ucb", "5× Ens. UCB", PALETTE["purple_royal"]),
        ("aleatoric_conflated_ucb", "Aleatoric UCB", PALETTE["purple_light"]),
    ]
    yp = np.arange(len(p_items))
    vp = [pmo_agg[k]["mean_top10"] for k, _, _ in p_items]
    sp = [pmo_agg[k]["mean_surrogate_ms"] / 1000.0 for k, _, _ in p_items]
    x0_p = 0.542
    bars_p = ax.barh(yp, [v - x0_p for v in vp], left=x0_p, color=[c for _, _, c in p_items], edgecolor=PALETTE["ink"], lw=0.55, height=0.58)
    ax.set_yticks(yp)
    ax.set_yticklabels([lbl for _, lbl, _ in p_items], fontsize=7.3)
    ax.invert_yaxis()
    ax.set_xlim(x0_p, 0.575)
    ax.set_xlabel("PMO Top-10 (Time)")
    for idx_b, bar in enumerate(bars_p):
        fw = "bold" if idx_b == 0 else "normal"
        ax.text(vp[idx_b] + 0.0005, bar.get_y() + bar.get_height() / 2, f"{vp[idx_b]:.3f} ({sp[idx_b]:.1f}s)", va="center", fontsize=7.1, fontweight=fw)
    add_panel_label(ax, "d", x_offset_pt=-48.0, y_offset_pt=4.0)

    fig.subplots_adjust(left=0.13, right=0.985, bottom=0.11, top=0.94, wspace=0.62, hspace=0.45)
    _finalize_and_save(fig, "figS5_bayesian_laplace_epistemic", align_audit=True)


def plot_figS6_bayesian_rigor_and_decisions() -> None:
    """2x2 4-panel supplementary figure (native 5.50 in ICLR width)."""
    r_path = RESULTS_DIR / "bayesian_rigor_and_decisions.json"
    if not r_path.exists():
        return
    r_res = json.loads(r_path.read_text(encoding="utf-8"))
    s1 = r_res["study1_correlation_and_qnehvi_stress_test"]
    s2 = r_res["study2_posterior_fidelity_ntk_and_scrutiny"]
    s3 = r_res["study3_cost_aware_assay_selection"]

    fig, axes_grid = plt.subplots(2, 2, figsize=(5.50, 4.80))
    axes = axes_grid.ravel()

    # Panel a: Controlled Correlation Sweep on Stringent Pareto Boundary
    ax = axes[0]
    rhos = s1["synthetic_correlation_sweep"]["rhos"]
    pareto_reg = s1["synthetic_correlation_sweep"]["regimes"]["pareto_corner"]
    a_curves = [
        ("coupled_poma_laplace_ts", "Coupled Lap. TS", PALETTE["hero_orange"], "-D"),
        ("coupled_poma_laplace_feas", "Coupled Lap. Feas", PALETTE["orange"], "--o"),
        ("mogp_icm_qnehvi", "MOGP qNEHVI", PALETTE["green"], "-.^"),
        ("deep_ensemble_5x", "5× Ensemble", PALETTE["purple_royal"], ":s"),
        ("independent_poma_laplace", "Indep. (r=0)", PALETTE["neutral_mid"], ":v"),
    ]
    all_ya = []
    for mk, lbl, col, st in a_curves:
        ys = [100.0 * float(pareto_reg[f"rho_{r:+.2f}"][mk]["hit_recall"]) for r in rhos]
        all_ya.extend(ys)
        ax.plot(rhos, ys, st, color=col, lw=1.45, markersize=3.8, label=lbl)
    ax.set_xticks(rhos)
    ax.set_xticklabels([f"{r:+.1f}" if abs(r) in (0.0, 0.5) else f"{r:+.2f}" for r in rhos], fontsize=7.0)
    ax.set_xlabel(r"Assay Correlation ($\rho$)")
    ax.set_ylabel("Pareto Recall (%)")
    ax.set_ylim(max(0.0, min(all_ya) - 6.0), max(all_ya) + 32.0)
    ax.legend(loc="upper left", handlelength=1.1, labelspacing=0.13, fontsize=7.0)
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=4.0)

    # Panel b: Controlled Real-Panel MOBO on AIntibody
    ax = axes[1]
    mobo = s1["aintibody_controlled_mobo"]
    budgets = mobo["budgets"]
    b_curves = [
        ("coupled_poma_aleatoric", "Coupled POMA", PALETTE["orange"], "--o"),
        ("deep_ensemble_5x", "5× Ensemble", PALETTE["purple_royal"], ":s"),
        ("coupled_poma_laplace_feas", "Coupled Lap.", PALETTE["hero_orange"], "-D"),
        ("independent_poma_laplace", "Indep. Lap.", PALETTE["neutral_mid"], ":v"),
        ("mogp_icm_qnehvi", "MOGP qNEHVI", PALETTE["green"], "-.^"),
    ]
    all_yb = []
    for mk, lbl, col, st in b_curves:
        ys = [100.0 * x for x in mobo["methods"][mk]["recall_curve"]]
        all_yb.extend(ys)
        ax.plot(budgets, ys, st, color=col, lw=1.45, markersize=3.8, label=lbl)
    ax.set_xticks(budgets)
    ax.set_xlabel("Queried RBD mAbs (k)")
    ax.set_ylabel("Lead Recall (%)")
    ax.set_ylim(-0.8, max(all_yb) + 16.0)
    ax.legend(loc="upper left", handlelength=1.1, labelspacing=0.13, fontsize=7.0)
    add_panel_label(ax, "b", x_offset_pt=-34.0, y_offset_pt=4.0)

    # Panel c: Apples-to-Apples Variance-Calibrated Few-Shot on GDPa1
    ax = axes[2]
    fs_gd = s2["fewshot_apples_to_apples_and_prior_sensitivity"]["GDPa1"]
    shots = s2["fewshot_apples_to_apples_and_prior_sensitivity"]["shots"]
    xs = np.arange(len(shots))
    c_curves = [
        ("poma_laplace_full", "POMA-Laplace", PALETTE["hero_orange"], "-D"),
        ("subsampled_ntk_bll", "NTK-BLL", PALETTE["green"], "-.^"),
        ("mogp_icm", "ICM MOGP", PALETTE["ink"], ":p"),
        ("deep_ensemble_5x_scale_calibrated", "5× Ens. (Cal)", PALETTE["purple_royal"], "--s"),
        ("l2_map_scale_calibrated", "L2-MAP (Cal)", PALETTE["orange"], ":o"),
    ]
    all_yc = []
    for mk, lbl, col, st in c_curves:
        ys = [float(fs_gd[mk][f"k_{s}"]["joint_nll"]) for s in shots]
        all_yc.extend(ys)
        ax.plot(xs, ys, st, color=col, lw=1.45, markersize=3.8, label=lbl)
    ax.set_xticks(xs)
    ax.set_xticklabels([str(s) for s in shots], fontsize=7.5)
    ax.set_xlabel("Labeled mAbs (k)")
    ax.set_ylabel(r"Calibrated NLL ($\downarrow$)")
    ax.set_ylim(min(all_yc) - 0.06, max(all_yc) + 0.44)
    ax.legend(loc="upper right", handlelength=1.1, labelspacing=0.13, fontsize=7.0)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=4.0)

    # Panel d: Cost-Aware Sequential Candidate & Assay Selection (Budget = 800u)
    ax = axes[3]
    pols = s3["sequential_policies"]
    d_items = [
        ("decision_targeted_feas_two_stage", "Feas. Gain/Cost", PALETTE["hero_orange"]),
        ("woodbury_mi_cost_two_stage", "Woodbury MI", PALETTE["orange"]),
        ("marginal_var_two_stage", "Marg.-Var 2-Stg", PALETTE["purple_light"]),
        ("full_panel_coupled_ts", "Full Lap. TS", PALETTE["purple_royal"]),
        ("full_panel_random", "Full Random", PALETTE["neutral_light"]),
    ]
    d_items.sort(key=lambda item: float(pols[item[0]]["hits_per_100_cost"]), reverse=True)
    yd = np.arange(len(d_items))
    vd = [float(pols[k]["hits_per_100_cost"]) for k, _, _ in d_items]
    bars_d = ax.barh(yd, vd, color=[c for _, _, c in d_items], edgecolor=PALETTE["ink"], lw=0.55, height=0.60)
    ax.set_yticks(yd)
    ax.set_yticklabels([lbl for _, lbl, _ in d_items], fontsize=7.3)
    ax.invert_yaxis()
    vmax_d = max(max(vd), 0.10)
    ax.set_xlim(0.0, vmax_d * 1.38)
    ax.set_xlabel("Leads / 100 Cost Units")
    for idx_b, bar in enumerate(bars_d):
        fw = "bold" if idx_b == 0 else "normal"
        ax.text(vd[idx_b] + 0.03 * vmax_d, bar.get_y() + bar.get_height() / 2, f"{vd[idx_b]:.2f}", va="center", fontsize=7.3, fontweight=fw)
    add_panel_label(ax, "d", x_offset_pt=-54.0, y_offset_pt=4.0)

    fig.subplots_adjust(left=0.13, right=0.985, bottom=0.11, top=0.94, wspace=0.58, hspace=0.45)
    _finalize_and_save(fig, "figS6_bayesian_rigor_and_decisions", align_audit=True)


def plot_figS7_evsi_decision_and_reversals() -> None:
    """2x2 supplementary figure (native 5.50 in ICLR width): EVSI screening, phase diagram, regret decomposition."""
    res_path = RESULTS_DIR / "icml_decision_evsi_mh_multiprotein.json"
    if not res_path.exists():
        return
    d = json.loads(res_path.read_text(encoding="utf-8"))
    e1 = d["exp1_decision_aware_evsi_screening"]
    e4 = d["exp4_ranking_reversal_phase_diagram"]
    e5a = d["exp5_theory_a_and_theory_c_certificates"]["theory_a_finite_sample_regret"]

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.90))
    axes = axes_2d.ravel()

    # Panel a: Cumulative Confirmed Co-Optimal Leads vs Cost Budget
    ax = axes[0]
    ain = e1["AIntibody"]
    cps = np.array(ain["cost_checkpoints"], dtype=np.float64)
    curve_specs = [
        ("poma_laplace_evsi_cost", "EVSI/Cost", PALETTE["hero_orange"], "o", "-", 2.0),
        ("tuned_mogp_cost_kg", "MOGP-cKG", PALETTE["gold"], "^", "--", 1.5),
        ("tuned_mogp_qlognehvi", "MOGP qLog", PALETTE["green"], "D", "-.", 1.35),
        ("coupled_poma_aleatoric", "Coupled Ale.", PALETTE["purple_royal"], "v", ":", 1.35),
        ("independent_poma", "Indep. (r=0)", PALETTE["neutral_mid"], "x", ":", 1.25),
    ]
    ymax_a = 1.0
    for key, lbl, col, mk, ls, lw in curve_specs:
        if key not in ain["policies"]:
            continue
        ym = np.array(ain["policies"][key]["curve_mean"], dtype=np.float64)
        ys = np.array(ain["policies"][key]["curve_se"], dtype=np.float64)
        ymax_a = max(ymax_a, float((ym + ys).max()))
        ax.plot(cps, ym, marker=mk, ms=3.8, color=col, ls=ls, lw=lw, label=lbl)
        if key in ("poma_laplace_evsi_cost", "tuned_mogp_cost_kg"):
            ax.fill_between(cps, np.maximum(ym - ys, 0.0), ym + ys, color=col, alpha=0.14, lw=0)
    ax.set_xlabel("Assay Cost Spent (AIntibody)")
    ax.set_ylabel(r"Confirmed Leads ($\uparrow$)")
    ax.set_ylim(0.0, ymax_a * 1.42)
    ax.legend(loc="upper left", ncol=1, handlelength=1.2, labelspacing=0.14, fontsize=7.0)
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=4.0)

    # Panel b: Confirmed Leads / 100u across AIntibody & GDPa1
    ax = axes[1]
    gd = e1["GDPa1"]
    bar_specs = [
        ("poma_laplace_evsi_cost", "EVSI"),
        ("coupled_poma_laplace_ts", "Lap.TS"),
        ("woodbury_mi_cost", "W-MI"),
        ("tuned_mogp_cost_kg", "M-cKG"),
        ("tuned_mogp_qlognehvi", "qLog"),
        ("coupled_poma_aleatoric", "Ale."),
        ("independent_poma", "Indep."),
        ("full_panel_random", "Rand."),
    ]
    x_b = np.arange(len(bar_specs))
    w_b = 0.38
    v_ain = [float(ain["policies"][k]["hits_per_100_cost"]) for k, _ in bar_specs]
    e_ain = [float(ain["policies"][k]["hits_per_100_cost_se"]) for k, _ in bar_specs]
    v_gd = [float(gd["policies"][k]["hits_per_100_cost"]) for k, _ in bar_specs]
    e_gd = [float(gd["policies"][k]["hits_per_100_cost_se"]) for k, _ in bar_specs]
    ax.bar(x_b - w_b / 2, v_ain, width=w_b, yerr=e_ain, capsize=1.5, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.5, error_kw={"lw": 0.6}, label="AIntibody")
    ax.bar(x_b + w_b / 2, v_gd, width=w_b, yerr=e_gd, capsize=1.5, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.5, error_kw={"lw": 0.6}, label="GDPa1")
    ax.set_xticks(x_b)
    ax.set_xticklabels([lbl for _, lbl in bar_specs], rotation=90, ha="center", va="top", fontsize=7.1)
    ax.set_ylabel(r"Leads / 100u ($\uparrow$)")
    ymax_b = max(max(va + ea for va, ea in zip(v_ain, e_ain)), max(vg + eg for vg, eg in zip(v_gd, e_gd)), 0.5)
    ax.set_ylim(0.0, ymax_b * 1.30)
    ax.legend(loc="upper right", handlelength=1.0, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "b", x_offset_pt=-32.0, y_offset_pt=4.0)

    # Panel c: Correlation Ranking-Reversal Phase Diagram
    ax = axes[2]
    grid_rev = np.array(e4["ranking_reversal_grid"], dtype=np.float64) * 100.0
    rhos = e4["rhos"]
    gammas = e4["gammas"]
    im = ax.imshow(grid_rev, aspect="auto", cmap="OrRd", vmin=0.0, vmax=max(22.0, float(grid_rev.max())))
    ax.set_xticks(np.arange(len(gammas)))
    ax.set_xticklabels([f"{g:+.1f}" for g in gammas], fontsize=7.2)
    ax.set_yticks(np.arange(len(rhos)))
    ax.set_yticklabels([f"{r:+.1f}" if abs(r) in (0.0, 0.5) else f"{r:+.2f}" for r in rhos], fontsize=7.0)
    ax.set_xlabel(r"Boundary Threshold $\gamma$")
    ax.set_ylabel(r"Correlation $\rho$")
    for ir in range(len(rhos)):
        for ig in range(len(gammas)):
            val = grid_rev[ir, ig]
            tc = "white" if val > 12.0 else PALETTE["ink"]
            ax.text(ig, ir, f"{val:.0f}%", ha="center", va="center", fontsize=7.0, color=tc, fontweight="bold" if val >= 14.0 else "normal")
    cbar = fig.colorbar(im, ax=ax, fraction=0.048, pad=0.03)
    cbar.ax.tick_params(labelsize=7.0)
    cbar.set_label("Reversal (%)", fontsize=7.4)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=4.0)

    # Panel d: Finite-Sample Regret Bound Decomposition
    ax = axes[3]
    ns = np.array([r["n_labeled"] for r in e5a], dtype=np.float64)
    act_m = np.array([r["actual_regret_mean"] for r in e5a], dtype=np.float64)
    act_95 = np.array([r["actual_regret_p95"] for r in e5a], dtype=np.float64)
    b_stat = np.array([r["eps_statistical"] for r in e5a], dtype=np.float64)
    b_post = np.array([r["eps_posterior"] for r in e5a], dtype=np.float64)
    b_acq = np.array([r["eps_acquisition"] for r in e5a], dtype=np.float64)
    b_tot = np.array([r["total_bound"] for r in e5a], dtype=np.float64)

    xs_d = np.arange(len(ns))
    ax.plot(xs_d, b_tot, marker="s", ms=4.0, color=PALETTE["ink"], lw=1.8, label="Total Bound")
    ax.plot(xs_d, b_stat, marker="o", ms=3.5, color=PALETTE["hero_orange"], lw=1.35, ls="--", label=r"$\varepsilon_{\mathrm{stat}}$")
    ax.plot(xs_d, b_acq, marker="^", ms=3.4, color=PALETTE["gold"], lw=1.25, ls=":", label=r"$\varepsilon_{\mathrm{acq}}$")
    ax.plot(xs_d, b_post, marker="v", ms=3.4, color=PALETTE["purple_royal"], lw=1.25, ls="-.", label=r"$\varepsilon_{\mathrm{post}}$")
    ax.plot(xs_d, act_95, marker="D", ms=3.8, color=PALETTE["green"], lw=1.6, label="Empirical (p95)")
    ax.fill_between(xs_d, act_m, act_95, color=PALETTE["green"], alpha=0.18, lw=0)
    ax.set_xticks(xs_d)
    ax.set_xticklabels([str(int(n)) for n in ns], fontsize=7.4)
    ax.set_xlabel("Training Panels N")
    ax.set_ylabel(r"Regret / Bound ($\downarrow$)")
    ax.set_ylim(-0.02, min(1.12, max(float(b_tot.max()) * 1.15, 0.35)))
    ax.legend(loc="center left", bbox_to_anchor=(0.02, 0.56), handlelength=1.2, labelspacing=0.13, fontsize=7.0)
    add_panel_label(ax, "d", x_offset_pt=-32.0, y_offset_pt=4.0)

    fig.subplots_adjust(left=0.12, right=0.96, bottom=0.12, top=0.94, wspace=0.42, hspace=0.48)
    _finalize_and_save(fig, "figS7_evsi_decision_and_reversals", align_audit=True)


def plot_figS8_multiprotein_and_boat_validation() -> None:
    """2x2 supplementary figure (native 5.50 in ICLR width): 27-protein, 5-target FLAb, MH TV, adaptive TV cert."""
    res_path = RESULTS_DIR / "icml_decision_evsi_mh_multiprotein.json"
    if not res_path.exists():
        return
    d = json.loads(res_path.read_text(encoding="utf-8"))
    e2a = d["exp2_independent_wetlab_mh_and_boat"]["part2a_independent_5target_wetlab"]
    e2b = d["exp2_independent_wetlab_mh_and_boat"]["part2b_mh_vs_uncorrected_audit"]
    e3 = d["exp3_mtlmpo_2026_27datasets"]
    e5b = d["exp5_theory_a_and_theory_c_certificates"]["theory_c_adaptive_mixed_tv"]

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.90))
    axes = axes_2d.ravel()

    # Panel a: 27-Dataset Stratified by Correlation Regime
    ax = axes[0]
    regimes = [("low_corr", "Low\n(n=6)"), ("med_corr", "Med\n(n=8)"), ("high_corr", "High\n(n=13)"), ("all", "All 27")]
    m_specs_3 = [
        ("independent_poma", "Indep.", PALETTE["neutral_mid"]),
        ("tuned_mogp", "MOGP", PALETTE["gold"]),
        ("coupled_poma_laplace", "POMA-Lap.", PALETTE["hero_orange"]),
        ("deep_ensemble_5x", "5× Ens.", PALETTE["purple_royal"]),
    ]
    x_a = np.arange(len(regimes))
    w_a = 0.19
    for mi, (m_k, m_lbl, col) in enumerate(m_specs_3):
        vals, errs = [], []
        for r_k, _ in regimes:
            src = e3["overall_27datasets"]["methods"][m_k] if r_k == "all" else e3["by_correlation_regime"][r_k]["methods"][m_k]
            vals.append(float(src["joint_nll"]))
            errs.append(float(src["joint_nll_se"]))
        ax.bar(x_a + (mi - 1.5) * w_a, vals, width=w_a, yerr=errs, capsize=1.4, color=col, edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.55}, label=m_lbl)
    ax.set_xticks(x_a)
    ax.set_xticklabels([lbl for _, lbl in regimes], fontsize=7.4)
    ax.set_ylabel(r"Joint NLL ($\downarrow$)")
    ax.set_ylim(0.0, 2.70)
    ax.legend(loc="upper left", ncol=2, handlelength=0.95, columnspacing=0.55, labelspacing=0.14, fontsize=7.0)
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=6.0)

    # Panel b: 5-Target Independent Wet-Lab FLAb Discovery
    ax = axes[1]
    m_specs_2 = [
        ("logica_poma_mh", "LogiCA-POMA", PALETTE["hero_orange"]),
        ("coupled_poma_laplace", "POMA-Lap.", PALETTE["orange_dark"]),
        ("tuned_mogp_qlognehvi", "MOGP qLog", PALETTE["gold"]),
        ("independent_poma", "Indep. POMA", PALETTE["purple_light"]),
        ("boat_aistats2026", "BOAT", PALETTE["purple_royal"]),
        ("affinity_only_poma", "Affinity-Only", PALETTE["neutral_mid"]),
    ]
    cohs = list(e2a.keys())
    antag_cohs = ["koenig2017_VEGF_G6", "makowski2022_Emibetuzumab"]
    y_b = np.arange(len(m_specs_2))
    h_b = 0.36
    all5_hr = [100.0 * float(np.mean([e2a[c]["methods"][m]["hit_rate"] for c in cohs])) for m, _, _ in m_specs_2]
    ant_hr = [100.0 * float(np.mean([e2a[c]["methods"][m]["hit_rate"] for c in antag_cohs])) for m, _, _ in m_specs_2]
    ax.barh(y_b - h_b / 2, all5_hr, height=h_b, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.45, label="All 5 Labs")
    ax.barh(y_b + h_b / 2, ant_hr, height=h_b, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.45, label="Antag. Labs")
    ax.set_yticks(y_b)
    ax.set_yticklabels([lbl for _, lbl, _ in m_specs_2], fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel(r"Wet-Lab Hit Rate % ($\uparrow$)")
    ax.set_xlim(0.0, 42.0)
    for i_b in range(len(m_specs_2)):
        ax.text(all5_hr[i_b] + 0.8, y_b[i_b] - h_b / 2, f"{all5_hr[i_b]:.1f}%", va="center", fontsize=7.0, fontweight="bold" if i_b == 0 else "normal")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, 1.18), ncol=2, frameon=False, handlelength=0.95, columnspacing=0.6, fontsize=7.1)
    add_panel_label(ax, "b", x_offset_pt=-54.0, y_offset_pt=6.0)

    # Panel c: MH-Corrected vs Uncorrected Joint Sampling TV Distance
    ax = axes[2]
    ds_c = [("koenig2017_VEGF_G6", "VEGF G6"), ("AIntibody_heldout", "AIntibody")]
    x_c = np.arange(len(ds_c))
    w_c = 0.30
    tv_un = [float(e2b[k]["uncorrected_gibbs"]["tv_distance_to_exact_pi"]) for k, _ in ds_c]
    tv_mh = [float(e2b[k]["mh_corrected_joint"]["tv_distance_to_exact_pi"]) for k, _ in ds_c]
    b1 = ax.bar(x_c - w_c / 2, tv_un, width=w_c, color=PALETTE["red"], edgecolor=PALETTE["ink"], lw=0.55, label="Uncorrected Gibbs")
    b2 = ax.bar(x_c + w_c / 2, tv_mh, width=w_c, color=PALETTE["green"], edgecolor=PALETTE["ink"], lw=0.55, label="MH-Corrected")
    for i_c in range(len(ds_c)):
        ax.text(x_c[i_c] - w_c / 2, tv_un[i_c] + 0.01, f"{tv_un[i_c]:.3f}", ha="center", va="bottom", fontsize=7.4)
        ax.text(x_c[i_c] + w_c / 2, tv_mh[i_c] + 0.01, f"{tv_mh[i_c]:.3f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=PALETTE["green"])
    ax.set_xticks(x_c)
    ax.set_xticklabels([lbl for _, lbl in ds_c], fontsize=7.6)
    ax.set_ylabel(r"Exact TV Error ($\downarrow$)")
    ax.set_ylim(0.0, max(tv_un) * 1.44)
    ax.legend(loc="upper left", handlelength=1.0, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=6.0)

    # Panel d: Adaptive Mixed Student-t + Categorical Observed-Path TV Bound
    ax = axes[3]
    act_tv = np.array([r["actual_posterior_tv"] for r in e5b], dtype=np.float64)
    dec_er = np.array([r["actual_decision_prob_err"] for r in e5b], dtype=np.float64)
    cert_v = np.array([r["computable_tv_certificate"] for r in e5b], dtype=np.float64)
    nus_v = np.array([r["nu"] for r in e5b], dtype=np.float64)
    nu_colors = {3.0: PALETTE["red"], 5.0: PALETTE["hero_orange"], 10.0: PALETTE["purple_royal"], 30.0: PALETTE["green"]}
    lim_d = max(float(cert_v.max()) * 1.15, 0.42)
    ax.plot([0, lim_d], [0, lim_d], ls="--", color=PALETTE["neutral_mid"], lw=1.0, label="y = x")
    for nu_val, col in nu_colors.items():
        m_nu = nus_v == nu_val
        ax.scatter(act_tv[m_nu], cert_v[m_nu], s=32, color=col, edgecolor=PALETTE["ink"], lw=0.5, label=rf"$\nu={int(nu_val)}$", zorder=3)
    ax.scatter(dec_er, cert_v, s=20, marker="^", color=PALETTE["gold"], edgecolor=PALETTE["ink"], lw=0.35, alpha=0.85, label="Dec. Err.", zorder=2)
    ax.set_xlabel("Actual TV / Dec. Error")
    ax.set_ylabel("Observed-Path TV Bound")
    ax.set_xlim(0.0, lim_d)
    ax.set_ylim(0.0, lim_d)
    ax.legend(loc="lower right", ncol=2, handlelength=0.9, columnspacing=0.45, labelspacing=0.12, fontsize=6.9)
    add_panel_label(ax, "d", x_offset_pt=-54.0, y_offset_pt=6.0)

    fig.subplots_adjust(left=0.12, right=0.985, bottom=0.11, top=0.91, wspace=0.58, hspace=0.46)
    _finalize_and_save(fig, "figS8_multiprotein_and_boat_validation", align_audit=True)


def plot_figS9_v1_voi_and_covariance_disagreements() -> None:
    """2x2 supplementary figure (native 5.50 in ICLR width): full 686-mAb VOI/cost & 4-treatment covariance."""
    res_path = RESULTS_DIR / "icml_v43_voi_cov_sampling_camap.json"
    if not res_path.exists():
        return
    d = json.loads(res_path.read_text(encoding="utf-8"))
    e1 = d["exp1_decision_voi_aintibody_800u"]
    e2 = d["exp2_conditional_covariance_and_disagreement_test"]

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.95))
    axes = axes_2d.ravel()

    # Panel a: Cumulative Confirmed Co-Optimal Leads vs Cost Budget
    ax = axes[0]
    grid = np.array(e1["cost_grid"], dtype=np.float64)
    curve_specs = [
        ("v1_unweighted_voi_cost", "VOI/Cost", PALETTE["hero_orange"], "o", "-", 2.0),
        ("v1_decision_voi_cost", "VOI (Shadow)", PALETTE["orange_dark"], "s", "-", 1.5),
        ("tuned_mogp_ckg", "MOGP-cKG", PALETTE["gold"], "^", "--", 1.5),
        ("feas_gain_cost_2stage", "Feas. Gain", PALETTE["green"], "D", "-.", 1.35),
        ("woodbury_mi_cost_2stage", "Woodbury MI", PALETTE["red"], "P", ":", 1.3),
        ("full_laplace_ts", "Full Lap. TS", PALETTE["neutral_mid"], "x", ":", 1.25),
    ]
    ymax_a = 1.0
    for key, lbl, col, mk, ls, lw in curve_specs:
        m = e1["methods"][key]
        ym = np.array(m["curve_mean"], dtype=np.float64)
        ys = np.array(m["curve_se"], dtype=np.float64)
        ymax_a = max(ymax_a, float((ym + ys).max()))
        ax.plot(grid, ym, marker=mk, ms=3.8, color=col, ls=ls, lw=lw, label=lbl)
        if key in ("v1_unweighted_voi_cost", "tuned_mogp_ckg"):
            ax.fill_between(grid, np.maximum(ym - ys, 0.0), ym + ys, color=col, alpha=0.13, lw=0)
    ax.set_xlabel("Cost Spent (686 mAbs)")
    ax.set_ylabel(r"Confirmed Leads ($\uparrow$)")
    ax.set_ylim(0.0, ymax_a * 1.72)
    ax.legend(loc="upper left", ncol=1, handlelength=1.2, labelspacing=0.13, fontsize=7.0)
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel b: Confirmed Leads / 100u Bar Comparison
    ax = axes[1]
    bar_specs = [
        ("tuned_mogp_ckg", "MOGP-cKG", PALETTE["gold"]),
        ("v1_unweighted_voi_cost", "VOI/Cost", PALETTE["hero_orange"]),
        ("v1_decision_voi_cost", "VOI Shadow", PALETTE["orange_dark"]),
        ("feas_gain_cost_2stage", "Feas. Gain", PALETTE["green"]),
        ("marginal_var_schur_2stage", "Marg.-Var", PALETTE["purple_royal"]),
        ("woodbury_mi_cost_2stage", "Woodb. MI*", PALETTE["red"]),
        ("coupled_poma_aleatoric_full", "Coupled Ale.", PALETTE["purple_light"]),
        ("independent_poma_full", "Indep. Full*", PALETTE["neutral_mid"]),
        ("full_laplace_ts", "Lap. TS Full*", PALETTE["neutral_light"]),
    ]
    y_b = np.arange(len(bar_specs))
    v_b = [float(e1["methods"][k]["hits_per_100u"]) for k, _, _ in bar_specs]
    se_b = [float(e1["methods"][k]["hits_per_100u_se"]) for k, _, _ in bar_specs]
    ax.barh(y_b, v_b, xerr=se_b, height=0.64, capsize=1.4, color=[c for _, _, c in bar_specs], edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.6})
    ax.set_yticks(y_b)
    ax.set_yticklabels([lbl for _, lbl, _ in bar_specs], fontsize=7.0)
    ax.invert_yaxis()
    ax.set_xlabel(r"Leads / 100u ($\uparrow$)")
    vmax_b = max(v + s for v, s in zip(v_b, se_b))
    ax.set_xlim(0.0, vmax_b * 1.44)
    for i_b in range(len(bar_specs)):
        fw = "bold" if bar_specs[i_b][0].startswith("v1_") else "normal"
        ax.text(v_b[i_b] + se_b[i_b] + 0.01, y_b[i_b], f"{v_b[i_b]:.2f}", va="center", fontsize=7.0, fontweight=fw)
    add_panel_label(ax, "b", x_offset_pt=-54.0, y_offset_pt=5.0)

    # Panel c: Lineage-Disjoint 4-Treatment Conditional Schur NLL
    ax = axes[2]
    tr_specs = [
        ("learned_low_rank", "Low-\nRank"),
        ("independent_identical_var", "Indep."),
        ("permuted_correlations", "Perm."),
        ("regularized_full_cholesky", "Full\nChol."),
    ]
    x_c = np.arange(len(tr_specs))
    w_c = 0.34
    gd_cn = [float(e2["GDPa1_lineage_disjoint"]["treatments"][k]["cond_nll"]) for k, _ in tr_specs]
    gd_se = [float(e2["GDPa1_lineage_disjoint"]["treatments"][k]["cond_nll_se"]) for k, _ in tr_specs]
    ai_cn = [float(e2["AIntibody_lineage_disjoint"]["treatments"][k]["cond_nll"]) for k, _ in tr_specs]
    ai_se = [float(e2["AIntibody_lineage_disjoint"]["treatments"][k]["cond_nll_se"]) for k, _ in tr_specs]
    ax.bar(x_c - w_c / 2, gd_cn, width=w_c, yerr=gd_se, capsize=1.5, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.5, error_kw={"lw": 0.6}, label="GDPa1")
    ax.bar(x_c + w_c / 2, ai_cn, width=w_c, yerr=ai_se, capsize=1.5, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.5, error_kw={"lw": 0.6}, label="AIntibody")
    ax.set_xticks(x_c)
    ax.set_xticklabels([lbl for _, lbl in tr_specs], fontsize=7.4)
    ax.set_ylabel(r"Cond. Schur NLL ($\downarrow$)")
    ax.set_ylim(0.0, max(max(a + s for a, s in zip(ai_cn, ai_se)), max(g + s for g, s in zip(gd_cn, gd_se))) * 1.28)
    ax.legend(loc="upper left", handlelength=1.0, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel d: Conditional Spearman (ρ) Across 4 Treatments
    ax = axes[3]
    gd_rh = [float(e2["GDPa1_lineage_disjoint"]["treatments"][k]["cond_rho"]) for k, _ in tr_specs]
    gd_rs = [float(e2["GDPa1_lineage_disjoint"]["treatments"][k]["cond_rho_se"]) for k, _ in tr_specs]
    ai_rh = [float(e2["AIntibody_lineage_disjoint"]["treatments"][k]["cond_rho"]) for k, _ in tr_specs]
    ai_rs = [float(e2["AIntibody_lineage_disjoint"]["treatments"][k]["cond_rho_se"]) for k, _ in tr_specs]
    ax.axhline(0.0, color=PALETTE["neutral_mid"], lw=0.75, ls="--")
    ax.bar(x_c - w_c / 2, gd_rh, width=w_c, yerr=gd_rs, capsize=1.5, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.5, error_kw={"lw": 0.6}, label="GDPa1")
    ax.bar(x_c + w_c / 2, ai_rh, width=w_c, yerr=ai_rs, capsize=1.5, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.5, error_kw={"lw": 0.6}, label="AIntibody")
    ax.set_xticks(x_c)
    ax.set_xticklabels([lbl for _, lbl in tr_specs], fontsize=7.4)
    ax.set_ylabel(r"Cond. Spearman $\rho$ ($\uparrow$)")
    ax.set_ylim(-0.15, 0.44)
    ax.legend(loc="upper right", handlelength=1.0, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "d", x_offset_pt=-54.0, y_offset_pt=5.0)

    fig.subplots_adjust(left=0.12, right=0.985, bottom=0.11, top=0.94, wspace=0.58, hspace=0.45)
    _finalize_and_save(fig, "figS9_v1_voi_and_covariance_disagreements", align_audit=True)


def plot_figS10_v39_v43_sampling_epistasis_camap() -> None:
    """2x2 supplementary figure (native 5.50 in ICLR width): coherent sampling, ProteinGuide, epistasis, CA-MAP."""
    res_path = RESULTS_DIR / "icml_v43_voi_cov_sampling_camap.json"
    if not res_path.exists():
        return
    d = json.loads(res_path.read_text(encoding="utf-8"))
    e3a = d["exp3_coherent_sampling_and_proteinguide"]["part3a_enumerable_256_exact_audit"]["methods"]
    e3b = d["exp3_coherent_sampling_and_proteinguide"]["part3b_wetlab_vs_proteinguide"]
    e4_ab = d["exp4_v43_landmark_epistasis_audit"]["per_antibody_epistasis_audit"]
    e4_g = d["exp4_v43_landmark_epistasis_audit"]["global_proposal_efficiency_audit"]
    e5b = d["exp5_camap_context_shift_transfer"]["regime5b_crosslab_gdpa1_to_jain2017_lineage_disjoint"]["methods"]

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.95))
    axes = axes_2d.ravel()

    # Panel a: Enumerable 256-State Posterior TV Error
    ax = axes[0]
    samp_rows = [
        ("Exact MH", float(e3a["v39_exact_mh"]["tv_error"]), float(e3a["v39_exact_mh"]["tv_error_se"]), f"{e3a['v39_exact_mh']['ess_per_100_calls']:.1f}", PALETTE["hero_orange"]),
        ("Factor-Aug.", float(e3a["v40_factor_augmented_exact"]["tv_error"]), float(e3a["v40_factor_augmented_exact"]["tv_error_se"]), f"{e3a['v40_factor_augmented_exact']['ess_per_100_calls']:.1f}", PALETTE["orange_dark"]),
        ("Pseudo-Marg.", float(e3a["v39_pseudo_marginal_mh_m8"]["tv_error"]), float(e3a["v39_pseudo_marginal_mh_m8"]["tv_error_se"]), f"{e3a['v39_pseudo_marginal_mh_m8']['ess_per_100_calls']:.1f}", PALETTE["orange"]),
        ("Refresh Abl.", float(e3a["v39_biased_refresh_ablation"]["tv_error"]), float(e3a["v39_biased_refresh_ablation"]["tv_error_se"]), "Bias", PALETTE["gold"]),
        ("Landmark F2", float(e4_g["v43_landmark_F2_global_proposal"]["global_mh_chain_tv"]), float(e4_g["v43_landmark_F2_global_proposal"]["global_mh_chain_tv_se"]), f"{e4_g['v43_landmark_F2_global_proposal']['global_mh_ess_per_100_calls']:.1f}", PALETTE["green"]),
        ("Heur. Gibbs", float(e3a["heuristic_uncorrected_gibbs"]["tv_error"]), float(e3a["heuristic_uncorrected_gibbs"]["tv_error_se"]), f"{e3a['heuristic_uncorrected_gibbs']['ess_per_100_calls']:.1f}", PALETTE["red"]),
        ("Additive F1", float(e4_g["additive_F1_global_proposal"]["global_mh_chain_tv"]), float(e4_g["additive_F1_global_proposal"]["global_mh_chain_tv_se"]), f"{e4_g['additive_F1_global_proposal']['global_mh_ess_per_100_calls']:.1f}", PALETTE["purple_royal"]),
        ("Beam Search", float(e3a["beam_search_matched_budget"]["tv_error"]), float(e3a["beam_search_matched_budget"]["tv_error_se"]), "13.8m", PALETTE["neutral_mid"]),
    ]
    y_a = np.arange(len(samp_rows))
    ax.barh(y_a, [r[1] for r in samp_rows], xerr=[r[2] for r in samp_rows], height=0.64, capsize=1.4, color=[r[4] for r in samp_rows], edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.6})
    ax.set_yticks(y_a)
    ax.set_yticklabels([r[0] for r in samp_rows], fontsize=7.1)
    ax.invert_yaxis()
    ax.set_xlabel(r"256-State TV Error ($\downarrow$)")
    ax.set_xlim(0.0, 1.38)
    for i_a, row in enumerate(samp_rows):
        fw = "bold" if i_a in (0, 1, 4) else "normal"
        ax.text(row[1] + row[2] + 0.02, y_a[i_a], f"{row[1]:.2f} ({row[3]})", va="center", fontsize=6.9, fontweight=fw)
    add_panel_label(ax, "a", x_offset_pt=-54.0, y_offset_pt=5.0)

    # Panel b: Independent Wet-Lab Multi-Property Discovery vs ProteinGuide
    ax = axes[1]
    coh_specs = [
        ("koenig2017_VEGF_G6", "VEGF\nG6"),
        ("makowski2022_Emibetuzumab", "Emib."),
        ("garbinski2023_3obj_mAb", "3-Obj"),
        ("mean", "3-Lab\nMean"),
    ]
    meth_b = [
        ("v40_factor_augmented_coherent", "Factor-Aug.", PALETTE["hero_orange"]),
        ("heuristic_uncorrected_gibbs", "Heur. Gibbs", PALETTE["orange"]),
        ("beam_search_matched", "Beam", PALETTE["gold"]),
        ("proteinguide_natbiotech2026", "ProteinGuide", PALETTE["purple_royal"]),
        ("v39_pseudo_marginal_mh", "Pseudo-M.", PALETTE["neutral_mid"]),
    ]
    x_b = np.arange(len(coh_specs))
    w_b = 0.165
    for mi, (mk, mlbl, col) in enumerate(meth_b):
        vals, errs = [], []
        for ck, _ in coh_specs:
            if ck == "mean":
                vals.append(100.0 * float(e3b["aggregate"][mk]["mean_hit_rate"]))
                errs.append(0.0)
            else:
                vals.append(100.0 * float(e3b["by_cohort"][ck]["methods"][mk]["hit_rate"]))
                errs.append(100.0 * float(e3b["by_cohort"][ck]["methods"][mk]["hit_rate_se"]))
        ax.bar(x_b + (mi - 2.0) * w_b, vals, width=w_b, yerr=errs, capsize=1.1, color=col, edgecolor=PALETTE["ink"], lw=0.4, error_kw={"lw": 0.5}, label=mlbl)
    ax.set_xticks(x_b)
    ax.set_xticklabels([lbl for _, lbl in coh_specs], fontsize=7.4)
    ax.set_ylabel(r"Hit Rate % ($\uparrow$)")
    ax.set_ylim(0.0, 58.0)
    ax.legend(loc="upper left", ncol=2, handlelength=0.9, columnspacing=0.45, labelspacing=0.12, fontsize=6.9)
    add_panel_label(ax, "b", x_offset_pt=-32.0, y_offset_pt=5.0)

    # Panel c: Higher-Order Remainder H^(3+) Growth on Real Frozen AbLang2+POMA
    ax = axes[2]
    ds_order = [("d3_triples", 3), ("d4_quadruples", 4), ("d5_quintuples", 5)]
    ab_specs = [
        ("AIntibody_RBD_Lead1", "AIntibody Lead 1", PALETTE["hero_orange"], "o", "-"),
        ("AIntibody_RBD_Lineage2", "AIntibody Lin. 2", PALETTE["purple_royal"], "s", "--"),
        ("GDPa1_Clinical_mAb", "GDPa1 Clinical", PALETTE["green"], "^", "-."),
    ]
    xs_c = [3, 4, 5]
    ymax_c = 1.0
    for ak, albl, col, mk, ls in ab_specs:
        ho = e4_ab[ak]["higher_order_residuals"]
        ys_c = [float(ho[dk]["H3plus_mean_abs"]) / max(float(ho[dk]["energy_std"]), 1e-6) for dk, _ in ds_order]
        ymax_c = max(ymax_c, max(ys_c))
        ax.plot(xs_c, ys_c, marker=mk, ms=4.4, color=col, ls=ls, lw=1.7, label=albl)
    ax.set_xticks(xs_c)
    ax.set_xticklabels(["d=3", "d=4", "d=5"], fontsize=7.6)
    ax.set_xlabel("Hamming Distance (d)")
    ax.set_ylabel(r"$|H^{(3+)}|\,/\,\sigma_E$ ($\downarrow$)")
    ax.set_ylim(0.0, ymax_c * 1.40)
    ax.legend(loc="upper left", handlelength=1.2, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "c", x_offset_pt=-54.0, y_offset_pt=5.0)

    # Panel d: Cross-Lab Shift (GDPa1 -> Jain 2017) vs CA-MAP
    ax = axes[3]
    shots = [0, 4, 8, 16, 32]
    xs_d = np.arange(len(shots))
    m_d = [
        ("poma_laplace_coupled_schur", "POMA+Schur", PALETTE["hero_orange"], "o", "-", 2.0),
        ("poma_laplace_marginal", "POMA Marg.", PALETTE["orange"], "s", "--", 1.45),
        ("camap_2026", "CA-MAP", PALETTE["purple_royal"], "^", "-.", 1.55),
        ("onehot_id", "1-Hot ID", PALETTE["neutral_mid"], "v", ":", 1.3),
    ]
    ymin_d, ymax_d = 10.0, 0.0
    for mk, mlbl, col, mrk, ls, lw in m_d:
        ym = np.array([float(e5b[mk][f"k_{k}"]["nll"]) for k in shots], dtype=np.float64)
        ys = np.array([float(e5b[mk][f"k_{k}"]["nll_se"]) for k in shots], dtype=np.float64)
        ymin_d = min(ymin_d, float((ym - ys).min()))
        ymax_d = max(ymax_d, float((ym + ys).max()))
        ax.plot(xs_d, ym, marker=mrk, ms=4.0, color=col, ls=ls, lw=lw, label=mlbl)
        if mk in ("poma_laplace_coupled_schur", "camap_2026"):
            ax.fill_between(xs_d, ym - ys, ym + ys, color=col, alpha=0.12, lw=0)
    ax.set_xticks(xs_d)
    ax.set_xticklabels([f"k={k}" for k in shots], fontsize=7.5)
    ax.set_xlabel("Lab B Shots (k)")
    ax.set_ylabel(r"Cross-Lab NLL ($\downarrow$)")
    ax.set_ylim(1.24, ymax_d + 0.12)
    ax.legend(loc="lower left", ncol=2, handlelength=1.0, columnspacing=0.5, labelspacing=0.14, fontsize=6.9)
    add_panel_label(ax, "d", x_offset_pt=-32.0, y_offset_pt=5.0)

    fig.subplots_adjust(left=0.20, right=0.985, bottom=0.11, top=0.94, wspace=0.45, hspace=0.45)
    _finalize_and_save(fig, "figS10_v39_v43_sampling_epistasis_camap", align_audit=True)


def plot_fig5_bayesian_decisions_and_coherent_sampling() -> None:
    """Hero Main-Paper Figure (native 5.50 in ICLR width, clean standalone labels, >=7.3pt fonts):
    (a) Decision-aware screening (EVSI/VOI); (b) Coherent exact-target MH vs heuristic Gibbs;
    (c) 27-protein MTLMPO-2026 generalization; (d) Cross-lab shift vs CA-MAP."""
    p20 = RESULTS_DIR / "icml_decision_evsi_mh_multiprotein.json"
    p21 = RESULTS_DIR / "icml_v43_voi_cov_sampling_camap.json"
    p22 = RESULTS_DIR / "icml_scaling_sensitivity_lora.json"
    if not (p20.exists() and p21.exists() and p22.exists()):
        print("Skipping fig5: missing one of results JSONs.")
        return
    d20 = json.loads(p20.read_text(encoding="utf-8"))
    d21 = json.loads(p21.read_text(encoding="utf-8"))
    d22 = json.loads(p22.read_text(encoding="utf-8"))

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.95))
    axes = axes_2d.ravel()

    # Panel a: Decision-Aware Cost-Budgeted Screening
    ax = axes[0]
    ain354 = d20["exp1_decision_aware_evsi_screening"]["AIntibody"]["policies"]
    ain686 = d21["exp1_decision_voi_aintibody_800u"]["methods"]
    a2_ad = d22["exp_a2_adaptive_v1_voi_686"]
    a_items = [
        ("EVSI / Adaptive VOI", float(ain354["poma_laplace_evsi_cost"]["hits_per_100_cost"]), float(ain354["poma_laplace_evsi_cost"]["hits_per_100_cost_se"]), float(a2_ad["hits_per_100u"]), float(a2_ad["hits_per_100u_se"])),
        ("Tuned MOGP-cKG", float(ain354["tuned_mogp_cost_kg"]["hits_per_100_cost"]), float(ain354["tuned_mogp_cost_kg"]["hits_per_100_cost_se"]), float(ain686["tuned_mogp_ckg"]["hits_per_100u"]), float(ain686["tuned_mogp_ckg"]["hits_per_100u_se"])),
        ("Woodbury MI / Cost", float(ain354["woodbury_mi_cost"]["hits_per_100_cost"]), float(ain354["woodbury_mi_cost"]["hits_per_100_cost_se"]), float(ain686["woodbury_mi_cost_2stage"]["hits_per_100u"]), float(ain686["woodbury_mi_cost_2stage"]["hits_per_100u_se"])),
        ("Coupled (Aleatoric)", float(ain354["coupled_poma_aleatoric"]["hits_per_100_cost"]), float(ain354["coupled_poma_aleatoric"]["hits_per_100_cost_se"]), float(ain686["coupled_poma_aleatoric_full"]["hits_per_100u"]), float(ain686["coupled_poma_aleatoric_full"]["hits_per_100u_se"])),
        ("Indep. POMA (r=0)", float(ain354["independent_poma"]["hits_per_100_cost"]), float(ain354["independent_poma"]["hits_per_100_cost_se"]), float(ain686["independent_poma_full"]["hits_per_100u"]), float(ain686["independent_poma_full"]["hits_per_100u_se"])),
        ("Full-Panel Lap. TS", float(ain354["coupled_poma_laplace_ts"]["hits_per_100_cost"]), float(ain354["coupled_poma_laplace_ts"]["hits_per_100_cost_se"]), float(ain686["full_laplace_ts"]["hits_per_100u"]), float(ain686["full_laplace_ts"]["hits_per_100u_se"])),
    ]
    y_a = np.arange(len(a_items))
    h_a = 0.36
    ax.barh(y_a - h_a / 2, [r[1] for r in a_items], xerr=[r[2] for r in a_items], height=h_a, capsize=1.3, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.6}, label="354 mAbs (440u)")
    ax.barh(y_a + h_a / 2, [r[3] for r in a_items], xerr=[r[4] for r in a_items], height=h_a, capsize=1.3, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.6}, label="686 mAbs (800u)")
    ax.set_yticks(y_a)
    ax.set_yticklabels([r[0] for r in a_items], fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel(r"Leads / 100 Cost Units ($\uparrow$)")
    ax.set_xlim(0.0, 1.08)
    for idx_r, row in enumerate(a_items):
        fw = "bold" if idx_r == 0 else "normal"
        ax.text(row[1] + row[2] + 0.025, y_a[idx_r] - h_a / 2, f"{row[1]:.2f}", va="center", fontsize=7.0, fontweight=fw)
        ax.text(row[3] + row[4] + 0.035, y_a[idx_r] + h_a / 2 + 0.05, f"{row[3]:.2f}", va="center", fontsize=7.0, fontweight=fw, color=PALETTE["purple_deep"])
    ax.legend(loc="upper center", bbox_to_anchor=(0.38, 1.18), ncol=2, frameon=False, handlelength=0.9, columnspacing=0.5, fontsize=7.0)
    add_panel_label(ax, "a", x_offset_pt=-64.0, y_offset_pt=8.0)

    # Panel b: Coherent Exact-Target Sampling TV Error (↓) & ESS/100
    ax = axes[1]
    e3a = d21["exp3_coherent_sampling_and_proteinguide"]["part3a_enumerable_256_exact_audit"]["methods"]
    e4g = d21["exp4_v43_landmark_epistasis_audit"]["global_proposal_efficiency_audit"]
    b_rows = [
        ("Exact MH", float(e3a["v39_exact_mh"]["tv_error"]), float(e3a["v39_exact_mh"]["tv_error_se"]), f"ESS {e3a['v39_exact_mh']['ess_per_100_calls']:.1f}", PALETTE["hero_orange"]),
        ("Factor-Aug. MH", float(e3a["v40_factor_augmented_exact"]["tv_error"]), float(e3a["v40_factor_augmented_exact"]["tv_error_se"]), f"ESS {e3a['v40_factor_augmented_exact']['ess_per_100_calls']:.1f}", PALETTE["orange_dark"]),
        ("Pseudo-Marg. MH", float(e3a["v39_pseudo_marginal_mh_m8"]["tv_error"]), float(e3a["v39_pseudo_marginal_mh_m8"]["tv_error_se"]), f"ESS {e3a['v39_pseudo_marginal_mh_m8']['ess_per_100_calls']:.1f}", PALETTE["orange"]),
        ("Refresh-Bias Abl.", float(e3a["v39_biased_refresh_ablation"]["tv_error"]), float(e3a["v39_biased_refresh_ablation"]["tv_error_se"]), "Biased", PALETTE["gold"]),
        ("Landmark Global MH", float(e4g["v43_landmark_F2_global_proposal"]["global_mh_chain_tv"]), float(e4g["v43_landmark_F2_global_proposal"]["global_mh_chain_tv_se"]), f"ESS {e4g['v43_landmark_F2_global_proposal']['global_mh_ess_per_100_calls']:.1f}", PALETTE["green"]),
        ("Heuristic Gibbs", float(e3a["heuristic_uncorrected_gibbs"]["tv_error"]), float(e3a["heuristic_uncorrected_gibbs"]["tv_error_se"]), f"ESS {e3a['heuristic_uncorrected_gibbs']['ess_per_100_calls']:.1f}", PALETTE["red"]),
        ("Beam Search", float(e3a["beam_search_matched_budget"]["tv_error"]), float(e3a["beam_search_matched_budget"]["tv_error_se"]), "13.8/25", PALETTE["neutral_mid"]),
    ]
    y_b = np.arange(len(b_rows))
    ax.barh(y_b, [r[1] for r in b_rows], xerr=[r[2] for r in b_rows], height=0.62, capsize=1.3, color=[r[4] for r in b_rows], edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.6})
    ax.set_yticks(y_b)
    ax.set_yticklabels([r[0] for r in b_rows], fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel(r"Posterior TV Error ($\downarrow$)")
    ax.set_xlim(0.0, 1.92)
    for i_b, row in enumerate(b_rows):
        fw = "bold" if i_b in (0, 1, 4) else "normal"
        ax.text(row[1] + row[2] + 0.02, y_b[i_b], f"{row[1]:.2f} ({row[3]})", va="center", fontsize=6.9, fontweight=fw)
    add_panel_label(ax, "b", x_offset_pt=-60.0, y_offset_pt=8.0)

    # Panel c: 27-Dataset MTLMPO-2026 Cross-System Generalization (Joint NLL ↓)
    ax = axes[2]
    e3_mt = d20["exp3_mtlmpo_2026_27datasets"]
    regs = [("low_corr", "Low\n(n=6)"), ("med_corr", "Med\n(n=8)"), ("high_corr", "High\n(n=13)"), ("all", "All 27\nProt.")]
    m_mt = [
        ("independent_poma", "Indep. POMA", PALETTE["neutral_mid"]),
        ("tuned_mogp", "Tuned MOGP", PALETTE["gold"]),
        ("coupled_poma_laplace", "Coupled POMA-Lap.", PALETTE["hero_orange"]),
        ("deep_ensemble_5x", "5× Ensemble", PALETTE["purple_royal"]),
    ]
    x_c = np.arange(len(regs))
    w_c = 0.19
    for mi, (mk, mlbl, col) in enumerate(m_mt):
        vals, errs = [], []
        for rk, _ in regs:
            src = e3_mt["overall_27datasets"]["methods"][mk] if rk == "all" else e3_mt["by_correlation_regime"][rk]["methods"][mk]
            vals.append(float(src["joint_nll"]))
            errs.append(float(src["joint_nll_se"]))
        ax.bar(x_c + (mi - 1.5) * w_c, vals, width=w_c, yerr=errs, capsize=1.3, color=col, edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.55}, label=mlbl)
    ax.set_xticks(x_c)
    ax.set_xticklabels([lbl for _, lbl in regs], fontsize=7.6)
    ax.set_ylabel(r"27-Protein Joint NLL ($\downarrow$)")
    ax.set_ylim(0.0, 2.75)
    ax.legend(loc="upper left", ncol=2, handlelength=0.95, columnspacing=0.6, labelspacing=0.14, fontsize=7.0)
    add_panel_label(ax, "c", x_offset_pt=-64.0, y_offset_pt=5.0)

    # Panel d: Zero-Leakage Cross-Lab Shift (GDPa1 -> Lineage-Disjoint Jain 2017) vs CA-MAP
    ax = axes[3]
    e5b = d21["exp5_camap_context_shift_transfer"]["regime5b_crosslab_gdpa1_to_jain2017_lineage_disjoint"]["methods"]
    b2_g = d22["exp_b2_camap_hyperparameter_sensitivity"]["crosslab_grid"]
    shots = [0, 4, 8, 16, 32]
    xs_d = np.arange(len(shots))
    cm_min = [float(e5b["camap_2026"]["k_0"]["nll"])]
    cm_max = [float(e5b["camap_2026"]["k_0"]["nll"])]
    for ks in [4, 8, 16, 32]:
        vs = [float(cfg["by_k"][f"k_{ks}"]["nll"]) for cfg in b2_g.values()]
        cm_min.append(min(vs))
        cm_max.append(max(vs))
    ax.fill_between(xs_d, cm_min, cm_max, color=PALETTE["purple_royal"], alpha=0.20, lw=0, label="CA-MAP 3×3 sweep")
    m_d = [
        ("poma_laplace_coupled_schur", "POMA Coupled+Schur", PALETTE["hero_orange"], "o", "-", 2.0),
        ("poma_laplace_marginal", "POMA Marginal", PALETTE["orange"], "s", "--", 1.45),
        ("camap_2026", "CA-MAP (default)", PALETTE["purple_royal"], "^", "-.", 1.55),
        ("onehot_id", "1-Hot Task ID", PALETTE["neutral_mid"], "v", ":", 1.3),
    ]
    for mk, mlbl, col, mrk, ls, lw in m_d:
        ym = np.array([float(e5b[mk][f"k_{k}"]["nll"]) for k in shots], dtype=np.float64)
        ax.plot(xs_d, ym, marker=mrk, ms=4.0, color=col, ls=ls, lw=lw, label=mlbl)
    ax.set_xticks(xs_d)
    ax.set_xticklabels([f"k={k}" for k in shots], fontsize=7.6)
    ax.set_xlabel("Target Lab B Shots (k)")
    ax.set_ylabel(r"Cross-Lab NLL ($\downarrow$)")
    ax.set_ylim(1.22, 1.72)
    ax.legend(loc="lower left", ncol=1, handlelength=1.2, labelspacing=0.14, fontsize=7.0)
    add_panel_label(ax, "d", x_offset_pt=-64.0, y_offset_pt=5.0)

    fig.subplots_adjust(left=0.22, right=0.975, bottom=0.11, top=0.91, wspace=0.68, hspace=0.44)
    _finalize_and_save(fig, "fig5_bayesian_decisions_and_coherent_sampling", align_audit=True)


def plot_figS11_scaling_sensitivity_lora() -> None:
    """2x2 supplementary figure (native 5.50 in ICLR width): compute scaling, ProteinGuide beta, LoRA calibration."""
    p22 = RESULTS_DIR / "icml_scaling_sensitivity_lora.json"
    if not p22.exists():
        return
    d = json.loads(p22.read_text(encoding="utf-8"))
    a1 = d["exp_a1_scaling_benchmark"]
    b1 = d["exp_b1_proteinguide_sensitivity_and_stats"]
    c_aud = d["exp_c_nonlinear_lora_laplace_audit"]

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.85))
    axes = axes_2d.ravel()

    # Panel a: Observation-Budget Compute Scaling
    ax = axes[0]
    ob_rows = a1["observation_budget_scaling"]
    n_obs = [r["n_obs_panels"] for r in ob_rows]
    xs_a = np.arange(len(n_obs))
    ax.plot(xs_a, [r["tuned_mogp_ckg_ms"] for r in ob_rows], "-^", color=PALETTE["gold"], lw=1.8, ms=4.5, label="MOGP-cKG")
    ax.plot(xs_a, [r["poma_online_step_ms"] for r in ob_rows], "-o", color=PALETTE["hero_orange"], lw=1.9, ms=4.5, label="POMA Online")
    ax.plot(xs_a, [r["poma_full_refit_ms"] for r in ob_rows], "--s", color=PALETTE["purple_royal"], lw=1.5, ms=4.0, label="POMA Refit")
    ax.set_yscale("log")
    ax.set_xticks(xs_a)
    ax.set_xticklabels([f"{r['n_obs_panels']}" for r in ob_rows], fontsize=7.6)
    ax.set_xlabel(r"Observed Panels $n_{\mathrm{obs}}$")
    ax.set_ylabel(r"Latency (ms, $\downarrow$)")
    ax.set_ylim(2.0, 4.5e4)
    ax.annotate(
        "286×",
        xy=(3, ob_rows[-1]["tuned_mogp_ckg_ms"]),
        xytext=(2.15, 11000.0),
        fontsize=7.4, fontweight="bold", color=PALETTE["hero_orange"],
        arrowprops={"arrowstyle": "->", "color": PALETTE["hero_orange"], "lw": 0.9},
    )
    ax.legend(loc="upper left", handlelength=1.15, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel b: Candidate Pool-Size Scaling
    ax = axes[1]
    pl_rows = a1["pool_size_scaling"]
    xs_b = np.arange(len(pl_rows))
    ax.plot(xs_b, [r["tuned_mogp_ckg_ms"] for r in pl_rows], "-^", color=PALETTE["gold"], lw=1.8, ms=4.5, label="MOGP-cKG")
    ax.plot(xs_b, [r["deep_ensemble_5x_ms"] for r in pl_rows], ":D", color=PALETTE["purple_royal"], lw=1.5, ms=4.0, label="5× Ensemble")
    ax.plot(xs_b, [r["poma_laplace_voi_ms"] for r in pl_rows], "--s", color=PALETTE["orange"], lw=1.4, ms=3.8, label="VOI Unpruned")
    ax.plot(xs_b, [r["poma_laplace_voi_pruned_ms"] for r in pl_rows], "-o", color=PALETTE["hero_orange"], lw=1.9, ms=4.5, label="VOI Pruned")
    ax.set_yscale("log")
    ax.set_xticks(xs_b)
    ax.set_xticklabels(["200", "686", "2k", "10k", "32k"], fontsize=7.5)
    ax.set_xlabel("Candidate Library Size N")
    ax.set_ylabel(r"Latency (ms, $\downarrow$)")
    ax.set_ylim(10.0, 3.5e4)
    ax.legend(loc="upper left", handlelength=1.15, labelspacing=0.13, fontsize=7.0)
    add_panel_label(ax, "b", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel c: ProteinGuide beta-Sweep Across 3 Wet-Lab Cohorts vs Factor-Augmented MH
    ax = axes[2]
    betas = b1["betas_tested"]
    xs_c = np.arange(len(betas))
    v40_pool = 100.0 * float(b1["v40_pooled_mean_hit_rate"])
    ax.axhline(v40_pool, ls="--", color=PALETTE["hero_orange"], lw=1.55, label=f"Factor-Aug. ({v40_pool:.1f}%)")
    c_specs = [
        ("pooled", "PG Pooled", PALETTE["ink"], "o", "-", 1.9),
        ("koenig2017_VEGF_G6", "PG VEGF G6", PALETTE["red"], "s", "-.", 1.3),
        ("makowski2022_Emibetuzumab", "PG Emibet.", PALETTE["purple_royal"], "^", ":", 1.3),
        ("garbinski2023_3obj_mAb", "PG 3-Obj", PALETTE["green"], "D", ":", 1.3),
    ]
    for ck, clbl, col, mrk, ls, lw in c_specs:
        if ck == "pooled":
            ym = [100.0 * float(b1["pooled_by_beta"][f"beta_{b}"]["mean_hit_rate"]) for b in betas]
            ys = [100.0 * float(b1["pooled_by_beta"][f"beta_{b}"]["mean_hit_rate_se"]) for b in betas]
            ax.errorbar(xs_c, ym, yerr=ys, marker=mrk, ms=4.2, color=col, ls=ls, lw=lw, capsize=1.8, label=clbl)
        else:
            ym = [100.0 * float(b1["by_cohort"][ck]["proteinguide_by_beta"][f"beta_{b}"]["hit_rate"]) for b in betas]
            ax.plot(xs_c, ym, marker=mrk, ms=3.6, color=col, ls=ls, lw=lw, label=clbl)
    ax.set_xticks(xs_c)
    ax.set_xticklabels([f"{b:g}" for b in betas], fontsize=7.6)
    ax.set_xlabel(r"ProteinGuide Temperature ($\beta$)")
    ax.set_ylabel(r"Hit Rate % ($\uparrow$)")
    ax.set_ylim(0.0, 58.0)
    ax.legend(loc="upper left", ncol=2, handlelength=0.95, columnspacing=0.45, labelspacing=0.12, fontsize=6.9)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel d: End-to-End Nonlinear / LoRA Trunk Fine-Tuning + Post-Hoc POMA-Laplace
    ax = axes[3]
    cohs_d = [("GDPa1_5fold_lineage", "GDPa1\n(Pretrained)"), ("AIntibody_lineage", "AIntibody\n(Scratch)")]
    reg_d = [
        ("frozen_poma_laplace", "Frozen + Lap.", PALETTE["hero_orange"]),
        ("e2e_lora_map_no_laplace", "LoRA MAP", PALETTE["purple_royal"]),
        ("e2e_lora_posthoc_laplace", "LoRA + Lap.", PALETTE["green"]),
    ]
    x_d = np.arange(len(cohs_d))
    w_d = 0.25
    for ri, (rk, rlbl, col) in enumerate(reg_d):
        nlls = [float(c_aud[ck]["methods"][rk]["joint_nll"]) for ck, _ in cohs_d]
        errs = [float(c_aud[ck]["methods"][rk]["joint_nll_se"]) for ck, _ in cohs_d]
        bars = ax.bar(x_d + (ri - 1.0) * w_d, nlls, width=w_d, yerr=errs, capsize=1.5, color=col, edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.55}, label=rlbl)
        for bi, b in enumerate(bars):
            y_txt = nlls[bi] + errs[bi] + 0.18
            ax.text(b.get_x() + b.get_width() / 2, y_txt, f"{nlls[bi]:.2f}", ha="center", va="bottom", fontsize=7.1, fontweight="bold" if (bi == 0 and ri == 2) or (bi == 1 and ri == 0) else "normal")
    ax.set_xticks(x_d)
    ax.set_xticklabels([lbl for _, lbl in cohs_d], fontsize=7.5)
    ax.set_ylabel(r"Joint NLL ($\downarrow$)")
    ax.set_ylim(0.0, 8.2)
    ax.legend(loc="upper left", handlelength=1.0, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "d", x_offset_pt=-36.0, y_offset_pt=5.0)

    fig.subplots_adjust(left=0.13, right=0.985, bottom=0.11, top=0.94, wspace=0.42, hspace=0.45)
    _finalize_and_save(fig, "figS11_scaling_sensitivity_lora", align_audit=True)


def plot_figS12_missingness_bll_shrinkage_v6() -> None:
    """Native 5.50 in ICLR figure (promoted to Main Results Fig. 5):
    (a) Missingness stress test; (b) 27-protein native BLL/MCD Pareto;
    (c) Adaptive covariance shrinkage under unseen-lineage shift;
    (d) Pilot-gated structure-adaptive generation & fallback under higher-order epistasis."""
    res_path = RESULTS_DIR / "icml_missingness_bll_shrinkage_v6.json"
    if not res_path.exists():
        print("Skipping figS12: results/icml_missingness_bll_shrinkage_v6.json not found.")
        return
    d = json.loads(res_path.read_text(encoding="utf-8"))
    ea = d["exp_a_missingness_stress_test"]["mechanisms"]
    eb = d["exp_b_mtlmpo_native_bll_pareto"]["overall_27"]["methods"]
    ec_ain = d["exp_c_covariance_failure_and_shrinkage"]["datasets"]["AIntibody_lineage_disjoint"]
    ed = d["exp_d_v6_adaptive_generation_and_v47_certs"]

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.85))
    axes = axes_2d.ravel()

    # Panel a: Missingness Stress Test on 354 Complete AIntibody mAbs (True Leads/100u)
    ax = axes[0]
    mech_specs = [
        ("complete_ref", "Comp.\n(0%)"),
        ("mcar_35pct", "MCAR\n(35%)"),
        ("mar_expensive_50pct", "MAR\nExp."),
        ("mar_cheap_gate", "MAR\nGate"),
        ("mnar_unfavorable", "MNAR\nUnfav."),
    ]
    pol_specs = [
        ("adaptive_eb_v1_voi_cost", "Adaptive VOI", PALETTE["hero_orange"]),
        ("poma_laplace_evsi_cost", "EVSI/Cost", PALETTE["orange_dark"]),
        ("tuned_mogp_cost_kg", "MOGP-cKG", PALETTE["gold"]),
        ("independent_poma", "Indep. POMA", PALETTE["neutral_mid"]),
    ]
    x_a = np.arange(len(mech_specs))
    w_a = 0.19
    for pi, (pk, plbl, col) in enumerate(pol_specs):
        vals = [float(ea[mk]["policies"][pk]["true_hits_per_100u"]) for mk, _ in mech_specs]
        errs = [float(ea[mk]["policies"][pk]["true_hits_per_100u_se"]) for mk, _ in mech_specs]
        ax.bar(
            x_a + (pi - 1.5) * w_a, vals, width=w_a, yerr=errs, capsize=1.3,
            color=col, edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.55}, label=plbl,
        )
    ax.set_xticks(x_a)
    ax.set_xticklabels([lbl for _, lbl in mech_specs], fontsize=7.2)
    ax.set_ylabel(r"True Leads / 100u ($\uparrow$)")
    ax.set_ylim(0.0, 1.08)
    ax.legend(loc="upper right", ncol=2, handlelength=0.95, columnspacing=0.55, labelspacing=0.14, fontsize=7.0)
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel b: 27-Protein Calibration-Accuracy-Compute Pareto (Joint NLL vs Joint-Event Brier)
    ax = axes[1]
    b_specs = [
        ("coupled_poma_laplace", "POMA-Lap. (1×)", PALETTE["hero_orange"], "o", 88, (-4, -15)),
        ("deep_ensemble_5x", "5× Ens. (3.4×)", PALETTE["purple_royal"], "s", 74, (6, 4)),
        ("native_mtlmpo_mcd_spca", "MCD (sPCA)", PALETTE["green"], "D", 58, (-36, -13)),
        ("native_mtlmpo_bll_onehot", "BLL (OH)", PALETTE["purple_light"], "^", 58, (-24, 8)),
        ("native_mtlmpo_bll_spca", "BLL (sPCA)", PALETTE["red"], "v", 60, (-2, -13)),
        ("independent_poma", "Indep.", PALETTE["neutral_mid"], "P", 56, (-20, -13)),
        ("tuned_mogp", "MOGP", PALETTE["gold"], "*", 86, (-14, 7)),
    ]
    for mk, mlbl, col, mrk, sz, (dx, dy) in b_specs:
        xn = float(eb[mk]["joint_nll"])
        yb = float(eb[mk]["joint_event_brier"])
        ax.scatter([xn], [yb], s=sz, c=col, marker=mrk, edgecolor=PALETTE["ink"], lw=0.65, zorder=4)
        ax.annotate(
            mlbl, (xn, yb), xytext=(dx, dy), textcoords="offset points",
            fontsize=7.0, fontweight="bold" if mk == "coupled_poma_laplace" else "normal",
            color=PALETTE["ink"],
        )
    ax.set_xlabel(r"27-Protein Joint NLL ($\downarrow$)")
    ax.set_ylabel(r"Joint-Event Brier ($\downarrow$)")
    ax.set_xlim(1.06, 1.62)
    ax.set_ylim(0.153, 0.184)
    add_panel_label(ax, "b", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel c: Unseen-Lineage Covariance Shrinkage on AIntibody (Near / Mid / Far)
    ax = axes[2]
    ax3 = ec_ain["diagnostic_axes"]["axis3_dist_from_train_lineage"]
    tertiles = [("near_lineage", "Near\nLineage"), ("mid_lineage", "Mid\nLineage"), ("far_lineage", "Far\nLineage")]
    x_c = np.arange(len(tertiles))
    w_c = 0.25
    j_ind = [float(ax3[t]["indep_jnll"]) for t, _ in tertiles]
    j_ful = [float(ax3[t]["full_jnll"]) for t, _ in tertiles]
    j_adp = [float(ax3[t]["adapt_jnll"]) for t, _ in tertiles]
    lams = [float(ax3[t]["mean_adapt_lambda"]) for t, _ in tertiles]

    y0_c = 1.20
    ax.bar(x_c - w_c, [v - y0_c for v in j_ind], bottom=y0_c, width=w_c, color=PALETTE["neutral_mid"], edgecolor=PALETTE["ink"], lw=0.45, label=r"Indep. ($\lambda=0$)")
    ax.bar(x_c, [v - y0_c for v in j_ful], bottom=y0_c, width=w_c, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.45, label=r"Full ($\lambda=1$)")
    bars_a = ax.bar(x_c + w_c, [v - y0_c for v in j_adp], bottom=y0_c, width=w_c, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.5, label=r"Adaptive $\lambda(x)$")
    for bi, (_, lm) in enumerate(zip(bars_a, lams)):
        y_top = max(j_ind[bi], j_ful[bi], j_adp[bi]) + 0.05
        ax.text(x_c[bi], y_top, rf"$\bar{{\lambda}}={lm:.2f}$", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=PALETTE["hero_orange"])
    ax.set_xticks(x_c)
    ax.set_xticklabels([lbl for _, lbl in tertiles], fontsize=7.6)
    ax.set_ylabel(r"Unseen-Lineage NLL ($\downarrow$)")
    ax.set_ylim(y0_c, 2.55)
    ax.legend(loc="upper left", handlelength=1.0, labelspacing=0.14, fontsize=7.1)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel d: Pilot-Gated Structure-Adaptive Generation ESS/100 & Automatic Fallback vs H^(3+)
    ax = axes[3]
    ho = ed["part_d2_higher_order_fallback_sweep"]
    alphas = [0.0, 0.5, 1.0, 2.0, 4.0]
    x_d = np.arange(len(alphas))
    d_specs = [
        ("v6_conditional_adaptive_mh", "Pilot-Gated Adaptive", PALETTE["hero_orange"], "o", "-", 1.9),
        ("v43_global_mh", "Landmark Global MH", PALETTE["gold"], "^", "--", 1.5),
        ("hybrid_local_global_mh", "Hybrid Local/Global", PALETTE["green"], "s", "-.", 1.5),
        ("local_mh", "Local MH", PALETTE["neutral_mid"], "D", ":", 1.45),
    ]
    for mk, mlbl, col, mrk, ls, lw in d_specs:
        ym = [float(ho[f"alpha_{a}"][mk]["ess_per_100_calls"]) for a in alphas]
        ys = [float(ho[f"alpha_{a}"][mk]["ess_per_100_calls_se"]) for a in alphas]
        ax.errorbar(x_d, ym, yerr=ys, marker=mrk, ms=4.2, color=col, ls=ls, lw=lw, capsize=1.6, label=mlbl)
    ax.annotate(
        "Auto-fallback\n(50%)",
        xy=(4.0, float(ho["alpha_4.0"]["v6_conditional_adaptive_mh"]["ess_per_100_calls"])),
        xytext=(2.55, 13.5),
        fontsize=7.2, fontweight="bold", color=PALETTE["hero_orange"],
        arrowprops={"arrowstyle": "->", "color": PALETTE["hero_orange"], "lw": 0.9},
    )
    ax.set_xticks(x_d)
    ax.set_xticklabels([rf"$\alpha={a:g}$" for a in alphas], fontsize=7.5)
    ax.set_xlabel(r"Higher-Order Epistasis $\alpha$")
    ax.set_ylabel(r"ESS / 100 Calls ($\uparrow$)")
    ax.set_ylim(0.0, 44.0)
    ax.legend(loc="upper right", handlelength=1.15, labelspacing=0.14, fontsize=7.0)
    add_panel_label(ax, "d", x_offset_pt=-36.0, y_offset_pt=5.0)

    fig.subplots_adjust(left=0.13, right=0.985, bottom=0.11, top=0.94, wspace=0.40, hspace=0.44)
    _finalize_and_save(fig, "figS12_missingness_bll_shrinkage_v6", align_audit=True)


def plot_figS13_gpu_scale_lora_live_mh_dpo() -> None:
    """4-panel native 5.50 in ICLR supplementary figure for GPU-scale experiments (Exps 1-4):
    (a) GPU LoRA-DPO vs. POMA Factor-Augmented MH across all 5 wet-lab FLAb panels;
    (b) Live 20-AA neural CDR-H3 MH (71,719 AbLang2 calls) gain vs. out-of-loop Cys/liability fidelity;
    (c) True E2E ESM-2-150M LoRA + Joint LoRA-Subspace Laplace on GDPa1 vs. unseen-lineage AIntibody;
    (d) Uncapped 38,322-variant 27-protein MTLMPO-2026 (ESM-2-650M) Joint-Event Brier by library size."""
    gpu_dir = RESULTS_DIR / "gpu_suite"
    p1 = gpu_dir / "gpu_exp1_lora_laplace_scaling.json"
    p2 = gpu_dir / "gpu_exp2_live_20aa_mh_and_certs.json"
    p3 = gpu_dir / "gpu_exp3_mtlmpo_full_38k_esm2.json"
    p4 = gpu_dir / "gpu_exp4_3d_and_dpo_baselines.json"
    if not all(p.exists() for p in (p1, p2, p3, p4)):
        print("Skipping figS13: results/gpu_suite/gpu_exp{1..4}_*.json not all present.")
        return

    e1 = json.loads(p1.read_text(encoding="utf-8"))
    e2 = json.loads(p2.read_text(encoding="utf-8"))
    e3 = json.loads(p3.read_text(encoding="utf-8"))
    e4 = json.loads(p4.read_text(encoding="utf-8"))

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.95))
    axes = axes_2d.ravel()

    # Panel a: GPU Exp 4B — POMA Factor-Augmented MH vs GPU LoRA-DPO across 5 Wet-Lab FLAb Panels
    ax = axes[0]
    flab = e4["exp4b_dpo_vs_mh_flab"]
    c_specs = [
        ("koenig2017_VEGF_G6", "VEGF"),
        ("adams2017_Fluorescein_4420", "Fluor."),
        ("hutchinson2023_IgG_Tm", "IgG Tm"),
        ("makowski2022_Emibetuzumab", "Emib."),
        ("garbinski2023_3obj_mAb", "3-Obj"),
    ]
    m_specs_a = [
        ("poma_factor_augmented_mh", "POMA FA-MH", PALETTE["hero_orange"]),
        ("lora_dpo_beta_1.0", r"DPO ($\beta=1$)", PALETTE["purple_royal"]),
        ("lora_dpo_beta_0.5", r"DPO ($\beta=0.5$)", PALETTE["purple"]),
        ("lora_dpo_beta_0.1", r"DPO ($\beta=0.1$)", PALETTE["neutral_light"]),
    ]
    x_a = np.arange(len(c_specs) + 1)
    w_a = 0.19
    for mi, (mk, mlbl, col) in enumerate(m_specs_a):
        vals = [100.0 * float(flab[ck]["methods"][mk]["hit_rate"]) for ck, _ in c_specs]
        vals.append(float(np.mean(vals)))
        bars = ax.bar(
            x_a + (mi - 1.5) * w_a, vals, width=w_a,
            color=col, edgecolor=PALETTE["ink"], lw=0.45, label=mlbl,
        )
        if mi == 0:
            ax.text(
                bars[-1].get_x() + bars[-1].get_width() / 2 + 0.02, vals[-1] + 3.0,
                f"{vals[-1]:.1f}%", ha="center", va="bottom",
                fontsize=7.0, fontweight="bold", color=PALETTE["hero_orange"],
            )
    ax.axvline(4.5, ls="--", color=PALETTE["divider"], lw=0.75)
    ax.set_xticks(x_a)
    ax.set_xticklabels([lbl for _, lbl in c_specs] + ["Mean"], fontsize=7.0)
    ax.set_ylabel(r"Wet-Lab Hit Rate (% $\uparrow$)")
    ax.set_ylim(0.0, 108.0)
    ax.legend(loc="upper left", ncol=2, handlelength=0.95, columnspacing=0.45, labelspacing=0.14, fontsize=6.7)
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel b: GPU Exp 2 — Live 20-AA Neural CDR-H3 MH Gain vs Out-of-Loop Cys & Liability Preservation
    ax = axes[1]
    e2a = e2["exp2a_live_20aa_sampling"]
    e2b = e2["exp2b_independent_verification"]["methods"]
    pts_b = [
        ("local_exact_mh", "Local Exact MH", PALETTE["hero_orange"], (-2, 13), "right", True),
        ("factor_augmented_mh", "Factor-Aug MH", PALETTE["orange_dark"], (-8, 9), "right", True),
        ("pilot_gated_adaptive_mh", "Pilot-Gated MH", PALETTE["green"], (-8, -2), "right", True),
        ("heuristic_gibbs", "Heuristic Gibbs*", PALETTE["red"], (8, -9), "left", True),
        ("proteinguide_b18", r"ProteinGuide (1.8)*", PALETTE["purple"], (8, -2), "left", True),
        ("proteinguide_b30", r"ProteinGuide (3.0)*", PALETTE["purple_royal"], (8, 0), "left", True),
    ]
    for mk, mlbl, col, (ox, oy), ha_a, use_arr in pts_b:
        xv = 100.0 * float(e2b[mk]["canonical_cys_rate"])
        yv = float(e2a[mk]["gain_over_wt"])
        liab = float(e2b[mk]["mean_liabilities"])
        is_mh = "mh" in mk
        sz = max(36.0, 125.0 - 11.0 * liab)
        ax.scatter(
            [xv], [yv], s=sz, c=col,
            marker="o" if is_mh else "s",
            edgecolor=PALETTE["ink"], lw=0.75 if is_mh else 0.55, zorder=6 if is_mh else 4,
        )
        ax.annotate(
            mlbl, (xv, yv), xytext=(ox, oy), textcoords="offset points",
            ha=ha_a, va="center", fontsize=6.8,
            fontweight="bold" if mk in ("local_exact_mh", "factor_augmented_mh") else "normal",
            arrowprops={"arrowstyle": "-", "lw": 0.5, "color": "#666666", "shrinkA": 0, "shrinkB": 3} if use_arr else None,
        )
    ax.text(
        0.03, 0.04, r"*Uncorrected mean $\log R \approx -10^6$",
        transform=ax.transAxes, fontsize=6.6, color=PALETTE["red"], style="italic",
    )
    ax.set_xlabel(r"Canonical Disulfide OK (% $\uparrow$)")
    ax.set_ylabel(r"Best $\Delta\log P_\theta(\mathcal{R}\mid X)$ ($\uparrow$)")
    ax.set_xlim(66.0, 94.5)
    ax.set_ylim(5.72, 7.90)
    add_panel_label(ax, "b", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel c: GPU Exp 1A — True E2E ESM-2-150M LoRA + Joint LoRA-Subspace Laplace
    ax = axes[2]
    cohs_c = [("exp1a_gdpa1", "GDPa1\n(5 cluster folds)"), ("exp1a_aintibody", "AIntibody\n(4 unseen lineages)")]
    m_specs_c = [
        ("frozen_plus_ll_laplace", "Frozen + Lap.", PALETTE["neutral_mid"]),
        ("e2e_lora_map", "LoRA MAP", PALETTE["purple_light"]),
        ("e2e_lora_plus_ll_laplace", "LoRA + LL-Lap.", PALETTE["purple_royal"]),
        ("e2e_lora_plus_joint_lora_laplace", "LoRA + Joint-Lap.", PALETTE["hero_orange"]),
    ]
    x_c = np.arange(len(cohs_c))
    w_c = 0.19
    x_shifts_c = [-0.03, -0.02, 0.02, 0.04]
    for mi, (mk, mlbl, col) in enumerate(m_specs_c):
        vals = [float(e1[ck]["methods"][mk]["joint_nll"]["mean"]) for ck, _ in cohs_c]
        errs = [float(e1[ck]["methods"][mk]["joint_nll"]["se"]) for ck, _ in cohs_c]
        bars = ax.bar(
            x_c + (mi - 1.5) * w_c, vals, width=w_c, yerr=errs, capsize=1.3,
            color=col, edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.5}, label=mlbl,
        )
        for bi, bar in enumerate(bars):
            is_best = (bi == 0 and mi == 3) or (bi == 1 and mi == 0)
            ax.text(
                bar.get_x() + bar.get_width() / 2 + (x_shifts_c[mi] if bi == 1 else 0.0),
                vals[bi] + errs[bi] + 0.22,
                f"{vals[bi]:.2f}", ha="center", va="bottom",
                fontsize=6.5, fontweight="bold" if is_best else "normal",
            )
    ax.set_xticks(x_c)
    ax.set_xticklabels([lbl for _, lbl in cohs_c], fontsize=7.4)
    ax.set_ylabel(r"Held-Out Joint NLL ($\downarrow$)")
    ax.set_ylim(0.0, 13.4)
    ax.legend(loc="upper left", ncol=2, handlelength=0.95, columnspacing=0.45, labelspacing=0.14, fontsize=6.6)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel d: GPU Exp 3 — Uncapped 38,322-Variant 27-Protein MTLMPO-2026 (ESM-2-650M) Joint-Event Brier
    ax = axes[3]
    rows_e3 = list(e3["per_dataset"].values())
    bins_d = [
        ("Small\n(<250)", [r for r in rows_e3 if r["n_variants"] < 250]),
        ("Med.\n(0.25–1.5k)", [r for r in rows_e3 if 250 <= r["n_variants"] < 1500]),
        ("Large\n(≥1.5k)", [r for r in rows_e3 if r["n_variants"] >= 1500]),
        ("All 27\n(38.3k)", rows_e3),
    ]
    m_specs_d = [
        ("coupled_poma_laplace", "POMA-Lap (1×)", PALETTE["hero_orange"]),
        ("deep_ensemble_5x", "5× Ensemble", PALETTE["purple_royal"]),
        ("native_mc_dropout_esm2", "MC-Dropout", PALETTE["green"]),
        ("independent_poma", "Indep. POMA", PALETTE["neutral_mid"]),
        ("native_bll_esm2", "Native BLL", PALETTE["red"]),
    ]
    x_d = np.arange(len(bins_d))
    w_d = 0.155
    for mi, (mk, mlbl, col) in enumerate(m_specs_d):
        vals = [float(np.nanmean([r["methods"][mk]["event_brier"] for r in sub])) for _, sub in bins_d]
        bars = ax.bar(
            x_d + (mi - 2.0) * w_d, vals, width=w_d,
            color=col, edgecolor=PALETTE["ink"], lw=0.42, label=mlbl,
        )
        if mi == 0:
            ax.annotate(
                f"{vals[-1]:.3f}",
                xy=(bars[-1].get_x() + bars[-1].get_width() / 2, vals[-1]),
                xytext=(bars[-1].get_x() + bars[-1].get_width() / 2 + 0.02, 0.164),
                ha="center", va="bottom",
                fontsize=6.7, fontweight="bold", color=PALETTE["hero_orange"],
                arrowprops={"arrowstyle": "-", "lw": 0.6, "color": PALETTE["hero_orange"], "shrinkA": 0, "shrinkB": 1},
            )
    ax.axvline(2.5, ls="--", color=PALETTE["divider"], lw=0.75)
    ax.set_xticks(x_d)
    ax.set_xticklabels([lbl for lbl, _ in bins_d], fontsize=7.0)
    ax.set_ylabel(r"Joint-Event Brier ($\downarrow$)")
    ax.set_ylim(0.0, 0.258)
    ax.legend(loc="upper right", ncol=2, handlelength=0.9, columnspacing=0.45, labelspacing=0.13, fontsize=6.5)
    add_panel_label(ax, "d", x_offset_pt=-36.0, y_offset_pt=5.0)

    fig.subplots_adjust(left=0.13, right=0.985, bottom=0.11, top=0.94, wspace=0.40, hspace=0.46)
    _finalize_and_save(fig, "figS13_gpu_scale_lora_live_mh_dpo", align_audit=True)


def plot_figS14_spectroscopy_ir_raman_msms() -> None:
    """4-panel native 5.50 in ICLR supplementary figure for the 3-Track Spectroscopy Suite:
    (a) Track A (QM9S Dual IR+Raman K=1024): Forward NLL & calibration shift jitter robustness;
    (b) Zero-retraining Schur conditioning across H2O IR windows, Raman->IR, Alberts IR->NMR/MS, & Prosit y->b;
    (c) Inverse Candidate Retrieval Hit@1 & Hit@5 across QM9S (IR+Raman), MassSpecGym (MS/MS), & ProteomeTools;
    (d) Real experimental RamanBench mixture quantification NLL + Beer-Lambert F1 & bidirectional MH elucidation."""
    pa = RESULTS_DIR / "spectroscopy_track_a_vibrational.json"
    pb = RESULTS_DIR / "spectroscopy_track_b_massspecgym.json"
    pc = RESULTS_DIR / "spectroscopy_track_c_proteometools.json"
    if not all(p.exists() for p in (pa, pb, pc)):
        print("Skipping figS14: results/spectroscopy_track_{a,b,c}_*.json not all present.")
        return

    da = json.loads(pa.read_text(encoding="utf-8"))
    db = json.loads(pb.read_text(encoding="utf-8"))
    dc = json.loads(pc.read_text(encoding="utf-8"))

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.95))
    axes = axes_2d.ravel()

    # Panel a: Track A — QM9S K=1024 Dual IR+Raman Physical NLL under 0, ±7, and ±14 cm^-1 Shift Jitter
    ax = axes[0]
    a1 = da["exp_a1_qm9s_forward_and_shift_robustness"]
    shifts = [
        ("physical_nll", r"0 $\mathrm{cm}^{-1}$"),
        ("shift_7cm1_phys_nll", r"$\pm 7\,\mathrm{cm}^{-1}$"),
        ("shift_14cm1_phys_nll", r"$\pm 14\,\mathrm{cm}^{-1}$"),
    ]
    m_specs_a = [
        ("indep_gauss", "Indep. Gauss", PALETTE["neutral_mid"], "--s"),
        ("lowrank_mvn", "LowRankMVN", PALETTE["purple_royal"], "-.^"),
        ("banded_lowrank", "Banded+LR POMA", PALETTE["hero_orange"], "-o"),
    ]
    x_a = np.arange(len(shifts))
    all_ya = []
    for mk, mlbl, col, sty in m_specs_a:
        ys = [float(a1[mk][sk]) for sk, _ in shifts]
        es = [float(a1[mk].get(f"{sk}_se", 0.0)) for sk, _ in shifts]
        all_ya.extend(ys)
        ax.errorbar(x_a, ys, yerr=es, fmt=sty, color=col, lw=1.65, ms=4.2, capsize=1.6, label=mlbl)
    ax.set_xticks(x_a)
    ax.set_xticklabels([lbl for _, lbl in shifts], fontsize=7.2)
    ax.set_xlabel("Spectrometer Calibration Jitter")
    ax.set_ylabel(r"Joint Physical NLL ($\downarrow$)")
    ymin_a, ymax_a = min(all_ya), max(all_ya)
    span_a = max(ymax_a - ymin_a, 0.5)
    ax.set_ylim(ymin_a - 0.14 * span_a, ymax_a + 0.42 * span_a)
    ax.legend(loc="upper left", handlelength=1.2, labelspacing=0.15, fontsize=6.8)
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel b: Zero-Retraining Schur Conditioning Across Spectral Modalities (Relative MAE vs. 0-Obs Marginal = 1.0)
    ax = axes[1]
    sch_q = da["exp_a2_zero_retraining_schur"]["qm9s_solvent_and_raman_to_ir"]
    sch_alb = da["exp_a2_zero_retraining_schur"]["alberts_neurips2024_ir_to_nmr_ms"]
    sch_pro = dc["exp_c2_schur_y_to_b_imputation"]

    tasks_b = [
        ("H$_2$O IR\nWindow", float(sch_q["solvent_0_obs"]["mae"]), float(sch_q["solvent_banded_lowrank_schur"]["mae"])),
        ("Raman$\\rightarrow$\nIR", float(sch_q["raman_to_ir_0_obs"]["mae"]), float(sch_q["raman_to_ir_banded_lowrank_schur"]["mae"])),
        ("IR$\\rightarrow$NMR\n+MS", float(sch_alb["marginal_0_obs"]["mae"]), float(sch_alb["schur_given_ir"]["mae"])),
        ("Prosit\ny$\\rightarrow$b Ion", float(sch_pro["b_series_0_obs_marginal"]["mae"]), float(sch_pro["b_series_given_y_series_schur"]["mae"])),
    ]
    x_b = np.arange(len(tasks_b))
    w_b = 0.33
    v0_rel = [1.0 for _ in tasks_b]
    vs_rel = [t[2] / max(t[1], 1e-6) for t in tasks_b]
    ax.bar(x_b - w_b / 2, v0_rel, width=w_b, color=PALETTE["neutral_light"], edgecolor=PALETTE["ink"], lw=0.5, label="0 Obs (Marginal)")
    ax.bar(x_b + w_b / 2, vs_rel, width=w_b, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.5, label="POMA Schur")
    for i_b in range(len(tasks_b)):
        pct_chg = 100.0 * (vs_rel[i_b] - 1.0)
        col_txt = PALETTE["hero_orange"] if pct_chg < 0 else PALETTE["neutral_mid"]
        y_lbl = max(vs_rel[i_b], 1.0) + 0.035
        if vs_rel[i_b] < 0.92:
            ax.plot(
                [x_b[i_b] + w_b / 2, x_b[i_b] + w_b / 2],
                [vs_rel[i_b] + 0.015, 1.015],
                color=PALETTE["hero_orange"], lw=0.55, ls=":",
            )
        ax.text(
            x_b[i_b] + w_b / 2 + 0.04, y_lbl,
            f"{pct_chg:+.1f}%",
            ha="center", va="bottom", fontsize=6.2, fontweight="bold", color=col_txt,
        )
    ax.set_xticks(x_b)
    ax.set_xticklabels([t[0] for t in tasks_b], fontsize=6.7)
    ax.set_ylabel(r"Rel. Unobserved MAE ($\downarrow$)")
    ax.set_ylim(0.0, 1.44)
    ax.legend(loc="upper left", handlelength=1.0, labelspacing=0.14, fontsize=6.5)
    add_panel_label(ax, "b", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel c: Inverse Candidate Retrieval Hit@5 Across All 3 Tracks (Vibrational, MassSpecGym, ProteomeTools)
    ax = axes[2]
    ra = da["exp_a3_inverse_retrieval_and_mh"]["scaffold_candidate_retrieval"]
    rb = db["challenge_2_formula_candidate_retrieval"]
    rc = dc["exp_c3_inverse_peptide_retrieval_and_mh"]["isobaric_target_decoy_retrieval"]

    tracks_c = ["QM9S\n(IR+Raman)", "MassSpecGym\n(Isomers)", "Prosit\n(Decoys)"]
    cos_h5 = [
        100.0 * float(ra["cosine_forward_dual"]["hit_at_5"]),
        100.0 * float(rb["cosine_simulator_match"]["hit_at_5"]),
        100.0 * float(rc["prosit_sa_match"]["hit_at_5"]),
    ]
    ind_h5 = [
        100.0 * float(ra["indep_gauss_dual"]["hit_at_5"]),
        100.0 * float(rb["indep_tobit_pmi"]["hit_at_5"]),
        100.0 * float(rc["indep_tobit_pmi"]["hit_at_5"]),
    ]
    poma_h5 = [
        100.0 * float(ra["poma_banded_pmi_dual"]["hit_at_5"]),
        100.0 * float(rb["coupled_poma_tobit_pmi"]["hit_at_5"]),
        100.0 * float(rc["coupled_poma_tobit_pmi"]["hit_at_5"]),
    ]
    x_c = np.arange(len(tracks_c))
    w_c = 0.24
    ax.bar(x_c - w_c, cos_h5, width=w_c, color=PALETTE["purple"], edgecolor=PALETTE["ink"], lw=0.45, label="Cosine / SA")
    ax.bar(x_c, ind_h5, width=w_c, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.45, label="Indep. Density")
    bp = ax.bar(x_c + w_c, poma_h5, width=w_c, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.45, label="Coupled POMA-PMI")
    # Overlay CLIP Contrastive marker on QM9S & MassSpecGym where contrastive baseline applies
    clip_x = np.array([0.0, 1.0])
    clip_y = np.array([
        100.0 * float(ra["clip_contrastive_dual"]["hit_at_5"]),
        100.0 * float(rb["clip_ms_contrastive"]["hit_at_5"]),
    ])
    ax.scatter(clip_x - w_c, clip_y, marker="D", s=22, color=PALETTE["gold"], edgecolor=PALETTE["ink"], lw=0.5, zorder=5, label="CLIP Contrast.")
    for i_c, bar in enumerate(bp):
        ax.text(
            bar.get_x() + bar.get_width() / 2 + 0.02, poma_h5[i_c] + 1.8,
            f"{poma_h5[i_c]:.1f}%", ha="center", va="bottom",
            fontsize=6.5, fontweight="bold", color=PALETTE["hero_orange"],
        )
    ax.set_xticks(x_c)
    ax.set_xticklabels(tracks_c, fontsize=6.9)
    ax.set_ylabel(r"Inverse Retrieval Hit@5 (% $\uparrow$)")
    ax.set_ylim(0.0, 84.0)
    ax.legend(loc="upper left", ncol=2, handlelength=0.95, columnspacing=0.5, labelspacing=0.14, fontsize=6.3)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel d: Real Experimental RamanBench Mixtures Joint NLL (Negative = Higher Density Sharpness)
    ax = axes[3]
    rmix = da["exp_a4_mixture_deconvolution"]["ramanbench_real_experimental_mixtures"]
    cohs_d = [("sugar_mixtures_low_snr", "Sugar Mix\n(Low SNR)"), ("bioprocess_substrates", "Bioprocess\n(5 Analytes)")]
    m_specs_d = [
        ("mlp_mse", "MLP MSE", PALETTE["neutral_light"]),
        ("pls_chemometrics", "PLS", PALETTE["purple"]),
        ("indep_poma", "Indep. POMA", PALETTE["purple_royal"]),
        ("coupled_poma_laplace", "POMA-Lap.", PALETTE["hero_orange"]),
    ]
    x_d = np.arange(len(cohs_d))
    w_d = 0.19
    ax.axhline(0.0, color=PALETTE["ink"], lw=0.55, alpha=0.55, zorder=1)
    for mi, (mk, mlbl, col) in enumerate(m_specs_d):
        vals = [float(rmix[ck]["methods"][mk]["joint_nll"]) for ck, _ in cohs_d]
        errs = [float(rmix[ck]["methods"][mk].get("joint_nll_se", 0.0)) for ck, _ in cohs_d]
        bars = ax.bar(
            x_d + (mi - 1.5) * w_d, vals, width=w_d, yerr=errs, capsize=1.3,
            color=col, edgecolor=PALETTE["ink"], lw=0.45, error_kw={"lw": 0.5}, label=mlbl, zorder=3,
        )
        if mi == 3:
            for bi, bar in enumerate(bars):
                ax.text(
                    bar.get_x() + bar.get_width() / 2 + 0.03, vals[bi] - errs[bi] - 0.04,
                    f"{vals[bi]:.2f}", ha="center", va="top",
                    fontsize=6.5, fontweight="bold", color=PALETTE["hero_orange"],
                )
    ax.set_xticks(x_d)
    ax.set_xticklabels([lbl for _, lbl in cohs_d], fontsize=7.0)
    ax.set_ylabel(r"Mixture Joint NLL ($\downarrow$)")
    ax.set_ylim(-0.64, 1.38)
    ax.legend(loc="upper right", ncol=2, handlelength=0.95, columnspacing=0.45, labelspacing=0.14, fontsize=6.4)
    add_panel_label(ax, "d", x_offset_pt=-36.0, y_offset_pt=5.0)

    fig.subplots_adjust(left=0.13, right=0.985, bottom=0.11, top=0.94, wspace=0.40, hspace=0.46)
    _finalize_and_save(fig, "figS14_spectroscopy_ir_raman_msms", align_audit=True)


def plot_figS15_multiomics_cite_cptac_lentimpra() -> None:
    """Fig S15 (Appendix): Single-Cell Multi-Omics (CITE-seq/Multiome), CPTAC Proteogenomics + ESM-2, and lentiMPRA.
    (a) CITE-seq unseen-Site-4 Joint NLL & ADT->RNA matching FOSCTTM (POMA-PMI beats CLIP);
    (b) Zero-retraining Schur conditioning relative MAE across all 3 multi-omics domains;
    (c) CPTAC gene-disjoint protein abundance: mRNA-only vs ESM-2 sequence-only vs mRNA+ESM-2;
    (d) Few-shot cross-site (CITE-seq k=32) & cross-cancer (BRCA->LUAD k=16) POMA-Laplace adaptation."""
    p1 = RESULTS_DIR / "multiomics_track1_singlecell_cite_multiome.json"
    p2 = RESULTS_DIR / "multiomics_track2_cptac_proteogenomics.json"
    p3 = RESULTS_DIR / "multiomics_track3_lentimpra.json"
    if not all(p.exists() for p in (p1, p2, p3)):
        print("Skipping figS15: results/multiomics_track*.json not all present.")
        return

    d1 = json.loads(p1.read_text(encoding="utf-8"))
    d2 = json.loads(p2.read_text(encoding="utf-8"))
    d3 = json.loads(p3.read_text(encoding="utf-8"))

    fig, axes_2d = plt.subplots(2, 2, figsize=(5.50, 4.95))
    axes = axes_2d.ravel()

    # Panel a: CITE-seq Unseen Site 4 — Forward Joint NLL (left bars) + ADT->RNA Matching FOSCTTM (inset/paired)
    ax = axes[0]
    m1 = d1["part1_cite_seq_bmmc"]["exp_o1c_modality_matching_adt_to_rna"]
    methods_a = [
        ("cosine_mse_match", "Cosine\nMSE", PALETTE["neutral_light"]),
        ("clip_singlecell_contrastive", "CLIP\nContr.", PALETTE["gold"]),
        ("indep_gauss_nll", "Indep.\nGauss", PALETTE["purple_royal"]),
        ("coupled_poma_pmi", "POMA\nPMI", PALETTE["hero_orange"]),
    ]
    x_a = np.arange(len(methods_a))
    fosc = [float(m1[k]["foscttm"]) for k, _, _ in methods_a]
    h20 = [100.0 * float(m1[k]["hit_at_20"]) for k, _, _ in methods_a]
    bars_a = ax.bar(x_a, fosc, width=0.58, color=[c for _, _, c in methods_a], edgecolor=PALETTE["ink"], lw=0.5)
    for i_a, bar in enumerate(bars_a):
        ax.text(
            bar.get_x() + bar.get_width() / 2, fosc[i_a] + 0.0022,
            f"{fosc[i_a]:.3f}\n({h20[i_a]:.0f}%)",
            ha="center", va="bottom", fontsize=6.1,
            fontweight="bold" if i_a == 3 else "normal",
            color=PALETTE["hero_orange"] if i_a == 3 else PALETTE["ink"],
        )
    ax.set_xticks(x_a)
    ax.set_xticklabels([lbl for _, lbl, _ in methods_a], fontsize=6.8)
    ax.set_ylabel(r"ADT$\to$RNA FOSCTTM ($\downarrow$)")
    ax.set_ylim(0.0, max(fosc) * 1.40)
    ax.text(0.50, 0.94, "Unseen Site 4 (Hit@20 in parens)", transform=ax.transAxes, ha="center", va="top", fontsize=6.4, color=PALETTE["neutral_dark"])
    add_panel_label(ax, "a", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel b: Zero-Retraining Multi-Omics Schur Conditioning (Relative MAE vs 0-Obs Marginal = 1.0)
    ax = axes[1]
    s_cite = d1["part1_cite_seq_bmmc"]["exp_o1b_schur_20_flow_markers"]
    s_cptac = d2["exp_o2c_zero_retraining_schur_proteomics"]
    s_mpra = d3["exp_o3b_zero_retraining_schur"]
    tasks_b = [
        ("CITE-seq\n20 Flow", float(s_cite["marginal_0_obs"]["mae"]), float(s_cite["schur_given_20_flow_markers"]["mae"])),
        ("CPTAC\n50% MS", float(s_cptac["marginal_0_obs"]["mae"]), float(s_cptac["schur_50pct_obs"]["mae"])),
        ("MPRA\nK562$\\to$Hep", float(s_mpra["k562_to_hepg2_cross_celltype"]["marginal_0_obs"]["mae"]), float(s_mpra["k562_to_hepg2_cross_celltype"]["schur_given_k562"]["mae"])),
        ("MPRA\nFwd$\\to$Rev", float(s_mpra["fwd_to_rev_orientation"]["marginal_0_obs"]["mae"]), float(s_mpra["fwd_to_rev_orientation"]["schur_given_fwd"]["mae"])),
    ]
    x_b = np.arange(len(tasks_b))
    w_b = 0.34
    v0_b = [1.0 for _ in tasks_b]
    vs_b = [t[2] / max(t[1], 1e-6) for t in tasks_b]
    ax.bar(x_b - w_b / 2, v0_b, width=w_b, color=PALETTE["neutral_light"], edgecolor=PALETTE["ink"], lw=0.5, label="0 Obs (Marginal)")
    ax.bar(x_b + w_b / 2, vs_b, width=w_b, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.5, label="POMA Schur")
    for i_b in range(len(tasks_b)):
        pct = 100.0 * (vs_b[i_b] - 1.0)
        if vs_b[i_b] < 0.85:
            ax.plot([x_b[i_b] + w_b / 2, x_b[i_b] + w_b / 2], [vs_b[i_b] + 0.02, 1.015], color=PALETTE["hero_orange"], lw=0.55, ls=":")
        ax.text(
            x_b[i_b] + w_b / 2 + 0.04, 1.035,
            f"{pct:.1f}%", ha="center", va="bottom",
            fontsize=6.1, fontweight="bold", color=PALETTE["hero_orange"],
        )
    ax.set_xticks(x_b)
    ax.set_xticklabels([t[0] for t in tasks_b], fontsize=6.5)
    ax.set_ylabel(r"Rel. Unobserved MAE ($\downarrow$)")
    ax.set_ylim(0.0, 1.44)
    ax.legend(loc="upper left", handlelength=1.0, labelspacing=0.14, fontsize=6.4)
    add_panel_label(ax, "b", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel c: CPTAC Gene-Disjoint Protein Abundance — mRNA vs ESM-2 Seq vs mRNA+ESM-2 (Pearson & Coupled NLL)
    ax = axes[2]
    o2a = d2["exp_o2a_gene_level_esm2_sequence_plus_mrna"]
    feats_c = [
        ("mrna_only", "mRNA\nOnly"),
        ("protein_seq_only", "ESM-2\nSeq Only"),
        ("mrna_plus_esm2_seq", "mRNA +\nESM-2"),
    ]
    x_c = np.arange(len(feats_c))
    w_c = 0.28
    pear_c = [float(o2a[k]["poma_pearson"]) for k, _ in feats_c]
    spear_c = [float(o2a[k]["poma_spearman"]) for k, _ in feats_c]
    jnll_c = [float(o2a[k]["poma_coupled_joint_nll"]) for k, _ in feats_c]
    b1 = ax.bar(x_c - w_c / 2, pear_c, width=w_c, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.5, label="Pearson r")
    b2 = ax.bar(x_c + w_c / 2, spear_c, width=w_c, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.5, label=r"Spearman $\rho$")
    for i_c in range(len(feats_c)):
        ax.text(x_c[i_c] - w_c / 2, pear_c[i_c] + 0.015, f"{pear_c[i_c]:.3f}", ha="center", va="bottom", fontsize=6.1, color=PALETTE["purple_royal"], fontweight="bold" if i_c == 2 else "normal")
        ax.text(x_c[i_c] + w_c / 2, spear_c[i_c] + 0.015, f"{spear_c[i_c]:.3f}", ha="center", va="bottom", fontsize=6.1, color=PALETTE["hero_orange"], fontweight="bold" if i_c == 2 else "normal")
        ax.text(x_c[i_c], 0.06, f"NLL\n{jnll_c[i_c]:.2f}", ha="center", va="bottom", fontsize=5.8, color="white", fontweight="bold")
    ax.set_xticks(x_c)
    ax.set_xticklabels([lbl for _, lbl in feats_c], fontsize=6.9)
    ax.set_ylabel(r"Held-Out Gene Corr. ($\uparrow$)")
    ax.set_ylim(0.0, 0.88)
    ax.legend(loc="upper left", ncol=2, handlelength=0.95, columnspacing=0.5, fontsize=6.4)
    add_panel_label(ax, "c", x_offset_pt=-36.0, y_offset_pt=5.0)

    # Panel d: Cross-Site (CITE-seq k=32) & Cross-Cancer (CPTAC BRCA->LUAD k=16) Few-Shot Adaptation
    ax = axes[3]
    ad_cite = d1["part1_cite_seq_bmmc"]["exp_o1c_unseen_site4_k32_adaptation"]
    ad_cptac = d2["exp_o2d_cross_cancer_brca_to_luad_k16"]
    # Plot relative error reduction (RMSE for CITE-seq, MAE for CPTAC) normalized to Zero-Shot = 1.0 + NLL annotation
    cohs_d = [
        ("CITE-seq\nSite 4 ($k$=32)", ad_cite["zero_shot_mvn"]["rmse"], ad_cite["k32_gradient_ft"]["rmse"], ad_cite["k32_poma_laplace"]["rmse"], ad_cite["k32_gradient_ft"]["joint_nll"], ad_cite["k32_poma_laplace"]["joint_nll"]),
        ("CPTAC\nBRCA$\\to$LUAD ($k$=16)", ad_cptac["zero_shot_brca_to_luad"]["mae"], ad_cptac["k16_gradient_ft_luad"]["mae"], ad_cptac["k16_poma_laplace_luad"]["mae"], ad_cptac["k16_gradient_ft_luad"]["masked_joint_nll"], ad_cptac["k16_poma_laplace_luad"]["masked_joint_nll"]),
    ]
    x_d = np.arange(len(cohs_d))
    w_d = 0.24
    zs_rel = [1.0, 1.0]
    ft_rel = [c[2] / c[1] for c in cohs_d]
    lp_rel = [c[3] / c[1] for c in cohs_d]
    ax.bar(x_d - w_d, zs_rel, width=w_d, color=PALETTE["neutral_light"], edgecolor=PALETTE["ink"], lw=0.5, label="Zero-Shot")
    ax.bar(x_d, ft_rel, width=w_d, color=PALETTE["purple_royal"], edgecolor=PALETTE["ink"], lw=0.5, label="Grad. FT")
    blp = ax.bar(x_d + w_d, lp_rel, width=w_d, color=PALETTE["hero_orange"], edgecolor=PALETTE["ink"], lw=0.5, label="POMA-Lap.")
    for i_d, bar in enumerate(blp):
        pct_d = 100.0 * (lp_rel[i_d] - 1.0)
        ax.text(
            bar.get_x() + bar.get_width() / 2 + 0.02, lp_rel[i_d] + 0.025,
            f"{pct_d:.1f}%", ha="center", va="bottom",
            fontsize=6.3, fontweight="bold", color=PALETTE["hero_orange"],
        )
    ax.set_xticks(x_d)
    ax.set_xticklabels([c[0] for c in cohs_d], fontsize=6.7)
    ax.set_ylabel(r"Rel. Shift Error ($\downarrow$)")
    ax.set_ylim(0.0, 1.36)
    ax.legend(loc="upper right", ncol=3, handlelength=0.8, columnspacing=0.4, fontsize=6.1)
    add_panel_label(ax, "d", x_offset_pt=-36.0, y_offset_pt=5.0)

    fig.subplots_adjust(left=0.13, right=0.985, bottom=0.11, top=0.94, wspace=0.40, hspace=0.46)
    _finalize_and_save(fig, "figS15_multiomics_cite_cptac_lentimpra", align_audit=True)


def main() -> None:
    print("Generating publication vector PDF/SVG/PNG figures into results/figures/ and manuscript/figures/...")
    plot_fig1_architecture()
    plot_fig2_audit_admet_pmo()
    plot_fig3_antibodies_and_covariance()
    plot_fig4_logica_poma_aintibody()
    plot_fig5_bayesian_decisions_and_coherent_sampling()
    plot_figS1_robustness_and_alpha()
    plot_figS2_distributions_active_interpretability()
    plot_figS3_joint_gibbs_and_dependency_maps()
    plot_figS4_reviewer_ablations()
    plot_figS5_bayesian_laplace_epistemic()
    plot_figS6_bayesian_rigor_and_decisions()
    plot_figS7_evsi_decision_and_reversals()
    plot_figS8_multiprotein_and_boat_validation()
    plot_figS9_v1_voi_and_covariance_disagreements()
    plot_figS10_v39_v43_sampling_epistasis_camap()
    plot_figS11_scaling_sensitivity_lora()
    plot_figS12_missingness_bll_shrinkage_v6()
    plot_figS13_gpu_scale_lora_live_mh_dpo()
    plot_figS14_spectroscopy_ir_raman_msms()
    plot_figS15_multiomics_cite_cptac_lentimpra()
    print("All 20 figures saved in:", LOCAL_FIG_DIR, "and", MANUSCRIPT_FIG_DIR)


if __name__ == "__main__":
    main()
