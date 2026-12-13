"""Data figures for the paper (Figures 2-3), drawn from paper_arxiv/paper_numbers.json.

Figure 1 is an HTML diagram: paper_arxiv/figures/src/fig1_overview.html (render_html_figure.py).
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "paper/figures"
N = json.loads((ROOT / "paper/paper_numbers.json").read_text())

# Entity colours, fixed across figures (validated categorical slots 1-3; references in grays).
C_OURS = "#2a78d6"
C_SFT = "#1baf7a"
C_ASTRA = "#eb6834"
C_BASE = "#b9bdc4"
C_LLM = "#7b8089"
C_VAR = "#4b4f57"
INK, INK2, GRID = "#1d1f23", "#5c6068", "#e6e8ec"

plt.rcParams.update({
    "font.family": "Liberation Sans",
    "font.size": 7.5,
    "axes.titlesize": 8,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.5,
    "axes.edgecolor": "#9aa0a8",
    "axes.linewidth": 0.6,
    "axes.labelcolor": INK,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "legend.fontsize": 6.8,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "savefig.dpi": 300,
})


def style(ax, grid_axis="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis=grid_axis, color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def panel_label(ax, s, x=-0.02):
    ax.text(x, 1.04, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right", color=INK)


def fig_landscape():
    """(a) Post-training P@20 progression across all five test tracks; (b) genetic Dir-IDF-F1 by generalization group."""
    tracks = [("test_hct116_160", "HCT116"), ("ood_rpe1_full_903", "RPE1"), ("ood_jurkat_full_878", "Jurkat"),
              ("drug_unseen_full_400", "Unseen drugs"), ("drug_ood_cl_full_584", "Unseen cell lines")]
    fig = plt.figure(figsize=(6.9, 2.5))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.18, 1.0], wspace=0.34)

    # Panel (a): LLM post-training progression across all 5 full test tracks (P@20)
    ax = fig.add_subplot(gs[0])
    y = np.arange(len(tracks))[::-1]
    series = [
        ("Qwen3-4B-Instruct (ZS)", [100 * N["by_suite"][s]["qwen3_4b"]["precision_at20"] for s, _ in tracks],
         dict(marker="D", mfc="#b9bdc4", mec="#6f747d", ms=4.2, mew=0.6)),
        ("Traces-only SFT", [100 * N["by_suite"][s]["demo_sft"]["precision_at20"] for s, _ in tracks],
         dict(marker="s", mfc="white", mec="#6f747d", ms=4.5, mew=0.9)),
        ("Ripple-9B (SFT)", [100 * N["by_suite"][s]["ours_sft"]["precision_at20"] for s, _ in tracks],
         dict(marker="o", mfc=C_SFT, mec="white", ms=5.5, mew=0.5)),
        ("Ripple-9B (RL)", [100 * N["by_suite"][s]["ours"]["precision_at20"] for s, _ in tracks],
         dict(marker="o", mfc=C_OURS, mec="white", ms=6.6, mew=0.6)),
    ]
    for idx, yi in enumerate(y):
        vals = [vs[idx] for _, vs, _ in series]
        ax.plot([min(vals), max(vals)], [yi, yi], color="#d8dde5", lw=2.2, zorder=1, solid_capstyle="round")
    for lab, vs, kw in series:
        ax.plot(vs, y, ls="none", label=lab, zorder=3, **kw)
    # Direct value labels on Ripple-9B (RL)
    ours_vals = series[-1][1]
    for yi, v in zip(y, ours_vals):
        ax.text(v + 1.1, yi, f"{v:.1f}", va="center", ha="left", fontsize=6.5, fontweight="bold", color=C_OURS)
    ax.set_yticks(y, [t for _, t in tracks])
    ax.set_xlim(0, 41)
    ax.set_xlabel("Precision@20 ($\\times 100$)")
    ax.set_title("Post-training progression (LLMs)", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.23), ncol=2, columnspacing=0.9, handletextpad=0.3)
    style(ax, "x")
    ax.tick_params(axis="y", length=0)
    panel_label(ax, "a", x=-0.22)

    # Panel (b): Fair non-LLM comparison across genetic generalization groups (Dir-IDF-F1 x 100)
    ax = fig.add_subplot(gs[1])
    regs = [("id_seen", "ID-S"), ("id_unseen", "ID-U"), ("ood_cl_seen", "OOD-CL"), ("double_ood", "D-OOD")]
    meths = [
        ("global_freq_k22", "Global freq ($K{=}22$)", "#d3d6db"),
        ("scvi_k22", "scVI-Latent ($K{=}22$)", "#98a1ae"),
        ("prompt_ridge_k22", "Ridge ($K{=}22$)", "#585f6b"),
        ("ours", "Ripple-9B", C_OURS),
    ]
    Q = N["quadrant_gene"]
    x = np.arange(len(regs))
    w = 0.2
    for i, (k, lab, col) in enumerate(meths):
        vals = [100 * Q[k][r]["dir_idf_f1"] for r, _ in regs]
        ax.bar(x + (i - 1.5) * w, vals, width=w * 0.92, color=col, label=lab, edgecolor="white", linewidth=0.5)
    ax.set_xticks(x, [f"{t}\n($n$={Q['ours'][r]['n']})" for r, t in regs])
    ax.tick_params(axis="x", length=0, labelsize=6.8)
    ax.set_ylabel("Dir-IDF-F1 ($\\times 100$)")
    ax.set_title("Genetic tracks by group", loc="left")
    ax.set_ylim(0, 7.6)
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.23), ncol=2, handlelength=1.1, handletextpad=0.35, columnspacing=0.8)
    style(ax, "y")
    panel_label(ax, "b", x=-0.13)

    fig.savefig(FIG / "fig2_landscape.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig2_landscape.png", bbox_inches="tight", dpi=200)
    plt.close(fig)


def fig_training():
    g = N["val_curves"]["gene"]
    steps = [s for s, _ in g["dir_prec_at20"]]
    astra_val = N["aligned_astra"]["val_hct116_120"]["models"]["astra"]

    fig = plt.figure(figsize=(5.4, 2.15))
    gs = fig.add_gridspec(1, 2, wspace=0.32)

    ax = fig.add_subplot(gs[0])
    ax.plot(steps, [v for _, v in g["dir_prec_at20"]], color=C_OURS, lw=1.6, marker="o", ms=3.5)
    ax.axhline(astra_val["precision_at20"], color=C_ASTRA, lw=1.0, ls=(0, (4, 2)))
    ax.text(1, astra_val["precision_at20"] + 0.0015, "GPT-6.2-Astra", color=INK2, fontsize=6.5, va="bottom")
    ax.set_ylim(0.095, 0.145)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("DAPO step")
    ax.set_ylabel("Precision@20")
    ax.set_title("Validation P@20", loc="left")
    style(ax, "y")
    panel_label(ax, "a", x=-0.16)

    ax = fig.add_subplot(gs[1])
    ax.plot(steps, [v for _, v in g["dir_idf_f1"]], color=C_OURS, lw=1.6, marker="o", ms=3.5, label="Dir-IDF-F1")
    ax.plot(steps, [v for _, v in g["spec_dir_f1"]], color=C_OURS, lw=1.2, ls=(0, (3, 1.5)), marker="s", ms=3.0,
            mfc="white", label="SpecF1")
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("DAPO step")
    ax.set_ylabel("F1 score")
    ax.set_title("Validation set F1", loc="left")
    ax.legend(loc="lower right", handlelength=2.2)
    style(ax, "y")
    panel_label(ax, "b", x=-0.16)

    fig.savefig(FIG / "fig3_training.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig3_training.png", bbox_inches="tight", dpi=200)
    plt.close(fig)


def fig_splits():
    """Training / validation / test split per cell line. Above the axis: targets seen in training; below: new targets."""
    SP = N["splits"]
    C_TRAIN, C_VAL, C_TEST = "#c3cad6", "#eda100", C_OURS
    panels = [
        ("gene", "Genetic perturbations (CRISPRi)", ["HCT116", "HEK293T", "K562", "HepG2"], ["RPE1", "Jurkat"],
         "training\ntargets", "new\ntargets"),
        ("drug", "Chemical perturbations (Tahoe-100M)",
         ["A-172", "A498", "BT-474", "HCT15", "HepG2/C3A", "LOX-IMVI", "PANC-1", "SW480"], ["A549", "HT-29"],
         "242 training\ndrugs", "50 new\ndrugs"),
    ]
    fig = plt.figure(figsize=(6.9, 2.9))
    gs = fig.add_gridspec(1, 2, width_ratios=[7.2, 10], wspace=0.2)

    def lab(ax, xi, y, v, col, inside):
        if inside:
            ax.text(xi, y, f"{v}", ha="center", va="center", fontsize=5.8, color="white" if col == C_TEST else INK, zorder=5)
        else:
            ax.text(xi + 0.4, y, f"{v}", ha="left", va="center", fontsize=5.6, color=INK2, zorder=5)

    for pi, (mod, title, old, new_, up_lab, dn_lab) in enumerate(panels):
        ax = fig.add_subplot(gs[pi])
        cls = old + new_
        x = np.arange(len(cls)) + np.where(np.arange(len(cls)) >= len(old), 0.7, 0.0)
        top = max(sum(SP[mod][c].get(f"{r}|seen", 0) for r in ("train", "val", "test")) for c in cls)
        bot = max(sum(SP[mod][c].get(f"{r}|new", 0) for r in ("val", "test")) for c in cls)
        hi = top * 1.18
        lo = max(bot * 1.35, hi * 0.42)
        split_x = (x[len(old) - 1] + x[len(old)]) / 2
        x0, x1 = x[0] - 0.75, x[-1] + 0.75
        ax.fill_between([x0, split_x], -lo, hi, color="#f3f5f8", lw=0, zorder=0)
        ax.fill_between([split_x, x1], -lo, hi, color="#eaf2fc", lw=0, zorder=0)
        ax.axhline(0, color="#5c6068", lw=0.8, zorder=2)
        w = 0.62
        for xi, c in zip(x, cls):
            d = SP[mod][c]
            y = 0.0
            for role, col in (("train", C_TRAIN), ("val", C_VAL), ("test", C_TEST)):
                v = d.get(f"{role}|seen", 0)
                if v:
                    ax.bar(xi, v, bottom=y, width=w, color=col, edgecolor="white", linewidth=0.7, zorder=3)
                    lab(ax, xi, y + v / 2, v, col, v / (hi + lo) > 0.07)
                    y += v
            y = 0.0
            for role, col in (("val", C_VAL), ("test", C_TEST)):
                v = d.get(f"{role}|new", 0)
                if v:
                    ax.bar(xi, -v, bottom=-y, width=w, color=col, edgecolor="white", linewidth=0.7, zorder=3)
                    lab(ax, xi, -y - v / 2, v, col, v / (hi + lo) > 0.07)
                    y += v
        ax.set_ylim(-lo, hi)
        ax.set_xlim(x0, x1)
        ax.set_xticks(x, cls, fontsize=6.3, rotation=35, ha="right", rotation_mode="anchor")
        ax.tick_params(axis="x", length=0, pad=2)
        ax.set_yticks([0.5 * hi, -0.5 * lo], [up_lab, dn_lab], fontsize=6.4, color=INK2)
        ax.tick_params(axis="y", length=0, pad=3)
        for sp_ in ("top", "right", "left", "bottom"):
            ax.spines[sp_].set_visible(False)
        # cell-line brackets above the plot
        for (a_, b_, txt) in ((x0 + 0.1, split_x - 0.08, "training cell lines"), (split_x + 0.08, x1 - 0.1, "new cell lines")):
            ax.plot([a_, a_, b_, b_], [hi * 1.03, hi * 1.07, hi * 1.07, hi * 1.03], color=INK2, lw=0.7, clip_on=False)
            ax.text((a_ + b_) / 2, hi * 1.10, txt, ha="center", va="bottom", fontsize=6.6, color=INK2, clip_on=False)
        tag = dict(fontsize=6.6, color="#8a90a0", fontweight="bold", zorder=1)
        if mod == "gene":
            ax.text(x0 + 0.12, hi * 0.97, "ID-S", va="top", **tag)
        ax.text(x0 + 0.12, -lo * 0.97, "ID-U", va="bottom", **tag)
        ax.text(x1 - 0.12, hi * 0.97, "OOD-CL", va="top", ha="right", **tag)
        ax.text(x1 - 0.12, -lo * 0.97, "D-OOD", va="bottom", ha="right", **tag)
        ax.set_title(title, loc="left", pad=27)
        panel_label(ax, "ab"[pi], x=-0.13 if pi == 0 else -0.12)
        ax.texts[-1].set_position((-0.13 if pi == 0 else -0.12, 1.16))
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (C_TRAIN, C_VAL, C_TEST)]
    fig.legend(handles, ["Training", "Validation", "Test"], loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.1),
               handlelength=1.1, handletextpad=0.4, columnspacing=1.4)
    fig.savefig(FIG / "fig_splits.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig_splits.png", bbox_inches="tight", dpi=220)
    plt.close(fig)

if __name__ == "__main__":
    fig_landscape()
    fig_splits()
    fig_training()
    print("figures written to", FIG)
