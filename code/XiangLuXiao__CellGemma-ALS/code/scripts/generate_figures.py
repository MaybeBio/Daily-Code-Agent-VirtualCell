#!/usr/bin/env python3
"""Generate the Main and Supplementary publication figures (.pdf, .svg, .png).

Reproduces all computational panels for the Dp44mT (2.0 uM) CellGemma study from
precomputed or freshly generated Stage 1 inference outputs:
  - Main Figure (Main_Fig_Target_Concordance, Panels A-B):
      Target-genetic driver concordance and 12 shared Dp44mT cap TFEB top-25 drivers.
  - Supplementary Figure S2 (Supp_FigS2_Combined, Panels A-D):
      Pro-lysosomal effector heatmap, module efficacy scores (Dp44mT 2.0 uM vs.
      Torin-1 0.5 uM), transcriptome perturbation breadth, and 2.0 uM cross-single-cell
      baseline reproducibility QC.

All paths default to locations relative to the repository root.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT_JSON = REPO_ROOT / "results" / "cellgemma_dp44mt_results.json"
DEFAULT_FIG_DIR = REPO_ROOT / "figures"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 9.0,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.3,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "figure.dpi": 300,
    }
)


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg false discovery rate adjusted q-values."""
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order]
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / (i + 1))
        q[i] = val
        prev = val
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def parse_top25(items: list[str]) -> dict[str, float]:
    out: dict[str, float] = {}
    for item in items:
        match = re.match(r"^([A-Za-z0-9._-]+)\(([+-]?[0-9.]+)\)$", item.strip())
        if match:
            out[match.group(1)] = float(match.group(2))
    return out


def parse_up_hits(hit_list: list[str]) -> dict[str, tuple[int, int]]:
    out: dict[str, tuple[int, int]] = {}
    for item in hit_list:
        match = re.match(r"^([A-Za-z0-9._-]+)\(\+(\d+)/(\d+),rk~(\d+)\)$", item.strip())
        if match:
            out[match.group(1)] = (int(match.group(2)), int(match.group(4)))
    return out


def save_multi(fig: plt.Figure, stem: str, target_dir: Path) -> None:
    target_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        out_path = target_dir / f"{stem}.{ext}"
        fig.savefig(
            out_path,
            dpi=300 if ext == "png" else None,
            bbox_inches="tight",
            facecolor="white",
        )
    plt.close(fig)
    print(f"[Saved] {target_dir / stem}.pdf / .svg / .png")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Reproduce the Main and Supplementary figures from CellGemma Stage 1 results."
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT_JSON,
        help="Path to Stage 1 results JSON (default: results/cellgemma_dp44mt_results.json).",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=DEFAULT_FIG_DIR,
        help="Output directory for figures (default: figures/).",
    )
    parser.add_argument(
        "--include-single-panels",
        action="store_true",
        help="Also export standalone single-panel files into <figures-dir>/single_panels/.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    fig_dir: Path = args.figures_dir
    fig_dir.mkdir(parents=True, exist_ok=True)

    with open(args.input, encoding="utf-8") as fh:
        data = json.load(fh)

    conds = data["conditions"]
    g_tahoe = int(data.get("genome_size", 19720))

    # =========================================================================
    # 1. Target-Genetic Concordance Data (Main Figure A & B)
    # =========================================================================
    dp2 = conds["Dp44mT_2.0uM_neuro"]
    dp2_up25 = parse_top25(dp2["top25_consensus_up"])

    genetic_anchors = [
        ("CRISPRa_TFEB_neuro", "TFEB Activation (CRISPRa)"),
        ("CRISPRi_FLCN_neuro", "FLCN Knockdown (CRISPRi)"),
        ("CRISPRi_NR3C1_neuro", "NR3C1 Knockdown (CRISPRi)"),
        ("CRISPRa_PPARG_neuro", "PPARG Activation (CRISPRa)"),
        ("CRISPRi_MTOR_neuro", "MTOR Knockdown (CRISPRi)"),
        ("CRISPRi_KEAP1_neuro", "KEAP1 Knockdown (CRISPRi)"),
    ]

    concord_rows = []
    for cid, clean_label in genetic_anchors:
        c_up25 = parse_top25(conds[cid]["top25_consensus_up"])
        shared_up = [g for g in dp2_up25 if g in c_up25]
        k_up = len(shared_up)
        a = k_up
        b = 25 - a
        cc = 25 - a
        d_bg = g_tahoe - 25 - b
        or_up, p_up = fisher_exact([[a, b], [cc, d_bg]], alternative="greater")

        concord_rows.append(
            {
                "Genetic_Anchor": clean_label,
                "Top25_Up_Overlap_k": k_up,
                "Fisher_OR_Up": round(float(or_up), 2),
                "Raw_P_Up": float(p_up),
            }
        )

    df_concord = pd.DataFrame(concord_rows)
    df_concord["BH_FDR_q_Up"] = bh_fdr(df_concord["Raw_P_Up"].values)
    df_concord["neg_log10_q"] = -np.log10(np.maximum(df_concord["BH_FDR_q_Up"].values, 1e-35))
    df_concord = df_concord.sort_values("Raw_P_Up", ascending=True).reset_index(drop=True)

    tfeb_up25 = parse_top25(conds["CRISPRa_TFEB_neuro"]["top25_consensus_up"])
    shared_tfeb_genes = [g for g in dp2_up25 if g in tfeb_up25]
    shared_tfeb_df = (
        pd.DataFrame(
            [
                {
                    "Gene": g,
                    "Dp44mT_2uM_Score": dp2_up25[g],
                    "TFEB_CRISPRa_Score": tfeb_up25[g],
                    "Mean_Score": 0.5 * (dp2_up25[g] + tfeb_up25[g]),
                }
                for g in shared_tfeb_genes
            ]
        )
        .sort_values("Mean_Score", ascending=True)
        .reset_index(drop=True)
    )

    # =========================================================================
    # 2. Autophagy & CLEAR Effector Matrix (Supplementary Figure S2A)
    # =========================================================================
    focus_conds = [
        ("Dp44mT_2.0uM_neuro", "Dp44mT\n(2.0 μM)"),
        ("Torin1_0.5uM_neuro", "Torin-1\n(0.5 μM)"),
    ]

    lyso_auto_modules = [
        ("CLEAR Lysosome\nBiogenesis", ["PSAP", "CTSD", "GLA", "CTSL"]),
        ("Selective Autophagy\n& Proteostasis", ["SQSTM1", "OPTN", "TBK1", "GRN"]),
    ]

    def get_lyso_auto_up_status(cid: str, gene: str) -> tuple[int, int | None]:
        c = conds[cid]
        for gs_key in ("TFEB_CLEAR_LYSOSOME", "ALS_LYSO_AUTOPHAGY_AXIS"):
            hits = parse_up_hits(c["gene_set_scores"][gs_key]["up_hit_genes"])
            if gene in hits:
                return hits[gene]
        return 0, None

    lyso_genes: list[str] = []
    for _, g_list in lyso_auto_modules:
        lyso_genes.extend(g_list)

    mat_up = np.zeros((len(lyso_genes), len(focus_conds)), dtype=int)
    for i, g in enumerate(lyso_genes):
        for j, (cid, _) in enumerate(focus_conds):
            uk, _ = get_lyso_auto_up_status(cid, g)
            mat_up[i, j] = uk

    # =========================================================================
    # 3. Pro-Lysosomal Efficacy Comparison (Supplementary Figure S2B)
    # =========================================================================
    eff_summary_rows = []
    for cid, clab in [
        ("Dp44mT_2.0uM_neuro", "Dp44mT (2.0 μM)"),
        ("Torin1_0.5uM_neuro", "Torin-1 (0.5 μM)"),
    ]:
        c = conds[cid]
        gs_clear = c["gene_set_scores"]["TFEB_CLEAR_LYSOSOME"]
        gs_auto = c["gene_set_scores"]["ALS_LYSO_AUTOPHAGY_AXIS"]
        clear_score = float(gs_clear["mean_signed_rank_score"])
        auto_score = float(gs_auto["mean_signed_rank_score"])
        pro_lyso_idx = (
            0.5 * (gs_clear["repro_up_hits"] / gs_clear["set_size"])
            + 0.5 * max(0.0, clear_score + auto_score)
        )
        eff_summary_rows.append(
            {
                "Condition": clab,
                "Pro_Lysosomal_Efficacy_Index": round(pro_lyso_idx, 4),
                "TFEB_CLEAR_Module_Score": round(clear_score, 4),
                "Selective_Autophagy_Module_Score": round(auto_score, 4),
            }
        )

    df_eff = pd.DataFrame(eff_summary_rows)

    # =========================================================================
    # Panel Drawing Helpers
    # =========================================================================
    def draw_main_a(ax_a: plt.Axes) -> None:
        df_plot = df_concord.iloc[::-1].reset_index(drop=True)
        y_pos = np.arange(len(df_plot))
        colors_a = [
            "#B2182B"
            if "TFEB" in r["Genetic_Anchor"]
            else "#D6604D"
            if "FLCN" in r["Genetic_Anchor"]
            else "#4393C3"
            for _, r in df_plot.iterrows()
        ]
        ax_a.hlines(y_pos, 0, df_plot["neg_log10_q"], color=colors_a, linewidth=3.0, zorder=2)
        ax_a.scatter(
            df_plot["neg_log10_q"],
            y_pos,
            color=colors_a,
            s=75,
            zorder=3,
            edgecolors="white",
            linewidth=0.8,
        )
        ax_a.axvline(-np.log10(0.05), color="#666666", linestyle="--", linewidth=0.9, zorder=1)
        ax_a.text(-np.log10(0.05) + 0.4, 0.18, "FDR q = 0.05", color="#555555", fontsize=7.5, style="italic")

        for idx, r in df_plot.iterrows():
            q_str = f"q = {r['BH_FDR_q_Up']:.1e}" if r["BH_FDR_q_Up"] < 1e-3 else f"q = {r['BH_FDR_q_Up']:.4f}"
            annot = f" {int(r['Top25_Up_Overlap_k'])}/25  (OR={r['Fisher_OR_Up']:.0f}, {q_str})"
            ax_a.text(
                r["neg_log10_q"] + 0.6,
                idx,
                annot,
                va="center",
                ha="left",
                fontsize=7.8,
                fontweight="bold" if r["Top25_Up_Overlap_k"] >= 7 else "normal",
                color="#1A1A1A",
            )

        ax_a.set_yticks(y_pos)
        ax_a.set_yticklabels(df_plot["Genetic_Anchor"], fontsize=8.6)
        ax_a.set_xlabel(r"$-\log_{10}(\mathrm{BH\text{-}FDR}\ q)$  [Top-25 Upregulated Driver Overlap]")
        ax_a.set_xlim(0, 46.5)
        ax_a.set_ylim(-0.6, len(df_plot) - 0.35)
        ax_a.spines["top"].set_visible(False)
        ax_a.spines["right"].set_visible(False)
        ax_a.grid(axis="x", linestyle=":", alpha=0.45)
        ax_a.set_title("Dp44mT (2.0 μM) vs. Virtual Genetic Perturbations", loc="left", pad=8)

    def draw_main_b(ax_b: plt.Axes) -> None:
        y_g = np.arange(len(shared_tfeb_df))
        h = 0.36
        ax_b.barh(y_g + h / 2, shared_tfeb_df["Dp44mT_2uM_Score"], height=h, color="#B2182B", label="Dp44mT (2.0 μM)")
        ax_b.barh(y_g - h / 2, shared_tfeb_df["TFEB_CRISPRa_Score"], height=h, color="#2166AC", label="TFEB Activation")

        ax_b.set_yticks(y_g)
        ax_b.set_yticklabels(shared_tfeb_df["Gene"].tolist(), fontsize=8.5, color="#1A1A1A")
        ax_b.set_xlim(0.85, 1.03)
        ax_b.set_xlabel("Consensus Signed Rank Weight (w ∈ [-1, 1], M = 4)")
        ax_b.spines["top"].set_visible(False)
        ax_b.spines["right"].set_visible(False)
        ax_b.grid(axis="x", linestyle=":", alpha=0.45)
        ax_b.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC")
        ax_b.set_title("12 Shared Top-25 Drivers (Dp44mT 2.0 μM ∩ TFEB)", loc="left", pad=8)

    def draw_supp_s2a(ax: plt.Axes, fig_obj: plt.Figure) -> None:
        cmap_up = ListedColormap(["#F4F6F7", "#FADBD8", "#EC7063", "#CB4335", "#7B241C"])
        norm_up = BoundaryNorm(np.arange(-0.5, 5.5, 1.0), cmap_up.N)
        im = ax.imshow(mat_up, aspect="auto", cmap=cmap_up, norm=norm_up)

        ax.set_xticks(np.arange(-0.5, len(focus_conds), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(lyso_genes), 1), minor=True)
        ax.grid(which="minor", color="#D5DBDB", linestyle="-", linewidth=0.7)
        ax.tick_params(which="minor", bottom=False, left=False)

        for i in range(mat_up.shape[0]):
            for j in range(mat_up.shape[1]):
                val = mat_up[i, j]
                if val > 0:
                    txt_col = "white" if val >= 3 else "#1A1A1A"
                    ax.text(
                        j,
                        i,
                        f"+{val}/4",
                        ha="center",
                        va="center",
                        fontsize=8.4,
                        fontweight="bold" if val >= 2 else "normal",
                        color=txt_col,
                    )
                else:
                    ax.text(j, i, "0/4", ha="center", va="center", fontsize=7.6, color="#95A5A6")

        idx_cursor = 0
        for mod_idx, (mod_name, g_list) in enumerate(lyso_auto_modules):
            next_cursor = idx_cursor + len(g_list)
            if mod_idx > 0:
                ax.axhline(idx_cursor - 0.5, color="#222222", linewidth=1.3)
            mid_y = (idx_cursor + next_cursor - 1) / 2.0
            ax.text(
                -0.84,
                mid_y,
                mod_name,
                ha="right",
                va="center",
                fontsize=8.2,
                fontweight="bold",
                color="#2C3E50",
                clip_on=False,
            )
            idx_cursor = next_cursor

        rect = mpatches.Rectangle(
            (-0.5, -0.5),
            1.0,
            len(lyso_genes),
            fill=False,
            edgecolor="#99000D",
            linewidth=1.8,
            clip_on=False,
            zorder=5,
        )
        ax.add_patch(rect)

        ax.set_xticks(range(len(focus_conds)))
        ax.set_xticklabels([clab for _, clab in focus_conds], fontsize=8.9)
        ax.get_xticklabels()[0].set_fontweight("bold")
        ax.get_xticklabels()[0].set_color("#99000D")

        ax.set_yticks(range(len(lyso_genes)))
        ax.set_yticklabels(lyso_genes, fontsize=8.6, color="#1A1A1A")

        ax.set_title("Autophagy & CLEAR Effector Activation", loc="left", pad=10)
        cbar = fig_obj.colorbar(im, ax=ax, fraction=0.045, pad=0.04, ticks=[0, 1, 2, 3, 4])
        cbar.ax.set_yticklabels(["0/4", "+1/4", "+2/4", "+3/4", "+4/4"], fontsize=8.0)
        cbar.set_label("Upregulated Replicate Support", fontsize=8.3)

    def draw_supp_s2b(ax: plt.Axes) -> None:
        x_conds = np.arange(len(df_eff))
        w = 0.24

        vals_idx = df_eff["Pro_Lysosomal_Efficacy_Index"].values
        vals_clear = df_eff["TFEB_CLEAR_Module_Score"].values
        vals_auto = df_eff["Selective_Autophagy_Module_Score"].values

        b_idx = ax.bar(
            x_conds - w,
            vals_idx,
            width=w,
            color="#B2182B",
            edgecolor="#1A1A1A",
            linewidth=0.6,
            label="Composite Pro-Lysosomal Efficacy Index",
        )
        b_clr = ax.bar(
            x_conds,
            vals_clear,
            width=w,
            color="#2166AC",
            edgecolor="#1A1A1A",
            linewidth=0.6,
            label="TFEB / CLEAR Lysosome Score (n = 18)",
        )
        b_aut = ax.bar(
            x_conds + w,
            vals_auto,
            width=w,
            color="#4393C3",
            edgecolor="#1A1A1A",
            linewidth=0.6,
            label="Selective Autophagy Axis Score (n = 10)",
        )

        for bars, raw_vals in [(b_idx, vals_idx), (b_clr, vals_clear), (b_aut, vals_auto)]:
            for bar, rv in zip(bars, raw_vals):
                y_txt = max(rv, 0.0) + 0.004
                ax.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    y_txt,
                    f"{rv:.3f}",
                    ha="center",
                    va="bottom",
                    fontsize=7.8,
                    fontweight="bold" if rv > 0.04 else "normal",
                    color="#1A1A1A",
                )

        ax.axhline(0, color="#333333", linewidth=0.8)
        ax.set_xticks(x_conds)
        ax.set_xticklabels(df_eff["Condition"].tolist(), fontsize=9.0)
        ax.get_xticklabels()[0].set_fontweight("bold")
        ax.get_xticklabels()[0].set_color("#99000D")

        ax.set_xlim(-0.55, len(df_eff) - 0.45)
        ax.set_ylim(0.0, 0.180)
        ax.set_ylabel("Pro-Lysosomal & Autophagic Transcriptional Score")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", linestyle=":", alpha=0.45, zorder=0)
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.14),
            ncol=1,
            frameon=True,
            facecolor="white",
            framealpha=0.95,
            edgecolor="#CCCCCC",
            fontsize=7.9,
        )
        ax.set_title("Pro-Lysosomal Efficacy: Dp44mT (2.0 μM) vs. Torin-1 (0.5 μM)", loc="left", pad=10)

    def draw_qc_breadth(axs2a: plt.Axes) -> None:
        qc_conds_list = [
            ("Dp44mT_2.0uM_neuro", "Dp44mT (2.0 μM)"),
            ("Torin1_0.5uM_neuro", "Torin-1 (0.5 μM)"),
            ("CRISPRa_TFEB_neuro", "TFEB Activation"),
            ("CRISPRi_FLCN_neuro", "FLCN Knockdown"),
            ("CRISPRi_NR3C1_neuro", "NR3C1 Knockdown"),
            ("CRISPRa_PPARG_neuro", "PPARG Activation"),
            ("CRISPRi_MTOR_neuro", "MTOR Knockdown"),
            ("CRISPRi_KEAP1_neuro", "KEAP1 Knockdown"),
        ]
        qc_labels = [label for _, label in qc_conds_list][::-1]
        up_cnts = [conds[c]["mean_up_deg_count"] for c, _ in qc_conds_list][::-1]
        dn_cnts = [-conds[c]["mean_dn_deg_count"] for c, _ in qc_conds_list][::-1]
        y_qc = np.arange(len(qc_labels))

        axs2a.barh(y_qc, up_cnts, color="#D6604D", height=0.62, label="Upregulated residual DEGs (+GENE)")
        axs2a.barh(y_qc, dn_cnts, color="#4393C3", height=0.62, label="Downregulated residual DEGs (-GENE)")
        axs2a.axvline(0, color="#222222", linewidth=0.9)
        for idx, (u, dn) in enumerate(zip(up_cnts, dn_cnts)):
            axs2a.text(u + 28, idx, f"+{u:.0f}", va="center", ha="left", fontsize=7.6, color="#7B241C")
            axs2a.text(dn - 28, idx, f"{dn:.0f}", va="center", ha="right", fontsize=7.6, color="#1B4F72")

        axs2a.set_yticks(y_qc)
        axs2a.set_yticklabels(qc_labels, fontsize=8.4)
        axs2a.get_yticklabels()[-1].set_fontweight("bold")
        axs2a.get_yticklabels()[-1].set_color("#99000D")
        axs2a.set_xlim(-1680, 1780)
        axs2a.set_xlabel(f"Mean Predicted Residual DEGs per Replicate (M = 4, G = {g_tahoe:,})")
        axs2a.spines["top"].set_visible(False)
        axs2a.spines["right"].set_visible(False)
        axs2a.grid(axis="x", linestyle=":", alpha=0.45)
        axs2a.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.17),
            ncol=2,
            fontsize=7.6,
            frameon=True,
            facecolor="white",
        )
        axs2a.set_title("Residual Transcriptome Perturbation Breadth", loc="left", pad=8)

    def draw_qc_crosscell(axs2b: plt.Axes) -> None:
        cc_dp = data["cross_cell_robustness"]["Dp44mT_2.0uM_cell58_vs_cell0"]
        n_co = int(cc_dp["co_active_genes"])
        metrics_names = [
            f"Sign Agreement\n(|w| > 0.15, n = {n_co:,})",
            f"Signed Cosine\nSimilarity (G = {g_tahoe:,})",
            "Top-200 UP\nJaccard Overlap",
        ]
        dp_vals = [cc_dp["direction_match"], cc_dp["signed_cosine"], cc_dp["top200_up_jaccard"]]

        x_m = np.arange(len(metrics_names))
        bars = axs2b.bar(
            x_m,
            dp_vals,
            width=0.46,
            color=["#B2182B", "#D6604D", "#4393C3"],
            edgecolor="#1A1A1A",
            linewidth=0.6,
        )

        for bar in bars:
            hv = bar.get_height()
            axs2b.text(
                bar.get_x() + bar.get_width() / 2,
                hv + 0.025,
                f"{hv:.3f}",
                ha="center",
                va="bottom",
                fontsize=8.2,
                fontweight="bold",
            )

        axs2b.set_xticks(x_m)
        axs2b.set_xticklabels(metrics_names, fontsize=8.1)
        axs2b.set_ylim(0, 1.15)
        axs2b.set_ylabel("Dp44mT (2.0 μM) Cross-Cell Concordance (Cell #58 vs. #0)")
        axs2b.spines["top"].set_visible(False)
        axs2b.spines["right"].set_visible(False)
        axs2b.grid(axis="y", linestyle=":", alpha=0.45)
        axs2b.set_title("Cross-Single-Cell Baseline Reproducibility QC", loc="left", pad=8)

    # =========================================================================
    # 4. Main Figure (Panels A & B)
    # =========================================================================
    fig_main, (ax_ma, ax_mb) = plt.subplots(
        1,
        2,
        figsize=(12.6, 4.4),
        gridspec_kw={"width_ratios": [1.36, 1.0], "wspace": 0.34},
    )
    draw_main_a(ax_ma)
    draw_main_b(ax_mb)
    ax_ma.text(-0.20, 1.07, "A", transform=ax_ma.transAxes, fontsize=14.0, fontweight="bold", va="top")
    ax_mb.text(-0.20, 1.07, "B", transform=ax_mb.transAxes, fontsize=14.0, fontweight="bold", va="top")
    save_multi(fig_main, "Main_Fig_Target_Concordance", fig_dir)

    # =========================================================================
    # 5. Combined Supplementary Figure S2 (Panels A-D)
    # =========================================================================
    fig_s2 = plt.figure(figsize=(13.6, 10.2))
    gs_s2 = gridspec.GridSpec(
        2,
        2,
        figure=fig_s2,
        height_ratios=[1.08, 1.0],
        width_ratios=[1.05, 1.08],
        hspace=0.46,
        wspace=0.48,
    )
    ax_s2a = fig_s2.add_subplot(gs_s2[0, 0])
    ax_s2b = fig_s2.add_subplot(gs_s2[0, 1])
    ax_s2c = fig_s2.add_subplot(gs_s2[1, 0])
    ax_s2d = fig_s2.add_subplot(gs_s2[1, 1])

    draw_supp_s2a(ax_s2a, fig_s2)
    draw_supp_s2b(ax_s2b)
    draw_qc_breadth(ax_s2c)
    draw_qc_crosscell(ax_s2d)

    ax_s2a.text(-0.35, 1.07, "A", transform=ax_s2a.transAxes, fontsize=14.5, fontweight="bold", va="top")
    ax_s2b.text(-0.16, 1.07, "B", transform=ax_s2b.transAxes, fontsize=14.5, fontweight="bold", va="top")
    ax_s2c.text(-0.26, 1.07, "C", transform=ax_s2c.transAxes, fontsize=14.5, fontweight="bold", va="top")
    ax_s2d.text(-0.16, 1.07, "D", transform=ax_s2d.transAxes, fontsize=14.5, fontweight="bold", va="top")
    save_multi(fig_s2, "Supp_FigS2_Combined", fig_dir)

    if args.include_single_panels:
        single_dir = fig_dir / "single_panels"
        f_sa, ax_sa = plt.subplots(figsize=(4.8, 4.7))
        draw_supp_s2a(ax_sa, f_sa)
        save_multi(f_sa, "Supp_FigS2a_Effector_Heatmap", single_dir)

        f_sb, ax_sb = plt.subplots(figsize=(5.6, 4.6))
        draw_supp_s2b(ax_sb)
        save_multi(f_sb, "Supp_FigS2b_ProLysosomal_Efficacy", single_dir)

    print("Successfully generated Main Figure (A-B) and Supplementary Figure S2 (A-D).")


if __name__ == "__main__":
    main()
