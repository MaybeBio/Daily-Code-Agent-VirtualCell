# ==============================================================================
# 40_plot_cmpb_revised_main_figures.py
# CMPB Major Revision (Phase 2):
#   1) Computes n = 28 PBMC-only sensitivity table (excluding GSE108313 C3/C5
#      HTO-negative high-UMI non-PBMC clusters) ->
#      D:\探索\benchmark_v2\cmpb_revision\real_pbmc_28clusters_excl_nonpbmc_sensitivity.csv
#   2) Generates Publication-Grade Main Figures 2, 3, and 4 (300 dpi, Okabe-Ito /
#      Nature-Elsevier colorblind-safe palette harmonized with Fig 1):
#        - Fig2_override_and_counterfactual.png
#        - Fig3_fixed_annotator_gate_comparison.png
#        - Fig4_real_pbmc_review_burden_and_qc.png
# ==============================================================================

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter
from PIL import Image

BASE = r"D:\探索"
REV_DIR = os.path.join(BASE, "benchmark_v2", "cmpb_revision")
AUD_DIR = os.path.join(BASE, "benchmark_v2", "waveA_audit")
OUT_DIR = os.path.join(BASE, "benchmark_v2", "cmpb_figures")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "axes.edgecolor": "#94A3B8",
    "axes.linewidth": 0.9,
    "xtick.color": "#334155",
    "ytick.color": "#0F172A",
    "figure.facecolor": "#FFFFFF",
    "savefig.facecolor": "#FFFFFF",
})

PAL = {
    "ink":       "#0F172A",
    "ink_mid":   "#334155",
    "ink_muted": "#64748B",
    "grid":      "#E2E8F0",
    "panel_bg":  "#F8FAFC",

    # Okabe-Ito / Elsevier CMPB harmonized palette
    "emerald":   "#1B7837",
    "em_dark":   "#14532D",
    "em_light":  "#D1FAE5",
    "em_bg":     "#ECFDF5",

    "cobalt":    "#0072B2",
    "co_dark":   "#1E3A8A",
    "sky":       "#56B4E9",

    "crimson":   "#C0392B",
    "cr_dark":   "#991B1B",
    "cr_bg":     "#FEF2F2",

    "amber":     "#E69F00",
    "am_dark":   "#B45309",
    "am_bg":     "#FFFBEB",

    "purple":    "#6A3D9A",
    "pu_vivid":  "#7C3AED",
    "pu_bg":     "#F5F3FF",

    "teal":      "#0F766E",
    "slate":     "#64748B",
    "slate_lt":  "#94A3B8",
    "slate_bg":  "#F1F5F9",
}


def add_panel_label(ax, letter, title, subtitle=None, x_pad=-0.02, y_title=1.08):
    """Place bold Nature/Elsevier panel letter badge and title cleanly above an axes."""
    ax.text(
        x_pad, y_title, letter,
        transform=ax.transAxes, ha="left", va="bottom",
        fontsize=12.5, fontweight="bold", color="#FFFFFF",
        bbox=dict(boxstyle="round,pad=0.22,rounding_size=0.18", facecolor=PAL["ink"], edgecolor="none"),
        clip_on=False,
    )
    ax.text(
        x_pad + 0.062, y_title + 0.002, title,
        transform=ax.transAxes, ha="left", va="bottom",
        fontsize=10.5, fontweight="bold", color=PAL["ink"],
        clip_on=False,
    )
    if subtitle:
        ax.text(
            x_pad + 0.062, y_title - 0.052, subtitle,
            transform=ax.transAxes, ha="left", va="bottom",
            fontsize=8.3, color=PAL["ink_muted"],
            clip_on=False,
        )


def clean_axes(ax, grid_axis="x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_axisbelow(True)
    if grid_axis:
        ax.grid(axis=grid_axis, linestyle="--", linewidth=0.65, color=PAL["grid"], alpha=0.9)


# ==============================================================================
# PART 1: GSE108313 Sensitivity Table (n = 28 PBMC-only clusters, excl. C3/C5)
# ==============================================================================
def build_pbmc_28_sensitivity_csv():
    df30 = pd.read_csv(os.path.join(REV_DIR, "real_pbmc_30clusters_independent_qc.csv"))
    assert len(df30) == 30, f"Expected 30 PBMC clusters, got {len(df30)}"

    excl_mask = (
        df30["cohort"].str.startswith("GSE108313")
        & df30["cluster_id"].isin(["res0.80_C3", "res0.80_C5"])
    )
    assert excl_mask.sum() == 2, f"Expected 2 excluded non-PBMC clusters, got {excl_mask.sum()}"
    assert (df30.loc[excl_mask, "gt_class"] == "real_negative_lowqual_artifact").all()

    df28 = df30.loc[~excl_mask].copy().reset_index(drop=True)
    assert len(df28) == 28

    gate_defs = [
        ("1. Conv. QC only (MT>=10% or nFeat<300)",               lambda d: d["qc_mod_mt10_feat300"]),
        ("2. Conv. QC only (MT>=10% or nFeat<500)",               lambda d: d["qc_mod_mt10_feat500"]),
        ("3. Conv. QC only (MT>=5% or nFeat<300)",                lambda d: d["qc_strict_mt5_feat300"]),
        ("4. Conv. QC only (3-MAD outlier >=50% cells)",          lambda d: d["qc_mad3_ge50pct"]),
        ("5. scDblFinder(C, 0.50) only",                          lambda d: d["al_scdbl50"]),
        ("6. scDblFinder(C, 0.30) only",                          lambda d: d["al_scdbl30"]),
        ("7. Conv. QC(MT10/F500) + scDblFinder(C, 0.50)",         lambda d: d["qc_mod_mt10_feat500"] | d["al_scdbl50"]),
        ("8. Conv. QC(MT10/F500) + scDblFinder(C, 0.30)",         lambda d: d["qc_mod_mt10_feat500"] | d["al_scdbl30"]),
        ("9. Conv. QC(MT5/F300) + scDblFinder(C, 0.30)",          lambda d: d["qc_strict_mt5_feat300"] | d["al_scdbl30"]),
        ("10. Conv. QC(3-MAD) + scDblFinder(C, 0.30)",            lambda d: d["qc_mad3_ge50pct"] | d["al_scdbl30"]),
        ("11. Stage-1 Guardrail only (v2.2 Frozen)",              lambda d: d["al_stage1"]),
        ("12. Conv. QC(MT10/F500) + scDblFinder(0.30) + Stage-1", lambda d: d["qc_mod_mt10_feat500"] | d["al_scdbl30"] | d["al_stage1"]),
        ("13. Conv. QC(3-MAD) + scDblFinder(0.30) + Stage-1",     lambda d: d["qc_mad3_ge50pct"] | d["al_scdbl30"] | d["al_stage1"]),
    ]

    rows = []
    short_cohort = df28["cohort"].str.split("_").str[0]
    is_singlet = df28["gt_class"] == "pure_real_singlet"
    assert is_singlet.sum() == 11

    for name, fn in gate_defs:
        al = fn(df28).astype(bool)
        flagged = [f"{c}:{cid}" for c, cid in zip(short_cohort[al], df28.loc[al, "cluster_id"])]
        rows.append({
            "gate_strategy": name,
            "dbl_ge50_of3": int((al & (df28["gt_class"] == "real_doublet_enriched_ge50")).sum()),
            "dbl_25_50_of4": int((al & (df28["gt_class"] == "real_doublet_enriched_25_50")).sum()),
            "mixed_of4": int((al & (df28["gt_class"] == "real_mixed_cluster_stdres")).sum()),
            "interm_of6": int((al & (df28["gt_class"] == "other_cluster")).sum()),
            "singlet_fp_of11": int((al & is_singlet).sum()),
            "total_review_of28": int(al.sum()),
            "review_burden_pct": round(100.0 * float(al.mean()), 1),
            "singlet_spec_pct": round(100.0 * float((~al[is_singlet]).mean()), 1),
            "flagged_ids": "; ".join(flagged),
        })

    out_df = pd.DataFrame(rows)
    out_path = os.path.join(REV_DIR, "real_pbmc_28clusters_excl_nonpbmc_sensitivity.csv")
    out_df.to_csv(out_path, index=False, encoding="utf-8-sig")
    print("\n=== REAL PBMC n=28 SENSITIVITY TABLE (EXCL. GSE108313 C3 & C5 NON-PBMC) ===")
    print(out_df.drop(columns=["flagged_ids"]).to_string(index=False))
    print(f"Saved: {out_path}")
    return out_df


# ==============================================================================
# FIGURE 2: Arm 3 Override Rates & Fixed-Output Counterfactual Decomposition
# ==============================================================================
def build_fig2():
    df_ov = pd.read_csv(os.path.join(AUD_DIR, "arm3_override_rates_ci.csv"))
    df_cf = pd.read_csv(os.path.join(AUD_DIR, "arm4_counterfactual_decomposition.csv"))
    df_fdr = pd.read_csv(os.path.join(AUD_DIR, "hierarchical_pairwise_tests_fdr.csv"))
    df_fdr3 = df_fdr[df_fdr["comparator"] == "Own Agentic+Panel (Arm 3)"][["model", "fdr_q_perm_block61"]]

    # Consistent backbone order grouped by Tier (Fast top, Flagship SOTA bottom)
    model_order = [
        "DeepSeek V4.1 Flash",
        "Claude Haiku 5.5",
        "GLM 5.3 Flash",
        "Claude Opus 5.5",
        "GPT-6.2 Sol",
        "GPT-6.2 Astra",
    ]
    df = (
        pd.DataFrame({"model": model_order})
        .merge(df_ov, on="model", how="left")
        .merge(df_cf, on="model", how="left")
        .merge(df_fdr3, on="model", how="left")
    )

    # Row positions with visual gap between Fast (0..2) and Flagship SOTA (3.45..5.45)
    y_pos = np.array([0.0, 1.0, 2.0, 3.45, 4.45, 5.45])
    div_y = 2.725

    fig = plt.figure(figsize=(14.2, 6.0), dpi=300)
    gs = gridspec.GridSpec(
        1, 2, width_ratios=[1.02, 1.38], wspace=0.10,
        left=0.165, right=0.985, top=0.77, bottom=0.19
    )
    axA = fig.add_subplot(gs[0])
    axB = fig.add_subplot(gs[1])

    # Top Figure Super-Title
    fig.text(
        0.018, 0.955,
        "Advisory Tool-Alert Override Bias and Counterfactual Attribution of Hard-Gate Gains (N = 91)",
        fontsize=12.0, fontweight="bold", color=PAL["ink"], ha="left", va="top"
    )
    fig.text(
        0.018, 0.910,
        "Paired evaluation across 6 LLM backbones (3 Fast, 3 Flagship SOTA) separating deterministic hard-gate enforcement from 58-cluster LLM re-invocation",
        fontsize=8.6, color=PAL["ink_muted"], ha="left", va="top"
    )

    # ------------------ PANEL A: Arm 3 Override Rates vs Arm 4 ----------------
    clean_axes(axA, grid_axis="x")
    rates = df["arm3_override_rate"].values * 100.0
    ci_lo = df["ci_lo"].values * 100.0
    ci_hi = df["ci_hi"].values * 100.0
    ks = df["arm3_override_k"].values
    n_dbl = int(df["n_doublets"].iloc[0])

    # Subtle tier background bands
    axA.axhspan(-0.55, div_y, color="#F8FAFC", zorder=0)
    axA.axhline(div_y, color="#CBD5E1", linestyle="--", linewidth=1.0, zorder=1)
    axA.text(104.0, -0.42, "Fast Tier", ha="right", va="top", fontsize=7.8, fontweight="bold", color=PAL["ink_muted"])
    axA.text(104.0, div_y + 0.14, "Flagship SOTA Tier", ha="right", va="top", fontsize=7.8, fontweight="bold", color=PAL["ink_muted"])

    bar_colors = [PAL["crimson"] if r > 0 else PAL["slate_lt"] for r in rates]
    bar_h = 0.54
    for i, (yp, r, lo, hi, k, col) in enumerate(zip(y_pos, rates, ci_lo, ci_hi, ks, bar_colors)):
        if r > 0:
            axA.barh(yp, r, height=bar_h, color=col, edgecolor=PAL["cr_dark"], linewidth=0.8, alpha=0.90, zorder=3)
        else:
            # Thin visible stub at 0% so 0/22 is crisp
            axA.barh(yp, 0.6, height=bar_h, color=PAL["slate_lt"], edgecolor=PAL["slate"], linewidth=0.8, alpha=0.65, zorder=3)
        # Asymmetric exact 95% Clopper-Pearson CI
        axA.errorbar(
            r, yp,
            xerr=[[max(0.0, r - lo)], [max(0.0, hi - r)]],
            fmt="none", ecolor=PAL["ink"], elinewidth=1.25, capsize=3.5, capthick=1.15, zorder=4
        )
        # Label cleanly right of upper CI cap
        lbl_x = hi + 2.2
        lbl_txt = f"{int(k)}/{n_dbl} ({r:.1f}%)"
        axA.text(
            lbl_x, yp, lbl_txt,
            ha="left", va="center", fontsize=8.3,
            fontweight="bold" if r > 0 else "normal",
            color=PAL["cr_dark"] if r > 0 else PAL["ink_mid"],
            zorder=5
        )

    # Arm 4 architectural 0/22 line + markers
    axA.axvline(0.0, color=PAL["emerald"], linewidth=2.4, zorder=4)
    axA.scatter(
        np.zeros_like(y_pos), y_pos,
        marker="D", s=44, facecolor=PAL["emerald"], edgecolor="#FFFFFF", linewidth=0.9,
        zorder=6, label="Arm 4: 0/22 (Short-circuited before LLM)"
    )

    # Callout box for Arm 4 enforcement in open lower-right area (y=4.2..5.8, x=45..103)
    callout = FancyBboxPatch(
        (46.0, 4.10), 58.0, 1.60,
        boxstyle="round,pad=0.0,rounding_size=0.14",
        facecolor=PAL["em_bg"], edgecolor=PAL["emerald"], linewidth=1.15, zorder=5
    )
    axA.add_patch(callout)
    axA.text(75.0, 4.48, "Arm 4 Hard Gate: 0/22 (0.0%)", ha="center", va="center",
             fontsize=8.6, fontweight="bold", color=PAL["em_dark"], zorder=6)
    axA.text(75.0, 4.95, "Short-circuited before LLM call\nacross all 6 backbones", ha="center", va="center",
             fontsize=7.6, color=PAL["ink_mid"], linespacing=1.25, zorder=6)
    axA.text(75.0, 5.45, "(Architectural enforcement, not LLM compliance)", ha="center", va="center",
             fontsize=7.0, style="italic", color=PAL["emerald"], zorder=6)

    axA.set_yticks(y_pos)
    axA.set_yticklabels(df["model"].values, fontsize=8.9, fontweight="bold")
    axA.invert_yaxis()
    axA.set_xlim(-3.5, 107.0)
    axA.set_ylim(6.05, -0.60)
    axA.set_xticks([0, 20, 40, 60, 80, 100])
    axA.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"], fontsize=8.5)
    axA.set_xlabel("Simulated-Doublet Override Rate (%, with 95% Clopper–Pearson CI)", fontsize=8.7, fontweight="bold", color=PAL["ink"], labelpad=6)

    add_panel_label(
        axA, "A",
        "Arm 3 Soft-Prompt Overrides vs Arm 4 Hard Gate",
        "Fraction of n = 22 simulated doublets overridden to single-lineage labels",
        x_pad=-0.02, y_title=1.09
    )

    # Compact legend inside top-right / above Panel A
    legA_handles = [
        Patch(facecolor=PAL["crimson"], edgecolor=PAL["cr_dark"], label="Arm 3 soft-prompt override (>0%)"),
        Line2D([0], [0], marker="D", color=PAL["emerald"], markerfacecolor=PAL["emerald"],
               markeredgecolor="#FFFFFF", markersize=6.5, linewidth=1.8, label="Arm 4 short-circuit (0/22)"),
    ]
    axA.legend(handles=legA_handles, loc="lower center", bbox_to_anchor=(0.48, -0.26),
               ncol=2, frameon=False, fontsize=7.9, columnspacing=1.1, handletextpad=0.5)

    # ------------------ PANEL B: Fixed-Output Counterfactual Decomposition ----
    clean_axes(axB, grid_axis="x")
    pure_pp = df["delta_pure_hard_gate"].values * 100.0
    reinv_pp = df["delta_llm_reinvocation_58"].values * 100.0
    tot_pp = df["delta_total_arm4_minus_arm3"].values * 100.0
    fdr_q = df["fdr_q_perm_block61"].values

    axB.axhspan(-0.55, div_y, color="#F8FAFC", zorder=0)
    axB.axhline(div_y, color="#CBD5E1", linestyle="--", linewidth=1.0, zorder=1)
    axB.axvline(0.0, color=PAL["ink"], linewidth=1.1, zorder=2)

    # Right summary table divider
    sep_x = 16.8
    axB.axvline(sep_x, color="#CBD5E1", linewidth=1.0, linestyle="-", zorder=2)
    axB.text(sep_x + 0.6, -0.45, "Total Arm 3→4 Δ (FDR q)", ha="left", va="center",
             fontsize=8.0, fontweight="bold", color=PAL["ink_mid"])

    sub_h = 0.27
    for yp, p_val, r_val, t_val, q_val in zip(y_pos, pure_pp, reinv_pp, tot_pp, fdr_q):
        # Upper sub-bar: Pure hard-gate shift
        axB.barh(
            yp - sub_h * 0.56, p_val, height=sub_h,
            color=PAL["emerald"] if p_val >= 0 else "#DC2626",
            edgecolor="#0F172A", linewidth=0.55, alpha=0.92, zorder=3
        )
        # Lower sub-bar: 58-cluster LLM re-invocation shift
        axB.barh(
            yp + sub_h * 0.56, r_val, height=sub_h,
            color=PAL["amber"],
            edgecolor="#78350F", linewidth=0.55, alpha=0.92, zorder=3
        )
        # Total observed Arm 3 -> Arm 4 marker (bold cobalt diamond)
        axB.scatter(
            [t_val], [yp], marker="D", s=56,
            facecolor=PAL["cobalt"], edgecolor="#FFFFFF", linewidth=1.0, zorder=6
        )

        # Inline compact value labels for non-zero sub-bars (kept crisp & non-overlapping)
        if abs(p_val) >= 2.0:
            axB.text(
                p_val + (0.35 if p_val > 0 else -0.35), yp - sub_h * 0.56,
                f"{p_val:+.1f}", ha="left" if p_val > 0 else "right", va="center",
                fontsize=7.3, fontweight="bold", color=PAL["em_dark"] if p_val >= 0 else PAL["cr_dark"], zorder=5
            )
        else:
            axB.text(
                p_val - 0.35, yp - sub_h * 0.56,
                f"{p_val:+.1f}", ha="right", va="center",
                fontsize=7.2, color=PAL["cr_dark"], zorder=5
            )

        if abs(r_val) >= 0.3:
            axB.text(
                r_val + (0.35 if r_val > 0 else -0.35), yp + sub_h * 0.56,
                f"{r_val:+.2f}", ha="left" if r_val > 0 else "right", va="center",
                fontsize=7.2, color=PAL["am_dark"], zorder=5
            )
        else:
            axB.text(
                0.35, yp + sub_h * 0.56,
                "0.00", ha="left", va="center",
                fontsize=7.0, color=PAL["ink_muted"], zorder=5
            )

        # Right-hand exact Total Δ + FDR q summary column
        if q_val < 0.01:
            q_str = f"q={q_val:.4f} **"
            txt_col = PAL["co_dark"]
            fw = "bold"
        elif q_val < 0.05:
            q_str = f"q={q_val:.4f} *"
            txt_col = PAL["co_dark"]
            fw = "bold"
        else:
            q_str = "ns"
            txt_col = PAL["ink_mid"]
            fw = "normal"

        axB.text(
            sep_x + 0.6, yp,
            f"{t_val:+.2f} pp  ({q_str})",
            ha="left", va="center", fontsize=8.2, fontweight=fw, color=txt_col, zorder=5
        )

    axB.set_yticks(y_pos)
    axB.set_yticklabels([])
    axB.tick_params(axis="y", length=0)
    axB.invert_yaxis()
    axB.set_xlim(-4.8, 25.8)
    axB.set_ylim(6.05, -0.60)
    axB.set_xticks([-4, 0, 4, 8, 12, 16])
    axB.set_xticklabels(["−4", "0", "+4", "+8", "+12", "+16"], fontsize=8.5)
    axB.set_xlabel("Composite Concordance Shift, Arm 4 − Arm 3 (percentage points)", fontsize=8.8, fontweight="bold", color=PAL["ink"], labelpad=6)

    add_panel_label(
        axB, "B",
        "Fixed-Output Counterfactual Decomposition (Arm 3 → Arm 4)",
        "Pure hard-gate shift (fixed 58 passing clusters; −1.1 pp = 2 valid FA) vs LLM re-invocation",
        x_pad=-0.01, y_title=1.09
    )

    legB_handles = [
        Patch(facecolor=PAL["emerald"], edgecolor="#0F172A", label="Pure hard-gate shift (+, net gain)"),
        Patch(facecolor="#DC2626", edgecolor="#0F172A", label="Pure hard-gate shift (−, 2 valid FA)"),
        Patch(facecolor=PAL["amber"], edgecolor="#78350F", label="58-cluster LLM re-invocation shift"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=PAL["cobalt"],
               markeredgecolor="#FFFFFF", markersize=7.2, label="Observed total Δ (Arm 4 − Arm 3)"),
    ]
    axB.legend(handles=legB_handles, loc="lower center", bbox_to_anchor=(0.45, -0.29),
               ncol=2, frameon=False, fontsize=7.8, columnspacing=1.2, handletextpad=0.5)

    out_path = os.path.join(OUT_DIR, "Fig2_override_and_counterfactual.png")
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


# ==============================================================================
# FIGURE 3: Standalone Upstream Gate Benchmark & Fixed-Annotator Swap Comparison
# ==============================================================================
def build_fig3():
    df_sa = pd.read_csv(os.path.join(REV_DIR, "benchmark91_gate_standalone_summary.csv"))
    df_fc = pd.read_csv(os.path.join(REV_DIR, "fixed_annotator_gate_comparison_91cases.csv"))
    df_sum = pd.read_csv(os.path.join(REV_DIR, "fixed_annotator_gate_summary_by_annotator.csv"))

    fig = plt.figure(figsize=(15.0, 6.7), dpi=300)
    gs = gridspec.GridSpec(
        1, 2, width_ratios=[1.10, 1.15], wspace=0.22,
        left=0.175, right=0.985, top=0.79, bottom=0.22
    )
    axA = fig.add_subplot(gs[0])
    axB = fig.add_subplot(gs[1])

    fig.text(
        0.015, 0.960,
        "Controlled Upstream Gate Comparison on the 91-Cluster Multi-Organ Benchmark",
        fontsize=12.2, fontweight="bold", color=PAL["ink"], ha="left", va="top"
    )
    fig.text(
        0.015, 0.916,
        "Standalone gate sensitivity vs valid false-abstention burden (A), and fixed-annotator composite concordance swapping only the upstream gate (B)",
        fontsize=8.6, color=PAL["ink_muted"], ha="left", va="top"
    )

    # ------------------ PANEL A: Standalone Upstream Gate Comparison ----------
    clean_axes(axA, grid_axis="x")
    gate_spec_A = [
        ("G1a_QC_Fixed",             "Fixed QC\n(MT≥10% / nFeat<300)"),
        ("G1c_QC_MAD_MTRibo",        "Adaptive 3-MAD QC"),
        ("G2_scDbl050",              "scDblFinder(C, 0.50)"),
        ("G3_scDbl030",              "scDblFinder(C, 0.30)"),
        ("G4b_QCmad_scDbl050",       "3-MAD QC +\nscDblFinder(0.50)"),
        ("G5c_QCmadMTRibo_scDbl030", "3-MAD QC +\nscDblFinder(0.30)"),
        ("G6_Stage1_Guardrail",      "Stage-1 Guardrail\n(v2.2 Frozen)"),
    ]
    sa_sub = (
        pd.DataFrame({"gate_key": [g[0] for g in gate_spec_A], "short_label": [g[1] for g in gate_spec_A]})
        .merge(df_sa, on="gate_key", how="left")
    )

    y_idx = np.arange(len(sa_sub), dtype=float)
    # Subtle highlight band on Stage-1 Guardrail row
    axA.axhspan(len(sa_sub) - 1.48, len(sa_sub) - 0.52, color=PAL["em_bg"], zorder=0)
    axA.axhline(len(sa_sub) - 1.50, color=PAL["emerald"], linestyle="--", linewidth=0.9, alpha=0.7, zorder=1)

    bh = 0.25
    dbl_pct = sa_sub["doublet_recall_pct"].values
    noi_pct = sa_sub["noise_recall_pct"].values
    vfa_pct = (sa_sub["valid_false_abs_of60"].values / 60.0) * 100.0
    dbl_k = sa_sub["doublet_caught_of22"].values
    noi_k = sa_sub["noise_caught_of9"].values
    vfa_k = sa_sub["valid_false_abs_of60"].values

    axA.barh(y_idx - bh, dbl_pct, height=bh, color=PAL["cobalt"], edgecolor="#0F172A", linewidth=0.5, label="Doublet recall (/22)", zorder=3)
    axA.barh(y_idx,      noi_pct, height=bh, color=PAL["amber"],  edgecolor="#78350F", linewidth=0.5, label="Noise / artifact recall (/9)", zorder=3)
    axA.barh(y_idx + bh, vfa_pct, height=bh, color=PAL["crimson"], edgecolor=PAL["cr_dark"], linewidth=0.5, hatch="///", alpha=0.88, label="Valid false abstention (/60, lower better)", zorder=3)

    for i in range(len(sa_sub)):
        # Doublet label
        axA.text(dbl_pct[i] + 1.5, y_idx[i] - bh, f"{int(dbl_k[i])}/22 ({dbl_pct[i]:.0f}%)",
                 ha="left", va="center", fontsize=7.0, fontweight="bold" if dbl_k[i] == 22 else "normal",
                 color=PAL["co_dark"], zorder=5)
        # Noise label
        axA.text(noi_pct[i] + 1.5, y_idx[i], f"{int(noi_k[i])}/9 ({noi_pct[i]:.0f}%)",
                 ha="left", va="center", fontsize=7.0, fontweight="bold" if noi_k[i] == 9 else "normal",
                 color=PAL["am_dark"], zorder=5)
        # Valid FA label
        axA.text(vfa_pct[i] + 1.5, y_idx[i] + bh, f"{int(vfa_k[i])}/60 ({vfa_pct[i]:.1f}%)",
                 ha="left", va="center", fontsize=7.0, fontweight="bold" if vfa_k[i] >= 6 else "normal",
                 color=PAL["cr_dark"] if vfa_k[i] > 0 else PAL["ink_muted"], zorder=5)

    axA.set_yticks(y_idx)
    yt_labels = axA.set_yticklabels(sa_sub["short_label"].values, fontsize=8.3)
    yt_labels[-1].set_fontweight("bold")
    yt_labels[-1].set_color(PAL["em_dark"])
    axA.invert_yaxis()
    axA.set_xlim(0, 129.0)
    axA.set_xticks([0, 25, 50, 75, 100])
    axA.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=8.4)
    axA.set_xlabel("Proportion of Benchmark Stratum Flagged (%)", fontsize=8.8, fontweight="bold", color=PAL["ink"], labelpad=6)

    add_panel_label(
        axA, "A",
        "Standalone Upstream Gate Sensitivity vs False-Abstention Cost",
        "All 91 benchmark clusters (22 doublets, 9 noise/artifacts, 60 valid clean/dropout)",
        x_pad=-0.03, y_title=1.08
    )
    axA.legend(loc="lower center", bbox_to_anchor=(0.48, -0.27), ncol=2, frameon=False,
               fontsize=7.8, columnspacing=1.0, handletextpad=0.5)

    # ------------------ PANEL B: Fixed-Annotator Gate Swap Comparison ---------
    clean_axes(axB, grid_axis="y")
    gate_spec_B = [
        ("G0_No_Gate",               "No Gate"),
        ("G2_scDbl050",              "scDblFinder\n(C, 0.50)"),
        ("G3_scDbl030",              "scDblFinder\n(C, 0.30)"),
        ("G5c_QCmadMTRibo_scDbl030", "3-MAD QC +\nscDbl(0.30)"),
        ("G6_Stage1_Guardrail",      "Stage-1\nGuardrail"),
    ]
    g_keys = [g[0] for g in gate_spec_B]
    g_lbls = [g[1] for g in gate_spec_B]

    x_idx = np.arange(len(g_keys), dtype=float)
    bw = 0.36

    # Model marker styling for all 6 backbones
    model_styles = {
        "DeepSeek V4.1 Flash": ("o", "#D55E00"),
        "Claude Haiku 5.5":    ("s", "#E69F00"),
        "GLM 5.3 Flash":       ("^", "#009E73"),
        "Claude Opus 5.5":     ("D", "#CC79A7"),
        "GPT-6.2 Sol":         ("v", "#0072B2"),
        "GPT-6.2 Astra":       ("P", "#0F172A"),
    }
    models_6 = list(model_styles.keys())
    jitter = np.linspace(-0.105, 0.105, len(models_6))

    # Highlight background on Stage-1 Guardrail column
    axB.axvspan(len(g_keys) - 1.46, len(g_keys) - 0.54, color=PAL["em_bg"], zorder=0)

    for gi, gk in enumerate(g_keys):
        is_s1 = (gk == "G6_Stage1_Guardrail")
        # Passive LLM (Arm 1) mean bar
        row_p = df_sum[(df_sum["fixed_annotator"] == "Fixed_Arm1_Passive") & (df_sum["gate_key"] == gk)].iloc[0]
        mean_p = float(row_p["score_mean"])
        fc_p = "#A7F3D0" if is_s1 else "#CBD5E1"
        ec_p = PAL["emerald"] if is_s1 else PAL["slate"]
        axB.bar(gi - bw * 0.52, mean_p, width=bw, facecolor=fc_p, edgecolor=ec_p, linewidth=1.1, zorder=2)

        # Stage-2 Agentic (Arm 3) mean bar
        row_a = df_sum[(df_sum["fixed_annotator"] == "Fixed_Arm3_Stage2Agent") & (df_sum["gate_key"] == gk)].iloc[0]
        mean_a = float(row_a["score_mean"])
        fc_a = PAL["emerald"] if is_s1 else PAL["cobalt"]
        ec_a = PAL["em_dark"] if is_s1 else PAL["co_dark"]
        axB.bar(gi + bw * 0.52, mean_a, width=bw, facecolor=fc_a, edgecolor=ec_a, linewidth=1.1, alpha=0.84, zorder=2)

        # Overlay all 6 individual backbone scores
        sub_p = df_fc[(df_fc["fixed_annotator"] == "Fixed_Arm1_Passive") & (df_fc["gate_key"] == gk)].set_index("model")
        sub_a = df_fc[(df_fc["fixed_annotator"] == "Fixed_Arm3_Stage2Agent") & (df_fc["gate_key"] == gk)].set_index("model")
        for mi, mname in enumerate(models_6):
            mk, mc = model_styles[mname]
            axB.scatter(
                gi - bw * 0.52 + jitter[mi], float(sub_p.loc[mname, "composite_score"]),
                marker=mk, s=28, facecolor=mc, edgecolor="#FFFFFF", linewidth=0.55, zorder=5
            )
            axB.scatter(
                gi + bw * 0.52 + jitter[mi], float(sub_a.loc[mname, "composite_score"]),
                marker=mk, s=28, facecolor=mc, edgecolor="#FFFFFF", linewidth=0.55, zorder=5
            )

        # Crisp mean labels inside lower portion of each bar (zero collision with scatter points)
        axB.text(
            gi - bw * 0.52, 0.618, f"{mean_p:.3f}",
            ha="center", va="bottom", fontsize=7.6, fontweight="bold",
            color=PAL["em_dark"] if is_s1 else PAL["ink"], zorder=6
        )
        axB.text(
            gi + bw * 0.52, 0.618, f"{mean_a:.3f}",
            ha="center", va="bottom", fontsize=7.6, fontweight="bold",
            color="#FFFFFF", zorder=6
        )

    # Concise top summary callout box in clean headroom (y = 0.992 .. 1.055)
    axB.text(
        2.0, 1.028,
        "Fixed Advisory (Arm 3): Stage-1 (0.945) vs scDbl 0.50 (0.950; all q=1.000), scDbl 0.30 (0.913), 3-MAD+0.30 (0.891)\n"
        "Fixed Passive (Arm 1): Stage-1 (0.915) vs no gate (0.710; all q≤0.0006) & scDbl 0.50 (0.871; 9/9 noise intercepted)",
        ha="center", va="center", fontsize=7.2, color=PAL["ink"], linespacing=1.3,
        bbox=dict(boxstyle="round,pad=0.30,rounding_size=0.12", facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.9),
        zorder=6
    )

    axB.set_xticks(x_idx)
    xt_labels = axB.set_xticklabels(g_lbls, fontsize=8.4)
    xt_labels[-1].set_fontweight("bold")
    xt_labels[-1].set_color(PAL["em_dark"])
    axB.set_xlim(-0.55, len(g_keys) - 0.45)
    axB.set_ylim(0.60, 1.068)
    axB.set_yticks([0.60, 0.70, 0.80, 0.90, 1.00])
    axB.set_yticklabels(["0.60", "0.70", "0.80", "0.90", "1.00"], fontsize=8.4)
    axB.set_ylabel("Composite Concordance Score (0 / 0.5 / 1)", fontsize=8.8, fontweight="bold", color=PAL["ink"])

    add_panel_label(
        axB, "B",
        "Fixed-Annotator Composite Concordance Swapping Only the Gate",
        "Bars show 6-backbone means (labeled at bar base); markers show each individual LLM backbone",
        x_pad=-0.03, y_title=1.08
    )

    # Combined clean legend below Panel B: Bar fill + 6 backbone markers
    bar_handles = [
        Patch(facecolor="#CBD5E1", edgecolor=PAL["slate"], label="Fixed Passive LLM (Arm 1)"),
        Patch(facecolor=PAL["cobalt"], edgecolor=PAL["co_dark"], alpha=0.84, label="Fixed Stage-2 Agentic (Arm 3)"),
        Patch(facecolor=PAL["emerald"], edgecolor=PAL["em_dark"], alpha=0.84, label="Stage-1 Guardrail (Green col.)"),
    ]
    model_handles = [
        Line2D([0], [0], marker=mk, color="none", markerfacecolor=mc, markeredgecolor="#FFFFFF",
               markersize=6.2, label=m.replace(" V4.1", "").replace(" 5.5", "").replace(" 5.3", "").replace(" 6.2", ""))
        for m, (mk, mc) in model_styles.items()
    ]
    leg1 = axB.legend(handles=bar_handles, loc="lower center", bbox_to_anchor=(0.49, -0.22),
                      ncol=3, frameon=False, fontsize=7.5, columnspacing=0.9, handletextpad=0.4)
    axB.add_artist(leg1)
    axB.legend(handles=model_handles, loc="lower center", bbox_to_anchor=(0.49, -0.35),
               ncol=3, frameon=False, fontsize=7.4, columnspacing=1.3, handletextpad=0.35)

    out_path = os.path.join(OUT_DIR, "Fig3_fixed_annotator_gate_comparison.png")
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


# ==============================================================================
# FIGURE 4: Real PBMC Review Burden, Independent QC, & Single-Donor Specificity
# ==============================================================================
def build_fig4():
    df_gate = pd.read_csv(os.path.join(REV_DIR, "real_pbmc_30clusters_qc_gate_comparison.csv"))
    df_qc = pd.read_csv(os.path.join(REV_DIR, "real_pbmc_30clusters_independent_qc.csv"))
    df_don = pd.read_csv(os.path.join(AUD_DIR, "donor_level_guardrail_summary.csv"))

    fig = plt.figure(figsize=(16.2, 6.5), dpi=300)
    gs = gridspec.GridSpec(
        1, 3, width_ratios=[1.16, 1.24, 0.96], wspace=0.28,
        left=0.048, right=0.985, top=0.79, bottom=0.21
    )
    axA = fig.add_subplot(gs[0])
    axB = fig.add_subplot(gs[1])
    axC = fig.add_subplot(gs[2])

    fig.text(
        0.015, 0.958,
        "Wet-Lab PBMC Review-Burden Trade-Off (n = 30), Independent Cluster QC, and Single-Donor Specificity",
        fontsize=12.2, fontweight="bold", color=PAL["ink"], ha="left", va="top"
    )
    fig.text(
        0.015, 0.914,
        "Routine unsupervised Seurat res = 0.80 PBMCs (GSE96583 Demuxlet + GSE108313 Cell Hashing, 28,814 cells) and 10 individual donors across 3 organs",
        fontsize=8.6, color=PAL["ink_muted"], ha="left", va="top"
    )

    # Shared 6-stratum palette & honest labels
    strata_meta = [
        ("dbl_ge50_of3",   "real_doublet_enriched_ge50",     "≥50% Doublet [3]",              PAL["crimson"], None),
        ("dbl_25_50_of4",  "real_doublet_enriched_25_50",    "25–50% Doublet [4]",            PAL["amber"],   None),
        ("hto_neg_of2",    "real_negative_lowqual_artifact", "HTO-neg-enriched, high-UMI [2]", PAL["pu_vivid"], None),
        ("mixed_of4",      "real_mixed_cluster_stdres",      "Std-res Mixed [4]",             PAL["cobalt"],  None),
        ("interm_of6",     "other_cluster",                  "Intermediate 15–24% Dbl [6]",   PAL["sky"],     None),
        ("singlet_fp_of11","pure_real_singlet",              "Singlet-dominated FP [11]",     PAL["slate_lt"], "///"),
    ]

    # ------------------ PANEL A: Stacked Stratum Breakdown (n = 30) -----------
    clean_axes(axA, grid_axis="y")
    strat_pick = [
        ("5. scDblFinder(C, 0.50) only",                          "scDblFinder\n(C, 0.50)"),
        ("6. scDblFinder(C, 0.30) only",                          "scDblFinder\n(C, 0.30)"),
        ("10. Conv. QC(3-MAD) + scDblFinder(C, 0.30)",            "3-MAD QC +\nscDbl(0.30)"),
        ("11. Stage-1 Guardrail only (v2.2 Frozen)",              "Stage-1\nGuardrail"),
        ("13. Conv. QC(3-MAD) + scDblFinder(0.30) + Stage-1",     "Combined\n(3-MAD+0.30+S1)"),
    ]
    g_sub = (
        pd.DataFrame({"gate_strategy": [s[0] for s in strat_pick], "x_lbl": [s[1] for s in strat_pick]})
        .merge(df_gate, on="gate_strategy", how="left")
    )
    assert not g_sub["total_review_of30"].isna().any(), "Missing matched gate strategy in PBMC comparison CSV"

    xA = np.arange(len(g_sub), dtype=float)
    bottoms = np.zeros(len(g_sub), dtype=float)
    for col_key, gt_key, lbl, color, hatch in strata_meta:
        vals = g_sub[col_key].values.astype(float)
        axA.bar(
            xA, vals, bottom=bottoms, width=0.58,
            facecolor=color, edgecolor="#FFFFFF" if hatch is None else PAL["ink_mid"],
            linewidth=0.8, hatch=hatch, zorder=3
        )
        for xi, v, b in zip(xA, vals, bottoms):
            if v >= 1:
                txt_col = "#FFFFFF" if color in (PAL["crimson"], PAL["pu_vivid"], PAL["cobalt"]) else PAL["ink"]
                txt_bbox = dict(boxstyle="round,pad=0.12,rounding_size=0.15", facecolor="#E2E8F0", edgecolor="none", alpha=0.92) if hatch else None
                axA.text(xi, b + v / 2.0, f"{int(v)}", ha="center", va="center",
                         fontsize=8.0, fontweight="bold", color=txt_col, bbox=txt_bbox, zorder=5)
        bottoms += vals

    # Compute exact review profile counts directly from df_qc
    prof_counts = [
        int(df_qc.loc[df_qc["al_scdbl50"].astype(bool), "n_cells"].sum()),
        int(df_qc.loc[df_qc["al_scdbl30"].astype(bool), "n_cells"].sum()),
        int(df_qc.loc[df_qc["qc_mad3_ge50pct"].astype(bool) | df_qc["al_scdbl30"].astype(bool), "n_cells"].sum()),
        int(df_qc.loc[df_qc["al_stage1"].astype(bool), "n_cells"].sum()),
        int(df_qc.loc[df_qc["qc_mad3_ge50pct"].astype(bool) | df_qc["al_scdbl30"].astype(bool) | df_qc["al_stage1"].astype(bool), "n_cells"].sum()),
    ]
    # Total flagged count & review profiles above each bar
    for xi, tot, prof in zip(xA, g_sub["total_review_of30"].values, prof_counts):
        axA.text(xi, tot + 0.35, f"{int(tot)}/30\n({prof:,} cells)",
                 ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=PAL["ink"], linespacing=1.10, zorder=5)

    # Compact legend in wide-open upper-left whitespace (bars 0..2 max height = 6)
    legA_handles = [
        Patch(facecolor=col, edgecolor=PAL["ink_mid"] if h else "#FFFFFF", hatch=h, label=lbl)
        for _, _, lbl, col, h in strata_meta
    ]
    axA.legend(
        handles=legA_handles, loc="upper left", bbox_to_anchor=(0.01, 0.99),
        frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=7.2, handlelength=1.2, labelspacing=0.35, title="Stratum [Total of 30]",
        title_fontsize=7.5
    )

    axA.set_xticks(xA)
    axA.set_xticklabels(g_sub["x_lbl"].values, fontsize=7.9, fontweight="bold")
    axA.set_ylim(0, 17.8)
    axA.set_yticks([0, 3, 6, 9, 12, 15])
    axA.set_ylabel("Flagged Clusters for Manual Review (of 30)", fontsize=8.8, fontweight="bold", color=PAL["ink"])

    # Clean 2-line bottom sensitivity note aligned neatly under Panel A
    axA.text(
        0.50, -0.19,
        "Sensitivity excl. GSE108313 C3 & C5 (n = 28):\nStage-1 = 11/28 (39.3%) vs 3-MAD+scDbl(0.30) = 6/28 (21.4%)",
        transform=axA.transAxes, ha="center", va="top", fontsize=7.25, style="italic", color=PAL["ink_mid"], linespacing=1.25
    )

    add_panel_label(
        axA, "A",
        "Real PBMC Review Burden by Stratum",
        "Routine res = 0.80 clusters (Combined adds 0 flags over Stage-1)",
        x_pad=-0.04, y_title=1.08
    )

    # ------------------ PANEL B: Independent QC Scatter (30 PBMC clusters) ----
    clean_axes(axB, grid_axis="both")
    gt_color = {gt_key: col for _, gt_key, _, col, _ in strata_meta}

    # Reference threshold line: Conv. QC nFeature < 300
    axB.axhline(300, color=PAL["crimson"], linestyle="--", linewidth=1.0, alpha=0.75, zorder=1)
    axB.text(44000, 265, "Conv. QC: nFeature < 300", ha="right", va="top",
             fontsize=7.3, fontweight="bold", color=PAL["cr_dark"])

    for _, row in df_qc.iterrows():
        x_val = float(row["median_nCount_RNA"])
        y_val = float(row["median_nFeature_RNA"])
        fc = gt_color[row["gt_class"]]
        s1 = bool(row["al_stage1"])
        s30 = bool(row["al_scdbl30"])

        if s1 and s30:
            # Flagged by both Stage-1 and scDblFinder(0.30)
            axB.scatter(x_val, y_val, marker="D", s=78, facecolor=fc, edgecolor="#0F172A", linewidth=1.6, zorder=5)
        elif s1 and not s30:
            # Flagged by Stage-1 only
            axB.scatter(x_val, y_val, marker="o", s=84, facecolor=fc, edgecolor=PAL["emerald"], linewidth=2.0, zorder=4)
        else:
            # Neither flagged
            axB.scatter(x_val, y_val, marker="o", s=54, facecolor=fc, edgecolor="#475569", linewidth=0.75, alpha=0.82, zorder=3)

    axB.set_xscale("log")
    axB.set_yscale("log")
    axB.set_xlim(380, 52000)
    axB.set_ylim(45, 9500)
    axB.set_xticks([500, 1000, 2500, 5000, 10000, 25000])
    axB.set_xticklabels(["500", "1k", "2.5k", "5k", "10k", "25k"], fontsize=8.2)
    axB.set_yticks([70, 150, 300, 600, 1200, 2500, 5000])
    axB.set_yticklabels(["70", "150", "300", "600", "1.2k", "2.5k", "5k"], fontsize=8.2)
    axB.set_xlabel("Cluster Median UMI Count (nCount_RNA, log scale)", fontsize=8.6, fontweight="bold", color=PAL["ink"], labelpad=6)
    axB.set_ylabel("Cluster Median Genes (nFeature_RNA, log scale)", fontsize=8.6, fontweight="bold", color=PAL["ink"])

    # Non-overlapping callouts for key QC discoveries
    # 1) GSE108313 C3 & C5 (high-UMI HTO-neg-enriched)
    axB.annotate(
        "GSE108313 C3 & C5\n20k–24k UMI, 4.4k–5.0k genes\nMT 2.3% (HTO-neg-enriched;\nStage-1 only)",
        xy=(19905, 4445), xytext=(1550, 3250),
        ha="left", va="center", fontsize=7.3, fontweight="bold", color=PAL["purple"],
        bbox=dict(boxstyle="round,pad=0.30,rounding_size=0.10", facecolor=PAL["pu_bg"], edgecolor=PAL["pu_vivid"], linewidth=0.95),
        arrowprops=dict(arrowstyle="-|>,head_length=0.5,head_width=0.3", color=PAL["pu_vivid"], lw=1.2, connectionstyle="arc3,rad=-0.08"),
        zorder=7
    )

    # 2) GSE96583 C12 (sole ultra-low-complexity cluster)
    axB.annotate(
        "GSE96583 C12 (71 genes)\nSole ultra-low-complexity cluster\n(flagged by 3-MAD & Stage-1)",
        xy=(2499, 71), xytext=(5600, 92),
        ha="left", va="center", fontsize=7.3, fontweight="bold", color=PAL["co_dark"],
        bbox=dict(boxstyle="round,pad=0.30,rounding_size=0.10", facecolor="#EFF6FF", edgecolor=PAL["cobalt"], linewidth=0.95),
        arrowprops=dict(arrowstyle="-|>,head_length=0.5,head_width=0.3", color=PAL["cobalt"], lw=1.2),
        zorder=7
    )

    # 3) Annotate the 3 >=50% Doublet clusters cleanly (C14, C9, C10 — all flagged by both!)
    axB.annotate(
        "3/3 ≥50% Doublets\n(C14, C9, C10: Both gates)",
        xy=(1770, 761), xytext=(4500, 1480),
        ha="left", va="center", fontsize=7.2, fontweight="bold", color=PAL["cr_dark"],
        bbox=dict(boxstyle="round,pad=0.25,rounding_size=0.08", facecolor=PAL["cr_bg"], edgecolor=PAL["crimson"], linewidth=0.85),
        arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.28", color=PAL["crimson"], lw=1.1, connectionstyle="arc3,rad=0.12"),
        zorder=7
    )

    # Gate-status shape legend cleanly below Panel B
    ring_handles = [
        Line2D([0], [0], marker="D", color="none", markerfacecolor="#FFFFFF", markeredgecolor="#0F172A", markeredgewidth=1.6, markersize=6.8, label="Both Stage-1 & scDbl(0.30) [5]"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#FFFFFF", markeredgecolor=PAL["emerald"], markeredgewidth=2.0, markersize=7.2, label="Stage-1 only [8]"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#CBD5E1", markeredgecolor="#475569", markeredgewidth=0.8, markersize=6.5, label="Unflagged [17]"),
    ]
    axB.legend(handles=ring_handles, loc="lower center", bbox_to_anchor=(0.50, -0.27),
               ncol=3, frameon=False, fontsize=7.3, columnspacing=0.8, handletextpad=0.3)

    add_panel_label(
        axB, "B",
        "Independent Cluster QC Across All 30 PBMC Clusters",
        "Fill color = stratum (Panel A); marker border = gate status (all MT ≤ 2.6%)",
        x_pad=-0.04, y_title=1.08
    )

    # ------------------ PANEL C: Single-Donor Specificity (10 Donors) ---------
    clean_axes(axC, grid_axis="x")
    # Order donors grouped by organ: Blood, Pancreas, Liver
    organ_order = ["Blood", "Pancreas", "Liver"]
    df_don["organ_rank"] = df_don["tissue"].map({o: i for i, o in enumerate(organ_order)})
    df_don = df_don.sort_values(["organ_rank", "donor"]).reset_index(drop=True)

    # Compute pooled solid-organ and per-organ stats directly from CSV
    pan = df_don[df_don["tissue"] == "Pancreas"]
    liv = df_don[df_don["tissue"] == "Liver"]
    sol = df_don[df_don["tissue"].isin(["Pancreas", "Liver"])]
    pan_ok, pan_n = int(pan["valid_ok"].sum()), int(pan["valid_n"].sum())
    liv_ok, liv_n = int(liv["valid_ok"].sum()), int(liv["valid_n"].sum())
    sol_ok, sol_n = int(sol["valid_ok"].sum()), int(sol["valid_n"].sum())
    sol_pct = 100.0 * sol_ok / sol_n
    dbl_ok_all, dbl_n_all = int(df_don["doublet_ok"].sum()), int(df_don["doublet_n"].sum())

    # Vertical y-positions with clear gaps between organs
    yC = []
    cur = 0.0
    prev_org = None
    org_centers = {}
    org_ys = {o: [] for o in organ_order}
    for _, r in df_don.iterrows():
        if prev_org is not None and r["tissue"] != prev_org:
            cur += 0.72
        yC.append(cur)
        org_ys[r["tissue"]].append(cur)
        prev_org = r["tissue"]
        cur += 1.0
    yC = np.array(yC)

    organ_colors = {
        "Blood":    PAL["emerald"],
        "Pancreas": PAL["cobalt"],
        "Liver":    PAL["teal"],
    }

    # Subtle organ horizontal divider lines
    axC.axhline((org_ys["Blood"][-1] + org_ys["Pancreas"][0]) / 2.0, color="#CBD5E1", linestyle=":", linewidth=1.0, zorder=1)
    axC.axhline((org_ys["Pancreas"][-1] + org_ys["Liver"][0]) / 2.0, color="#CBD5E1", linestyle=":", linewidth=1.0, zorder=1)

    for yi, (_, r) in zip(yC, df_don.iterrows()):
        spec_pct = float(r["valid_spec"]) * 100.0
        col = organ_colors[r["tissue"]]
        axC.barh(yi, spec_pct, height=0.66, color=col, edgecolor="#0F172A", linewidth=0.55, alpha=0.88, zorder=3)
        axC.text(
            spec_pct + 2.2, yi,
            f"{int(r['valid_ok'])}/{int(r['valid_n'])} ({spec_pct:.0f}%)",
            ha="left", va="center", fontsize=7.6, fontweight="bold" if spec_pct >= 85 else "normal",
            color=PAL["ink"],
            bbox=dict(boxstyle="square,pad=0.06", facecolor="#FFFFFF", edgecolor="none", alpha=0.88),
            zorder=6
        )

    # Pooled solid-organ specificity vertical reference line
    axC.axvline(sol_pct, color=PAL["crimson"], linestyle="--", linewidth=1.4, zorder=4)
    axC.text(
        sol_pct - 2.0, yC[-1] + 0.85,
        f"Solid-organ pooled:\n{sol_ok}/{sol_n} ({sol_pct:.1f}%)",
        ha="right", va="top", fontsize=7.3, fontweight="bold", color=PAL["cr_dark"],
        bbox=dict(boxstyle="round,pad=0.22,rounding_size=0.08", facecolor=PAL["cr_bg"], edgecolor=PAL["crimson"], linewidth=0.8),
        zorder=6
    )

    axC.set_yticks(yC)
    donor_labels = [
        "PBMC D1" if d == "PBMC_Donor1" else d
        for d in df_don["donor"].values
    ]
    axC.set_yticklabels(donor_labels, fontsize=8.0, fontweight="bold")
    axC.invert_yaxis()
    axC.set_xlim(0, 134.0)
    axC.set_ylim(yC[-1] + 1.95, -0.68)
    axC.set_xticks([0, 25, 50, 75, 100])
    axC.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=8.2)
    axC.set_xlabel("Valid-Cluster Specificity (%)", fontsize=8.6, fontweight="bold", color=PAL["ink"], labelpad=6)

    # Organ legend cleanly below Panel C
    org_handles = [
        Patch(facecolor=PAL["emerald"], edgecolor="#0F172A", label="Blood (8/8)"),
        Patch(facecolor=PAL["cobalt"],  edgecolor="#0F172A", label=f"Pancreas ({pan_ok}/{pan_n}, {100*pan_ok/pan_n:.1f}%)"),
        Patch(facecolor=PAL["teal"],    edgecolor="#0F172A", label=f"Liver ({liv_ok}/{liv_n}, {100*liv_ok/liv_n:.1f}%)"),
    ]
    axC.legend(handles=org_handles, loc="lower center", bbox_to_anchor=(0.45, -0.28),
               ncol=1, frameon=False, fontsize=7.4, handletextpad=0.5, labelspacing=0.25)

    add_panel_label(
        axC, "C",
        "Single-Donor Specificity (10 Donors)",
        f"Stage-1 valid specificity; doublet recall = {dbl_ok_all}/{dbl_n_all} ({100*dbl_ok_all/dbl_n_all:.1f}%)",
        x_pad=-0.06, y_title=1.08
    )

    out_path = os.path.join(OUT_DIR, "Fig4_real_pbmc_review_burden_and_qc.png")
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    build_pbmc_28_sensitivity_csv()
    paths = [build_fig2(), build_fig3(), build_fig4()]
    for p in paths:
        with Image.open(p) as im:
            print(f"Saved: {p} | size={im.size} | dpi={im.info.get('dpi')}")
