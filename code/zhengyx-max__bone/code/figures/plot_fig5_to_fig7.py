#!/usr/bin/env python3
"""Render Main Figure 5 (intracellular TF/pathway gating), Main Figure 6 (whole-TME paracrine ecology & post-chemotherapy collapse), and Main Figure 7 (clinical survival across TARGET-OS and GSE21257)."""
from __future__ import annotations

import json
from pathlib import Path
import sys

from lifelines import KaplanMeierFitter
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MplPath
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import linregress, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from figures.style_bone_figures import (
    ASSET_DIR,
    BONE_ROOT,
    DATA_DIR,
    DIV_CMAP,
    MM_TO_IN,
    MY_PALETTE,
    SPRINT_OUT,
    WIDTH_MM,
    X_PLUMB_L,
    add_frameless_colorbar,
    add_panel_letter,
    add_top_cohort_brackets,
    configure_rc,
    draw_alluvial_ribbon,
    draw_block_diagonal_boxes,
    draw_ref_line,
    draw_sig_bracket,
    export_and_audit,
    make_ax,
    short_patient,
    smooth_kde_curve,
    uminus,
)


def build_fig5() -> dict:
    p1_1a = pd.read_csv(SPRINT_OUT / "osteosarcoma_discovery/intracellular_gating/probe1_monocyte_to_mac_shifts.tsv", sep="\t")
    p1_1b = pd.read_csv(SPRINT_OUT / "osteosarcoma_discovery/intracellular_gating/probe1_within_patient_tf_pathway_correlations.tsv", sep="\t")
    p4_pat = pd.read_csv(DATA_DIR / "fig4_per_patient_b5high_modules.tsv", sep="\t")
    p4_pat["coupling_group"] = np.where(
        p4_pat["stratum"] == "postchemotherapy_context",
        "Postchemo_Decoupled",
        np.where(p4_pat["raw_Spearman"] > 0, "Naive_Coupled", "Naive_Decoupled"),
    )
    reg14 = pd.read_csv(DATA_DIR / "fig5_patient21_b5high_regulators14.tsv", sep="\t")

    W, H = WIDTH_MM, 152.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    # Panel a: Paired Myeloid Differentiation Shifts (66 x 46 mm)
    add_panel_letter(fig, W, H, X_PLUMB_L, 149.5, "a")
    ax_a = make_ax(fig, W, H, 31.0, 95.5, 67.0, 46.5, mode="open_l")
    ax_a.spines["left"].set_visible(False)
    ax_a.tick_params(axis="y", length=0, pad=1.8)

    sel_a = [
        ("Complement_TissueRes_M2", "C1Q & tissue-res.", MY_PALETTE["blue"]),
        ("B5", "B5 (osteolytic-lipid)", MY_PALETTE["red"]),
        ("TF_MAF", "TF MAF", MY_PALETTE["blue"]),
        ("MHCII6", "MHC-II (6 genes)", MY_PALETTE["green"]),
        ("TF_HIF1A", "TF HIF1A", MY_PALETTE["teal"]),
        ("Efferocytosis_Receptors", "MERTK & AXL", MY_PALETTE["blue"]),
        ("Lyso_vATPase_NonA15", "V-ATPase (non-A15)", MY_PALETTE["red"]),
        ("Lipid_Uptake_Efflux_NonB5", "TREM2 & LIPA", MY_PALETTE["red"]),
    ]
    sub_a = p1_1a.set_index("feature").loc[[x[0] for x in sel_a]].reset_index()
    y_a = np.arange(len(sel_a))[::-1]
    ax_a.axvline(0.0, color="#000000", lw=0.50, zorder=4)
    for yp, (_, row), (_, lbl, col) in zip(y_a, sub_a.iterrows(), sel_a):
        dv_tam = float(row["median_delta_mac_minus_mon"])
        dv_oc = float(row["median_delta_oc_minus_mon"])
        npos = int(row["n_positive_mac_vs_mon"])
        ntot = int(row["n_patients_mac_vs_mon"])
        ax_a.barh(yp, dv_tam, height=0.64, facecolor=col, alpha=0.88, edgecolor="none", zorder=2)
        ax_a.scatter([dv_oc], [yp], s=15, facecolor=MY_PALETTE["ochre"], marker="D",
                     edgecolor=MY_PALETTE["charcoal"], linewidth=0.45, zorder=5)
        ax_a.text(2.38, yp, f"{npos}/{ntot}+", ha="right", va="center", fontsize=5.2, color="#000000")

    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels([x[1] for x in sel_a], fontsize=5.7)
    ax_a.set_xticks([-0.5, 0.0, 1.0, 2.0])
    ax_a.set_xlim(-0.55, 2.45)
    ax_a.spines["bottom"].set_bounds(-0.50, 2.00)
    ax_a.set_xlabel("Median Δ vs Monocyte", loc="left")
    leg_a = [
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["red"], edgecolor="none", label="Bar: TAM − Mono (12 pairs)"),
        Line2D([], [], ls="none", marker="D", ms=3.8, markerfacecolor=MY_PALETTE["ochre"], markeredgecolor=MY_PALETTE["charcoal"], markeredgewidth=0.45, label="OC − Mono (9 pairs)"),
    ]
    ax_a.legend(handles=leg_a, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2, fontsize=5.1, handlelength=0.8, columnspacing=0.65, borderpad=0.0)

    # Panel b: Exact 1:1 Square (49 x 49 mm) 2D Intracellular Regulator Quadrant Map
    add_panel_letter(fig, W, H, 108.5, 149.5, "b")
    ax_b = make_ax(fig, W, H, 122.0, 95.5, 49.0, 49.0, mode="closed_box")
    draw_ref_line(ax_b, 0.0, "h")
    draw_ref_line(ax_b, 0.0, "v")

    hi_map = {
        "Lyso_vATPase_NonA15": ("V-ATPase", MY_PALETTE["red"], 0.30, 0.16, "center", "bottom"),
        "Lipid_Uptake_Efflux_NonB5": ("TREM2 & LIPA", MY_PALETTE["red"], 0.31, -0.21, "center", "top"),
        "TF_NR1H3": ("NR1H3 (LXRα)", MY_PALETTE["red"], 0.21, 0.04, "left", "center"),
        "OC_Resorption_Machinery": ("CTSK & ACP5", MY_PALETTE["ochre"], 0.23, -0.05, "left", "center"),
        "TF_PPARG": ("PPARG", MY_PALETTE["red"], 0.15, -0.15, "left", "top"),
        "MHCI_Presentation": ("MHC-I", MY_PALETTE["blue"], 0.21, 0.39, "left", "center"),
        "Complement_TissueRes_M2": ("C1Q & FOLR2", MY_PALETTE["blue"], 0.13, 0.31, "left", "center"),
        "TF_CEBPD": ("CEBPD", MY_PALETTE["blue"], -0.06, 0.26, "right", "bottom"),
        "Costimulation_Tcell_Activation": ("CD80/86/40", MY_PALETTE["blue"], -0.06, 0.16, "right", "center"),
        "IFNG_Response_NonMHCII": ("IFN-γ resp.", MY_PALETTE["blue"], 0.12, 0.21, "left", "bottom"),
        "TF_EPAS1": ("EPAS1", MY_PALETTE["teal"], 0.01, -0.17, "right", "top"),
        "UPR_ER_Stress": ("UPR/ER", MY_PALETTE["teal"], -0.07, -0.12, "right", "top"),
        "Hypoxia_Glycolysis_NonGAPDH": ("Hypoxia", MY_PALETTE["teal"], -0.02, -0.24, "right", "center"),
    }
    bg_df = p1_1b[~p1_1b["feature"].isin(hi_map.keys())]
    ax_b.scatter(bg_df["median_partial_rho_AB"], bg_df["median_partial_rho_MHCII_in_B5high"],
                 s=8.5, facecolor=MY_PALETTE["light_grey"], alpha=0.72, edgecolor="none", zorder=1)
    p1_idx = p1_1b.set_index("feature")
    for fk, (lbl, col, tx, ty, ha, va) in hi_map.items():
        if fk in p1_idx.index:
            xv = float(p1_idx.loc[fk, "median_partial_rho_AB"])
            yv = float(p1_idx.loc[fk, "median_partial_rho_MHCII_in_B5high"])
            ax_b.scatter([xv], [yv], s=18, facecolor=col, edgecolor="none", zorder=4)
            ax_b.annotate(lbl, xy=(xv, yv), xytext=(tx, ty), fontsize=5.1, color="#000000", ha=ha, va=va,
                          arrowprops=dict(arrowstyle="-", lw=0.45, color="#000000", shrinkA=1.1, shrinkB=2.0), zorder=5)

    ax_b.set_xlim(-0.27, 0.47); ax_b.set_ylim(-0.29, 0.45)
    ax_b.set_xticks([-0.2, 0.0, 0.2, 0.4]); ax_b.set_yticks([-0.2, 0.0, 0.2, 0.4])
    ax_b.set_xlabel("Partial ρ with A15–B5 hardware (" + r"$\mathit{n}$" + " = 21)")
    ax_b.set_ylabel("Partial ρ with MHCII6\nin B5-high TAMs")

    # Panels c & d: Alluvial Clustered Heatmap -> Bounded Bars
    add_panel_letter(fig, W, H, X_PLUMB_L, 84.5, "c")
    add_panel_letter(fig, W, H, 90.0, 84.5, "d")

    grp_rank = {"Naive_Coupled": 0, "Naive_Decoupled": 1, "Postchemo_Decoupled": 2}
    reg_ord_pat = reg14.assign(gr=reg14["coupling_group"].map(grp_rank)).sort_values(["gr", "raw_Spearman"], ascending=[True, False]).reset_index(drop=True)

    row_specs = [
        ("MHCI_Presentation", "MHC-I (HLA-A, -B, -C)", "pos"),
        ("Complement_TissueRes_M2", "C1Q & FOLR2", "pos"),
        ("TF_STAT1", "TF STAT1", "pos"),
        ("TF_CEBPD", "TF CEBPD", "pos"),
        ("Costimulation_Tcell_Activation", "CD80, CD86 & CD40", "pos"),
        ("IFNG_Response_NonMHCII", "IFN-γ response", "pos"),
        ("TF_IRF1", "TF IRF1", "pos"),
        ("Lyso_vATPase_NonA15", "V-ATPase (non-A15)", "neu"),
        ("TF_NR1H3", "TF NR1H3 (LXRα)", "neu"),
        ("Lipid_Uptake_Efflux_NonB5", "TREM2 & LIPA", "neu"),
        ("TF_BHLHE40", "TF BHLHE40", "neg"),
        ("TF_EPAS1", "TF EPAS1 (HIF-2α)", "neg"),
        ("UPR_ER_Stress", "UPR & ER stress", "neg"),
        ("Hypoxia_Glycolysis_NonGAPDH", "Hypoxia & glycolysis", "neg"),
    ]
    n_rows = len(row_specs)
    mat_c = np.vstack([reg_ord_pat[f"prho_{rk}"].to_numpy(dtype=float) for rk, _, _ in row_specs])

    hm_x, hm_y, hm_w, hm_h = 30.5, 19.5, 48.0, 56.5
    ax_c_top = make_ax(fig, W, H, hm_x, hm_y + hm_h + 0.7, hm_w, 2.0, mode="off")
    g_col_map = {"Naive_Coupled": MY_PALETTE["red"], "Naive_Decoupled": MY_PALETTE["ochre"], "Postchemo_Decoupled": MY_PALETTE["blue"]}
    for j, r in reg_ord_pat.iterrows():
        ax_c_top.add_patch(Rectangle((j, 0), 1.0, 1.0, facecolor=g_col_map[r["coupling_group"]], edgecolor="#FFFFFF", lw=0.25))
    ax_c_top.set_xlim(0, 21); ax_c_top.set_ylim(0, 1)
    for x0_g, x1_g, glbl in [(0, 7, "Coupled"), (7, 14, "Decoupled"), (14, 21, "Post-chemo")]:
        ax_c_top.text(0.5 * (x0_g + x1_g), 1.32, glbl, ha="center", va="bottom", fontsize=5.3, color="#000000")

    ax_c = make_ax(fig, W, H, hm_x, hm_y, hm_w, hm_h, mode="frameless")
    ax_c.imshow(mat_c, cmap=DIV_CMAP, vmin=-0.55, vmax=0.55, aspect="auto", interpolation="nearest")
    ax_c.axvline(6.5, color="#FFFFFF", lw=0.8)
    ax_c.axvline(13.5, color="#FFFFFF", lw=0.8)
    draw_block_diagonal_boxes(ax_c, [(-0.5, -0.5, 21.0, 7.0), (-0.5, 6.5, 21.0, 3.0), (-0.5, 9.5, 21.0, 4.0)], lw=0.62, color="#000000")
    ax_c.set_yticks(range(n_rows))
    ax_c.set_yticklabels([r[1] for r in row_specs], fontsize=5.4)
    ax_c.set_xticks(range(21))
    ax_c.set_xticklabels([short_patient(p) for p in reg_ord_pat["patient_key"]], fontsize=4.8, rotation=55, ha="right")
    ax_c.tick_params(axis="y", length=0, pad=1.6)
    ax_c.tick_params(axis="x", length=1.3, width=0.45, pad=0.9)
    add_frameless_colorbar(fig, W, H, hm_x + 11.5, 6.8, 25.0, 1.6, title="Within-B5-high partial ρ", cmap=DIV_CMAP, vmin=-0.55, vmax=0.55, ticks=[-0.5, 0.0, 0.5], tick_labels=["−0.5", "0", "+0.5"], horizontal=True)

    lol_x, lol_y, lol_w, lol_h = 91.0, 13.5, 36.0, 65.5
    ax_d = make_ax(fig, W, H, lol_x, lol_y, lol_w, lol_h, mode="open_l")
    ax_d.spines["left"].set_visible(False)
    ax_d.set_yticks([])

    row_h_hm = hm_h / n_rows
    row_h_lol = lol_h / n_rows
    for r0, r1, rcol, ralp in [
        (0, 6, MY_PALETTE["red"], 0.17),
        (7, 9, MY_PALETTE["ochre"], 0.15),
        (10, 13, MY_PALETTE["blue"], 0.17),
    ]:
        yt0 = hm_y + hm_h - r0 * row_h_hm - 0.25
        yb0 = hm_y + hm_h - (r1 + 1) * row_h_hm + 0.25
        yt1 = lol_y + lol_h - r0 * row_h_lol - 0.35
        yb1 = lol_y + lol_h - (r1 + 1) * row_h_lol + 0.35
        draw_alluvial_ribbon(fig, W, H, hm_x + hm_w + 0.3, yb0, yt0, lol_x - 0.4, yb1, yt1, color=rcol, alpha=ralp)

    ax_d.axvline(0.0, color="#000000", lw=0.50, zorder=4)
    tier_col = {"pos": MY_PALETTE["red"], "neu": MY_PALETTE["ochre"], "neg": MY_PALETTE["blue"]}
    for ri, (rk, _, tkey) in enumerate(row_specs):
        yp = n_rows - 1 - ri
        vals = mat_c[ri, :]
        vals = vals[np.isfinite(vals)]
        med = float(np.median(vals))
        q1, q3 = np.quantile(vals, [0.25, 0.75])
        npos = int(np.sum(vals > 0))
        col = tier_col[tkey]
        ax_d.barh(yp, med, height=0.64, facecolor=col, alpha=0.86, edgecolor="none", zorder=2)
        ax_d.errorbar(med, yp, xerr=[[max(0.0, med - q1)], [max(0.0, q3 - med)]], fmt="none", color="#000000", elinewidth=0.50, capsize=1.3, capthick=0.50, zorder=5)
        ax_d.text(0.84, yp, f"{npos}/{len(vals)}+", va="center", ha="right", fontsize=5.2, color="#000000")

    ax_d.set_ylim(-0.5, n_rows - 0.5)
    ax_d.set_xlim(-0.36, 0.86)
    ax_d.set_xticks([-0.3, 0.0, 0.4])
    ax_d.spines["bottom"].set_bounds(-0.34, 0.48)
    ax_d.set_xlabel("Median ρ (Q1–Q3)", loc="left")

    # Panel e: Twin Exact 1:1 Squares (31 x 31 mm each)
    add_panel_letter(fig, W, H, 132.5, 84.5, "e")
    ax_e1 = make_ax(fig, W, H, 144.0, 48.0, 31.0, 31.0, mode="closed_box")
    ax_e2 = make_ax(fig, W, H, 144.0, 13.5, 31.0, 31.0, mode="closed_box")

    grp_defs = [
        ("Naive_Coupled", "Coupled", MY_PALETTE["red"], "o"),
        ("Naive_Decoupled", "Decoupled", MY_PALETTE["ochre"], "s"),
        ("Postchemo_Decoupled", "Post-chemo", MY_PALETTE["blue"], "^"),
    ]
    x_cp = p4_pat["raw_Spearman"].to_numpy(dtype=float)
    xg_e = np.linspace(x_cp.min() - 0.02, x_cp.max() + 0.02, 80)

    for ax_sub, ycol, ylab in [
        (ax_e1, "CXCL9_b5hi_mean", "B5-high CXCL9"),
        (ax_e2, "CD86_b5hi_mean", "B5-high CD86"),
    ]:
        yv = p4_pat[ycol].to_numpy(dtype=float)
        lr = linregress(x_cp, yv)
        yg = lr.intercept + lr.slope * xg_e
        rsd = np.sqrt(np.sum((yv - (lr.intercept + lr.slope * x_cp)) ** 2) / (len(x_cp) - 2))
        se_l = rsd * np.sqrt(1.0 / len(x_cp) + ((xg_e - x_cp.mean()) ** 2) / np.sum((x_cp - x_cp.mean()) ** 2))
        ax_sub.fill_between(xg_e, yg - se_l, yg + se_l, facecolor=MY_PALETTE["red"], alpha=0.14, edgecolor="none", zorder=1)
        ax_sub.plot(xg_e, yg, color=MY_PALETTE["red"], lw=0.80, zorder=2)

        for gkey, glbl, gcol, gmk in grp_defs:
            sub = p4_pat[p4_pat["coupling_group"] == gkey]
            ax_sub.scatter(sub["raw_Spearman"], sub[ycol], s=17, facecolor=gcol, marker=gmk,
                           edgecolor=MY_PALETTE["charcoal"], linewidth=0.45, label=glbl, zorder=4)
        draw_ref_line(ax_sub, 0.0, "v")
        rho, pv = spearmanr(x_cp, yv)
        ax_sub.text(0.04, 0.94, f"ρ=+{rho:.2f}\n" + r"$\mathit{P}$" + f"={pv:.4f}", transform=ax_sub.transAxes, va="top", ha="left", fontsize=5.2, color="#000000")
        ax_sub.set_ylabel(ylab, fontsize=5.7)
        ax_sub.set_xticks([-0.3, 0.0, 0.2])

    ax_e1.set_xticklabels([])
    ax_e1.set_yticks([0.0, 0.5, 1.0]); ax_e1.set_ylim(-0.08, 1.06)
    ax_e1.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.04, 1.03), ncol=3, fontsize=4.8, handletextpad=0.08, columnspacing=0.30, borderpad=0.0)
    ax_e2.set_yticks([0.4, 0.7, 1.0]); ax_e2.set_ylim(0.22, 1.06)
    ax_e2.set_xlabel("B5–MHCII6 ρ")

    return export_and_audit(fig, "fig5_intracellular_dual_axis_gating")


def build_fig6() -> dict:
    p2 = pd.read_csv(SPRINT_OUT / "osteosarcoma_discovery/tme_ecology/probe2_patient_tme_features.tsv", sep="\t")
    W, H = WIDTH_MM, 158.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    grp_rank = {"Naive_Coupled": 0, "Naive_Decoupled": 1, "Postchemo_Decoupled": 2}
    p2_ord = p2.assign(gr=p2["coupling_group"].map(grp_rank)).sort_values(["gr", "rho_B5_MHCII6_raw"], ascending=[True, False]).reset_index(drop=True)

    # Panel a: 21-Patient 100% Stacked Whole-TME Composition
    add_panel_letter(fig, W, H, X_PLUMB_L, 155.5, "a")
    ax_a = make_ax(fig, W, H, 14.5, 108.0, 84.0, 39.0, mode="open_l")

    other_T_NK = np.clip(p2_ord["frac_TNK"].to_numpy() - p2_ord["frac_CD8"].to_numpy(), 0.0, 1.0)
    known_sum = (
        p2_ord["frac_mes_osteo"].to_numpy()
        + p2_ord["frac_mac"].to_numpy()
        + p2_ord["frac_CD8"].to_numpy()
        + other_T_NK
        + p2_ord["frac_OC_like"].to_numpy()
        + p2_ord["frac_endo"].to_numpy()
    )
    other_rest = np.clip(1.0 - known_sum, 0.0, 1.0)

    comp_layers = [
        ("Osteoblastic & stromal", p2_ord["frac_mes_osteo"].to_numpy() * 100.0, MY_PALETTE["sand"]),
        ("Macrophages (TAM)", p2_ord["frac_mac"].to_numpy() * 100.0, MY_PALETTE["red"]),
        ("Osteoclast-like (CTSK+)", p2_ord["frac_OC_like"].to_numpy() * 100.0, MY_PALETTE["ochre"]),
        ("CD8+ T cells", p2_ord["frac_CD8"].to_numpy() * 100.0, MY_PALETTE["green"]),
        ("Other T & NK", other_T_NK * 100.0, MY_PALETTE["blue"]),
        ("Endothelial", p2_ord["frac_endo"].to_numpy() * 100.0, MY_PALETTE["purple"]),
        ("B & other", other_rest * 100.0, MY_PALETTE["light_grey"]),
    ]
    xs_a = [i + (0.65 if i >= 7 else 0.0) + (0.65 if i >= 14 else 0.0) for i in range(21)]
    bot = np.zeros(21)
    for lbl, vals, col in comp_layers:
        ax_a.bar(xs_a, vals, bottom=bot, width=0.76, facecolor=col, edgecolor="#FFFFFF", lw=0.28, label=lbl)
        bot += vals

    ax_a.set_xlim(-0.7, xs_a[-1] + 0.7)
    ax_a.set_ylim(0, 100)
    ax_a.set_yticks([0, 50, 100])
    ax_a.set_ylabel("TME cell proportion (%)")
    ax_a.set_xticks(xs_a)
    ax_a.set_xticklabels([short_patient(p) for p in p2_ord["patient_key"]], fontsize=5.0, rotation=50, ha="right")
    add_top_cohort_brackets(
        ax_a,
        [(xs_a[0], xs_a[6], "Naive Coupled (7)"), (xs_a[7], xs_a[13], "Naive Decoupled (7)"), (xs_a[14], xs_a[20], "Post-chemo (7)")],
        y_bracket=1.03, y_text=1.08, fontsize=5.6,
    )
    ax_a.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.50, -0.23), ncol=4, fontsize=5.1, handlelength=0.72, columnspacing=0.48)

    # Panel b: Paracrine Arcs + 3-Encoded Bubble Matrix
    add_panel_letter(fig, W, H, 104.0, 155.5, "b")
    sig_specs = [
        ("TME_flux_VEGFA", "TME\nVEGFA"),
        ("TME_flux_SPP1", "TME\nSPP1"),
        ("Osteo_Hypoxia_sig", "Osteo\nhypox."),
        ("frac_CD8", "CD8+\nT frac."),
        ("TME_flux_IFNG", "TME\nIFNG"),
        ("TME_flux_GZMB", "TME\nGZMB"),
        ("Mac_STAT1_IRF1", "TAM\nSTAT1"),
        ("Mac_CIITA", "TAM\nCIITA"),
        ("Mac_CXCL9_10", "TAM\nCXCL9"),
    ]
    g_names = ["Naive_Coupled", "Naive_Decoupled", "Postchemo_Decoupled"]
    g_short = ["Coupled", "Decoupled", "Post-chemo"]

    mat_b = np.zeros((3, len(sig_specs)))
    for ci, (cname, _) in enumerate(sig_specs):
        v = p2[cname].to_numpy(dtype=float)
        vz = (v - np.nanmean(v)) / max(np.nanstd(v, ddof=1), 1e-8)
        for ri, gn in enumerate(g_names):
            mat_b[ri, ci] = float(np.nanmedian(vz[p2["coupling_group"].to_numpy() == gn]))

    ax_b_arc = make_ax(fig, W, H, 117.5, 138.0, 60.5, 12.5, mode="off")
    ax_b_arc.set_xlim(-0.5, len(sig_specs) - 0.5); ax_b_arc.set_ylim(0.0, 1.15)

    def draw_quad_arc(ax_arc, x0, x1, h_peak, col, ls="-"):
        xm = 0.5 * (x0 + x1)
        verts = [(x0, 0.04), (xm, h_peak), (x1, 0.04)]
        codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3]
        ax_arc.add_patch(PathPatch(MplPath(verts, codes), facecolor="none", edgecolor=col, lw=0.70, linestyle=ls))
        ax_arc.scatter([x1], [0.06], s=8, facecolor=col, edgecolor="none", zorder=4)

    for src_i, hp in [(0, 0.96), (1, 0.78), (2, 0.60)]:
        draw_quad_arc(ax_b_arc, src_i, 7, hp, MY_PALETTE["blue"], ls="--")
    for s0, s1, hp in [(3, 4, 0.55), (4, 6, 0.65), (6, 7, 0.52), (7, 8, 0.52), (4, 7, 1.04)]:
        draw_quad_arc(ax_b_arc, s0, s1, hp, MY_PALETTE["red"], ls="-")
    ax_b_arc.text(1.0, 0.98, "Hypoxic/SPP1 brake", fontsize=5.2, color="#000000", ha="center", va="bottom")
    ax_b_arc.text(5.8, 0.98, "CD8+ T IFN-γ gate", fontsize=5.2, color="#000000", ha="center", va="bottom")

    ax_b = make_ax(fig, W, H, 117.5, 112.0, 60.5, 25.0, mode="closed_box")
    for ri in range(3):
        for ci in range(len(sig_specs)):
            val = mat_b[ri, ci]
            fc = DIV_CMAP(np.clip((val + 1.1) / 2.2, 0.0, 1.0))
            sz = 16 + 115 * np.clip(abs(val) / 1.1, 0.0, 1.0)
            ec = "#000000" if abs(val) >= 0.42 else "#D0D4D9"
            lw_b = 0.60 if abs(val) >= 0.42 else 0.35
            ax_b.scatter([ci], [2 - ri], s=sz, facecolor=fc, edgecolor=ec, linewidth=lw_b, zorder=3)

    ax_b.set_xlim(-0.55, len(sig_specs) - 0.45); ax_b.set_ylim(-0.55, 2.55)
    ax_b.set_yticks([2, 1, 0]); ax_b.set_yticklabels(g_short, fontsize=5.5)
    ax_b.set_xticks(range(len(sig_specs)))
    ax_b.set_xticklabels([s[1] for s in sig_specs], fontsize=4.9)
    ax_b.tick_params(length=1.4, width=0.50, pad=1.3)
    add_frameless_colorbar(fig, W, H, 135.5, 95.8, 24.0, 1.6, title="Group median z", cmap=DIV_CMAP, vmin=-1.1, vmax=1.1, ticks=[-1.0, 0.0, 1.0], tick_labels=["−1", "0", "+1"], horizontal=True)

    # Panel c: Cascade Collapse Ribbon
    add_panel_letter(fig, W, H, X_PLUMB_L, 90.0, "c")
    ax_c = make_ax(fig, W, H, 14.5, 48.0, 42.0, 37.0, mode="open_l")
    draw_ref_line(ax_c, 0.0, "h")

    p2_c = p2.copy()
    p2_c["log_CD8_mac"] = np.log1p(p2_c["ratio_CD8_to_mac"])
    stages = [
        ("log_CD8_mac", "CD8:\nTAM"),
        ("TME_flux_IFNG", "TME\nIFNG"),
        ("Mac_STAT1_IRF1", "TAM\nSTAT1"),
        ("Mac_CIITA", "TAM\nCIITA"),
        ("Mac_Costim_CD80_86_40", "CD80/\n86/40"),
    ]
    for sc, _ in stages:
        v = p2_c[sc].to_numpy(dtype=float)
        p2_c[sc + "_z"] = (v - np.nanmean(v)) / max(np.nanstd(v, ddof=1), 1e-8)

    xs_st = np.arange(len(stages), dtype=float)
    chemo_ciita_med = -1.2
    for gn, glbl, gcol, gmk in [
        ("Naive_Coupled", "Coupled (7)", MY_PALETTE["red"], "o"),
        ("Naive_Decoupled", "Decoupled (7)", MY_PALETTE["ochre"], "s"),
        ("Postchemo_Decoupled", "Post-chemo (7)", MY_PALETTE["blue"], "^"),
    ]:
        sub = p2_c[p2_c["coupling_group"] == gn]
        meds, q1s, q3s = [], [], []
        for sc, _ in stages:
            vals = sub[sc + "_z"].dropna().to_numpy(dtype=float)
            meds.append(float(np.median(vals)))
            q1s.append(float(np.quantile(vals, 0.25)))
            q3s.append(float(np.quantile(vals, 0.75)))
        if gn == "Postchemo_Decoupled":
            chemo_ciita_med = meds[3]
        ax_c.fill_between(xs_st, q1s, q3s, facecolor=gcol, alpha=0.14, edgecolor="none", zorder=1)
        ax_c.plot(xs_st, meds, color=gcol, marker=gmk, ms=3.5,
                  markeredgecolor=MY_PALETTE["charcoal"], markeredgewidth=0.45, lw=1.15, label=glbl, zorder=4)

    ax_c.annotate("CIITA 3.0× loss\n(" + r"$\mathit{P}$" + " = 0.0059)", xy=(3.0, chemo_ciita_med - 0.04), xytext=(1.85, -1.52),
                  fontsize=4.9, color="#000000", ha="center", va="top",
                  arrowprops=dict(arrowstyle="-|>,head_width=0.15,head_length=0.25", lw=0.48, color="#000000"))
    ax_c.set_xticks(xs_st)
    ax_c.set_xticklabels([s[1] for s in stages], fontsize=5.0)
    ax_c.set_yticks([-1.5, 0.0, 1.5])
    ax_c.set_ylim(-1.98, 1.98)
    ax_c.set_ylabel("Cascade readout (z)")
    ax_c.legend(frameon=False, loc="upper left", fontsize=4.8, handlelength=0.95, borderpad=0.04)

    # Panel d: Exact 1:1 Square (36 x 36 mm) Lower-Triangular Correlation Matrix
    add_panel_letter(fig, W, H, 61.0, 90.0, "d")
    ax_d_tri = make_ax(fig, W, H, 72.5, 49.0, 36.0, 36.0, mode="off")
    tri_cols = [
        ("rho_B5_MHCII6_adj", "B5–MHCII"),
        ("frac_CD8", "CD8+ T"),
        ("TME_flux_IFNG", "IFNG"),
        ("Mac_CIITA", "CIITA"),
        ("Osteo_Hypoxia_sig", "Hypoxia"),
        ("TME_flux_VEGFA", "VEGFA"),
        ("TME_flux_SPP1", "SPP1"),
    ]
    k_tri = len(tri_cols)
    corr_tri = np.zeros((k_tri, k_tri))
    for i in range(k_tri):
        for j in range(k_tri):
            r_ij, _ = spearmanr(p2[tri_cols[i][0]], p2[tri_cols[j][0]], nan_policy="omit")
            corr_tri[i, j] = r_ij

    for r_i in range(1, k_tri):
        for c_i in range(r_i):
            val = corr_tri[r_i, c_i]
            fc = DIV_CMAP(np.clip((val + 0.85) / 1.70, 0.0, 1.0))
            ax_d_tri.add_patch(Rectangle((c_i, k_tri - 1 - r_i), 1.0, 1.0, facecolor=fc, edgecolor="#FFFFFF", lw=0.65))
            tcol = "#FFFFFF" if abs(val) >= 0.62 else "#000000"
            ax_d_tri.text(c_i + 0.5, k_tri - 1 - r_i + 0.5, uminus(f"{val:.2f}"), ha="center", va="center", fontsize=4.5, color=tcol)

    for c_i in range(k_tri - 1):
        ax_d_tri.text(c_i + 0.5, -0.16, tri_cols[c_i][1], rotation=42, ha="right", va="top", fontsize=4.8, color="#000000")
    for r_i in range(1, k_tri):
        ax_d_tri.text(-0.14, k_tri - 1 - r_i + 0.5, tri_cols[r_i][1], ha="right", va="center", fontsize=4.8, color="#000000")
    ax_d_tri.set_xlim(-0.05, k_tri - 0.95)
    ax_d_tri.set_ylim(-0.05, k_tri - 0.95)
    ax_d_tri.set_aspect("equal")

    # Panel e: Compact Stacked Joyplot / Ridge KDE of TAM CIITA
    add_panel_letter(fig, W, H, X_PLUMB_L, 38.5, "e")
    ax_e = make_ax(fig, W, H, 18.0, 9.5, 89.5, 25.5, mode="open_l")
    ax_e.spines["left"].set_visible(False)
    ax_e.tick_params(axis="y", length=0, pad=1.6)
    draw_ref_line(ax_e, 0.0, "v")

    grid_e = np.linspace(-2.4, 2.4, 220)
    ridge_groups = [
        ("Postchemo_Decoupled", "Post-chemo (7)", MY_PALETTE["blue"], 0.0),
        ("Naive_Decoupled", "Decoupled (7)", MY_PALETTE["ochre"], 1.0),
        ("Naive_Coupled", "Coupled (7)", MY_PALETTE["red"], 2.0),
    ]
    for gn, glbl, gcol, yb in ridge_groups:
        vals_ci = p2_c.loc[p2_c["coupling_group"] == gn, "Mac_CIITA_z"].dropna().to_numpy(dtype=float)
        dens_ci = smooth_kde_curve(vals_ci, grid_e, bw=0.52) * 0.72
        ax_e.hlines(yb, -2.35, 2.35, color="#D8DCE0", lw=0.45, zorder=1)
        ax_e.fill_between(grid_e, yb, yb + dens_ci, facecolor=gcol, alpha=0.30, edgecolor="none", zorder=2)
        ax_e.plot(grid_e, yb + dens_ci, color=gcol, lw=0.85, zorder=3)
        med_ci = float(np.median(vals_ci))
        ax_e.vlines(med_ci, yb, yb + 0.72, color=gcol, lw=0.85, zorder=4)

    ax_e.set_yticks([0.28, 1.28, 2.28])
    ax_e.set_yticklabels([g[1] for g in ridge_groups], fontsize=5.2)
    ax_e.set_xticks([-2, 0, 2])
    ax_e.set_xlim(-2.4, 2.4); ax_e.set_ylim(-0.05, 2.95)
    ax_e.set_xlabel("Standardized TAM CIITA expression (z)")

    # Panel f: Bone-Niche Dual-Axis Vignette
    add_panel_letter(fig, W, H, 112.5, 90.0, "f")
    ax_f = make_ax(fig, W, H, 113.0, 9.0, 68.0, 77.5, mode="off")
    niche_path = ASSET_DIR / "bone_niche_gating_illustration.png"
    if niche_path.is_file():
        niche_img = np.asarray(Image.open(niche_path))
        ih, iw = niche_img.shape[:2]
        pad_top, pad_bot = int(ih * 0.16), int(ih * 0.16)
        canvas_img = np.full((ih + pad_top + pad_bot, iw, 3), 255, dtype=np.uint8)
        canvas_img[pad_top:pad_top + ih, :, :] = niche_img[..., :3]
        ax_f.imshow(canvas_img)
        ch, cw = canvas_img.shape[:2]
    else:
        cw, ch = 680, 775
    ax_f.set_xlim(0, cw); ax_f.set_ylim(ch, 0)

    ax_f.text(cw * 0.24, ch * 0.01, "Osteolytic resorption front\nCTSK+ OC + lipid/V-ATPase", ha="center", va="top", fontsize=5.0, color="#000000")
    ax_f.text(cw * 0.25, ch * 0.90, "Axis 1: Conserved A15–B5\nLXRα & PPARγ (21/21+)", ha="center", va="top", fontsize=5.0, color="#000000")
    ax_f.text(cw * 0.76, ch * 0.01, "Coupled TAM (Axis 2 ON)\nCD8+ T IFN-γ → CIITA, MHC-II", ha="center", va="top", fontsize=5.0, color="#000000")
    ax_f.text(cw * 0.76, ch * 0.90, "Decoupled TAM (Axis 2 OFF)\nVEGFA/SPP1 & chemo loss", ha="center", va="top", fontsize=5.0, color="#000000")

    ax_f.annotate("", xy=(cw * 0.58, ch * 0.34), xytext=(cw * 0.48, ch * 0.46),
                  arrowprops=dict(arrowstyle="-|>,head_width=0.20,head_length=0.32", lw=0.60, color=MY_PALETTE["red"]))
    ax_f.annotate("", xy=(cw * 0.59, ch * 0.66), xytext=(cw * 0.48, ch * 0.54),
                  arrowprops=dict(arrowstyle="-|>,head_width=0.20,head_length=0.32", lw=0.60, color=MY_PALETTE["blue"]))
    ax_f.text(cw * 0.52, ch * 0.50, "90.3°", fontsize=5.2, color="#000000", ha="left", va="center")

    return export_and_audit(fig, "fig6_bone_tme_ecology_and_chemo_collapse")


def build_fig7() -> dict:
    p4_t = pd.read_csv(SPRINT_OUT / "spatial_and_clinical/clinical_survival/probe4b_target_patient_scores.tsv", sep="\t")
    p4_g = pd.read_csv(SPRINT_OUT / "spatial_and_clinical/clinical_survival/probe4b_gse21257_patient_scores.tsv", sep="\t")

    W, H = WIDTH_MM, 162.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    # Panel a: 137-Patient 5-Track Clinical Dual-Axis Oncoprint
    add_panel_letter(fig, W, H, X_PLUMB_L, 159.5, "a")
    q_order = {"B5hi_MHCIIhi_Coupled": 0, "B5hi_MHCIIlo_Decoupled": 1, "B5lo_MHCIIhi": 2, "B5lo_MHCIIlo": 3}
    q_cols = {
        "B5hi_MHCIIhi_Coupled": MY_PALETTE["red"],
        "B5hi_MHCIIlo_Decoupled": MY_PALETTE["ochre"],
        "B5lo_MHCIIhi": MY_PALETTE["blue"],
        "B5lo_MHCIIlo": MY_PALETTE["grey"],
    }

    dt = p4_t.dropna(subset=["time", "event", "Quadrant"]).copy()
    dt = dt[dt["time"] > 0].assign(
        q_rk=lambda x: x["Quadrant"].map(q_order),
        is_m1=lambda x: (x["baseline_metastasis_code"].astype(str).str.contains("1|Met", case=False, na=False)).astype(int),
    ).sort_values(["q_rk", "MHCII6_z"], ascending=[True, False]).reset_index(drop=True)

    dg = p4_g.dropna(subset=["time", "event", "Quadrant"]).copy()
    dg = dg[dg["time"] > 0].assign(
        q_rk=lambda x: x["Quadrant"].map(q_order),
        is_m1=lambda x: x["is_baseline_M1"].fillna(0).astype(int),
    ).sort_values(["q_rk", "MHCII6_z"], ascending=[True, False]).reset_index(drop=True)

    def draw_oncoprint(ax_op, df_c, title_lbl, show_ylabels=False):
        n_p = len(df_c)
        for j, r in df_c.iterrows():
            ax_op.add_patch(Rectangle((j, 0.05), 0.92, 0.85, facecolor=q_cols[r["Quadrant"]], edgecolor="none"))
            ev_c = "#111111" if int(r["event"]) == 1 else "#ECEFF2"
            ax_op.add_patch(Rectangle((j, 1.05), 0.92, 0.85, facecolor=ev_c, edgecolor="none"))
            m1_c = MY_PALETTE["purple"] if int(r["is_m1"]) == 1 else "#ECEFF2"
            ax_op.add_patch(Rectangle((j, 2.05), 0.92, 0.85, facecolor=m1_c, edgecolor="none"))
            b5_c = DIV_CMAP(np.clip((float(r["B5_z"]) + 2.0) / 4.0, 0.0, 1.0))
            ax_op.add_patch(Rectangle((j, 3.05), 0.92, 0.85, facecolor=b5_c, edgecolor="none"))
            mh_c = DIV_CMAP(np.clip((float(r["MHCII6_z"]) + 2.0) / 4.0, 0.0, 1.0))
            ax_op.add_patch(Rectangle((j, 4.05), 0.92, 0.85, facecolor=mh_c, edgecolor="none"))
        ax_op.set_xlim(0, n_p); ax_op.set_ylim(5.0, 0.0)
        ax_op.set_xticks([])
        if show_ylabels:
            ax_op.set_yticks([0.48, 1.48, 2.48, 3.48, 4.48])
            ax_op.set_yticklabels(["Quadrant", "OS event", "M1 stage", "B5 (z)", "MHCII6 (z)"], fontsize=5.4)
            ax_op.tick_params(axis="y", length=0, pad=1.8)
        else:
            ax_op.set_yticks([])
        ax_op.set_title(title_lbl, fontsize=5.9, fontweight="normal", pad=1.8, color="#000000")

    ax_op_t = make_ax(fig, W, H, 21.5, 132.5, 92.5, 20.0, mode="frameless")
    ax_op_g = make_ax(fig, W, H, 117.5, 132.5, 59.0, 20.0, mode="frameless")
    draw_oncoprint(ax_op_t, dt, "TARGET-OS (" + r"$\mathit{n}$" + " = 84)", show_ylabels=True)
    draw_oncoprint(ax_op_g, dg, "GSE21257 (" + r"$\mathit{n}$" + " = 53)", show_ylabels=False)

    op_leg = [
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["red"], edgecolor="none", label="B5hi, MHCIIhi (Coupled)"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["ochre"], edgecolor="none", label="B5hi, MHCIIlo (Decoupled)"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["blue"], edgecolor="none", label="B5lo, MHCIIhi"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["grey"], edgecolor="none", label="B5lo, MHCIIlo"),
        Rectangle((0, 0), 1, 1, facecolor="#111111", edgecolor="none", label="Deceased"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["purple"], edgecolor="none", label="M1 stage"),
    ]
    ax_op_t.legend(handles=op_leg, frameon=False, loc="upper left", bbox_to_anchor=(0.0, -0.04), ncol=6, fontsize=5.1, handlelength=0.72, columnspacing=0.55)
    add_frameless_colorbar(fig, W, H, 159.5, 128.0, 17.0, 1.5, title="", cmap=DIV_CMAP, vmin=-2, vmax=2, ticks=[-2, 0, 2], tick_labels=["−2", "0", "+2"], horizontal=True)

    # Panels b & c: Censored KM Curves + Aligned Number-at-Risk Tables
    def draw_km_with_risk(let, x_pl, x_ax, w_ax, df_in, scale_div, xticks_km, xlim_km, p_note):
        add_panel_letter(fig, W, H, x_pl, 122.0, let)
        ax_km = make_ax(fig, W, H, x_ax, 85.5, w_ax, 33.0, mode="open_l")
        ax_rk = make_ax(fig, W, H, x_ax, 68.0, w_ax, 11.2, mode="off")

        d = df_in.copy()
        d["t_yr"] = d["time"] / scale_div
        q_defs = [
            ("B5hi_MHCIIhi_Coupled", "Cpl", MY_PALETTE["red"], "-", 1.50),
            ("B5hi_MHCIIlo_Decoupled", "Dec", MY_PALETTE["ochre"], "--", 1.20),
            ("B5lo_MHCIIhi", "B5lo/Mhi", MY_PALETTE["blue"], "-.", 1.10),
            ("B5lo_MHCIIlo", "B5lo/Mlo", MY_PALETTE["grey"], ":", 1.15),
        ]
        kmf = KaplanMeierFitter()
        for ri, (qk, qshort, qc, qls, qlw) in enumerate(q_defs):
            sub = d[d["Quadrant"] == qk]
            kmf.fit(sub["t_yr"], event_observed=sub["event"], label=qshort)
            kmf.plot_survival_function(
                ax=ax_km, ci_show=False, color=qc, linestyle=qls, linewidth=qlw,
                show_censors=True, censor_styles={"marker": "|", "ms": 3.5, "mew": 0.55},
            )
            yp_r = 3 - ri
            ax_rk.text(xlim_km[0] - 0.03 * (xlim_km[1] - xlim_km[0]), yp_r, qshort, ha="right", va="center", fontsize=5.1, color="#000000")
            for xt in xticks_km:
                n_at_risk = int((sub["t_yr"] >= xt - 1e-6).sum())
                ax_rk.text(xt, yp_r, str(n_at_risk), ha="center", va="center", fontsize=5.1, color="#000000")

        ax_km.get_legend().remove()
        ax_km.set_xlim(*xlim_km); ax_km.set_ylim(0.0, 1.05)
        ax_km.set_xticks(xticks_km); ax_km.set_yticks([0.0, 0.5, 1.0])
        ax_km.set_xlabel("")
        ax_km.set_ylabel("Survival probability")
        ax_km.text(0.98, 0.96, p_note, transform=ax_km.transAxes, va="top", ha="right", fontsize=5.3, color="#000000")
        ax_rk.set_xlim(*xlim_km); ax_rk.set_ylim(-0.6, 3.9)
        ax_rk.text(xlim_km[0] - 0.03 * (xlim_km[1] - xlim_km[0]), 3.85, "No. at risk", ha="right", va="bottom", fontsize=5.1, color="#000000")
        ax_rk.text(0.5 * (xlim_km[0] + xlim_km[1]), -1.10, "Overall survival (years)", ha="center", va="top", fontsize=5.8, color="#000000")

    draw_km_with_risk(
        "b", X_PLUMB_L, 16.5, 68.5, dt, 365.25, [0, 5, 10, 15], (-0.6, 16.2),
        "TARGET-OS (" + r"$\mathit{n}$" + "=84)\nLog-rank " + r"$\mathit{P}$" + " = 0.0227\nHR = 0.33 (" + r"$\mathit{P}$" + " = 0.032)",
    )
    draw_km_with_risk(
        "c", 96.0, 108.0, 69.5, dg, 12.0, [0, 5, 10, 15, 20], (-0.8, 21.0),
        "GSE21257 (" + r"$\mathit{n}$" + "=53)\nLog-rank " + r"$\mathit{P}$" + " = 0.0397\nHR = 0.40 (" + r"$\mathit{P}$" + " = 0.048)",
    )

    # Panel d: Bounded-Spine Cox Forest Plot
    add_panel_letter(fig, W, H, X_PLUMB_L, 59.8, "d")
    ax_d = make_ax(fig, W, H, 34.5, 10.5, 38.0, 45.5, mode="open_l")
    ax_d.spines["left"].set_visible(False)
    ax_d.tick_params(axis="y", length=0, pad=1.6)

    s8_all = pd.read_csv(
        BONE_ROOT / "clinical_cohorts/summary_tables/Table_S8_Clinical_Survival_Cox_and_Meta_Models.tsv",
        sep="\t",
    )
    s8_cox = s8_all[s8_all["table_part"] == "Cohort_Cox"]
    s8_meta = s8_all[s8_all["table_part"] == "Meta_OS_TwoCohort"].set_index("model_label")
    c_t = s8_cox[(s8_cox["cohort"] == "TARGET-OS") & (s8_cox["endpoint"] == "OS") & (s8_cox["model_label"] == "univ_is_B5hi_Coupled")].iloc[0]
    c_g = s8_cox[(s8_cox["cohort"] == "GSE21257") & (s8_cox["endpoint"] == "OS") & (s8_cox["model_label"] == "univ_is_B5hi_Coupled")].iloc[0]

    def row_single(lbl, r, fcol, mk):
        cf, se = float(r["coef"]), float(r["se"])
        return (lbl, float(r["HR"]), float(np.exp(cf - se)), float(np.exp(cf + se)), float(r["Wald_Z"]), float(r["p"]), fcol, mk)

    def row_meta(lbl, k, fcol, mk):
        r = s8_meta.loc[k]
        cf, se = float(r["meta_coef"]), float(r["meta_SE"])
        return (lbl, float(r["meta_HR"]), float(np.exp(cf - se)), float(np.exp(cf + se)), float(r["meta_Z"]), float(r["meta_p"]), fcol, mk)

    forest_rows = [
        row_meta("B5 alone (Meta)", "univ_B5_z", MY_PALETTE["grey"], "o"),
        row_meta("C1Q3 (M1-adj.)", "adjM1_C1Q3_z", MY_PALETTE["grey"], "o"),
        row_meta("A15–B5 (M1-adj.)", "adjM1_AB_z", MY_PALETTE["blue"], "o"),
        row_single("Coupled (TARGET)", c_t, MY_PALETTE["ochre"], "s"),
        row_single("Coupled (GSE21257)", c_g, MY_PALETTE["ochre"], "s"),
        row_meta("B5hi: Cpl vs Dec", "within_B5hi_Coupled_vs_Decoupled", MY_PALETTE["red"], "D"),
        row_meta("Coupled (Meta OS)", "univ_is_B5hi_Coupled", MY_PALETTE["red"], "D"),
        row_meta("Coupled (M1-adj.)", "adjM1_is_B5hi_Coupled", MY_PALETTE["red"], "D"),
        row_meta("Coupled (C1Q3+M1)", "adjC1Q_M1_is_B5hi_Coupled", MY_PALETTE["red"], "D"),
    ]
    y_f = np.arange(len(forest_rows))[::-1]
    ax_d.axvline(1.0, color="#000000", lw=0.50, linestyle=(0, (3, 2.5)), zorder=0)
    for yp, (lbl, hr, lo, hi, zv, pv, fcol, mk) in zip(y_f, forest_rows):
        ax_d.plot([lo, hi], [yp, yp], color=fcol, lw=1.0, zorder=2)
        ax_d.scatter([hr], [yp], facecolor=fcol, marker=mk, s=15 if mk == "D" else 12, edgecolor="none", zorder=4)
        p_txt = r"$\mathit{P}$" + (f"={pv:.4f}" if pv < 0.01 else f"={pv:.3f}")
        ax_d.text(1.16, yp, f"{hr:.2f} ({p_txt})", va="center", ha="left", fontsize=4.9, color="#000000")

    ax_d.set_xscale("log")
    ax_d.set_xlim(0.16, 8.8)
    ax_d.set_xticks([0.2, 0.5, 1.0]); ax_d.set_xticklabels(["0.2", "0.5", "1.0"], fontsize=5.4)
    ax_d.minorticks_off()
    ax_d.spines["bottom"].set_bounds(0.18, 1.12)
    ax_d.set_yticks(y_f); ax_d.set_yticklabels([r[0] for r in forest_rows], fontsize=5.1)
    ax_d.set_xlabel("HR (±1 SE, log)", loc="left")

    # Panel e: Square-proportioned M0 Metastasis-Free KM + Aligned Risk Rows
    add_panel_letter(fig, W, H, 76.5, 59.8, "e")
    ax_e = make_ax(fig, W, H, 88.0, 22.5, 42.0, 33.5, mode="open_l")
    ax_e_rk = make_ax(fig, W, H, 88.0, 10.5, 42.0, 8.2, mode="off")
    m0 = p4_g.dropna(subset=["met_time", "met_event", "Quadrant"]).copy()
    m0 = m0[m0["met_time"] > 0]
    m0["t_yr"] = m0["met_time"] / 12.0
    kmf = KaplanMeierFitter()
    is_cp = (m0["Quadrant"] == "B5hi_MHCIIhi_Coupled")
    for ri_m, (mask, short_m, lbl, col, ls) in enumerate([
        (is_cp, "Cpl", f"Coupled ({int(m0.loc[is_cp, 'met_event'].sum())}/{int(is_cp.sum())})", MY_PALETTE["red"], "-"),
        (~is_cp, "Other", f"Other M0 ({int(m0.loc[~is_cp, 'met_event'].sum())}/{int((~is_cp).sum())})", MY_PALETTE["blue"], "--"),
    ]):
        sub_m = m0.loc[mask]
        kmf.fit(sub_m["t_yr"], event_observed=sub_m["met_event"], label=lbl)
        kmf.plot_survival_function(
            ax=ax_e, ci_show=False, color=col, linestyle=ls, linewidth=1.45,
            show_censors=True, censor_styles={"marker": "|", "ms": 3.4, "mew": 0.55},
        )
        yp_m = 1 - ri_m
        ax_e_rk.text(-0.8, yp_m, short_m, ha="right", va="center", fontsize=5.0, color="#000000")
        for xt in [0, 10, 20]:
            ax_e_rk.text(xt, yp_m, str(int((sub_m["t_yr"] >= xt - 1e-6).sum())), ha="center", va="center", fontsize=5.0, color="#000000")

    ax_e.set_xlim(-0.8, 21.0); ax_e.set_ylim(0.0, 1.06)
    ax_e.set_yticks([0.0, 0.5, 1.0]); ax_e.set_xticks([0, 10, 20])
    ax_e.set_xlabel("")
    ax_e.set_ylabel("M0 MFS probability")
    ax_e.legend(frameon=False, loc="lower left", fontsize=5.0, borderpad=0.04)
    ax_e.text(0.98, 0.96, "M0 Cox (" + r"$\mathit{n}$" + "=39)\nHR = 0.28\n" + r"$\mathit{P}$" + " = 0.0116",
              transform=ax_e.transAxes, va="top", ha="right", fontsize=5.1, color="#000000")
    ax_e_rk.set_xlim(-0.8, 21.0); ax_e_rk.set_ylim(-0.6, 1.9)
    ax_e_rk.text(-0.8, 1.8, "No. at risk", ha="right", va="bottom", fontsize=4.9, color="#000000")
    ax_e_rk.text(10.0, -1.05, "Time to metastasis (years)", ha="center", va="top", fontsize=5.6, color="#000000")

    # Panel f: Event-Rate Bars + 3-Line Clinical Summary Table
    add_panel_letter(fig, W, H, 134.5, 59.8, "f")
    ax_f_bar = make_ax(fig, W, H, 144.0, 34.5, 34.5, 21.5, mode="open_l")
    ev_vals = [10 / 48 * 100.0, 10 / 21 * 100.0, 5 / 18 * 100.0, 15 / 21 * 100.0]
    ev_xs = [0.0, 0.85, 2.15, 3.00]
    ev_cols = [MY_PALETTE["red"], MY_PALETTE["ochre"], MY_PALETTE["red"], MY_PALETTE["blue"]]
    ax_f_bar.bar(ev_xs, ev_vals, width=0.62, color=ev_cols, edgecolor="none")
    for xp, vp, frac_s in zip(ev_xs, ev_vals, ["10/48", "10/21", "5/18", "15/21"]):
        ax_f_bar.text(xp, vp + 2.4, frac_s, ha="center", va="bottom", fontsize=4.8, color="#000000")
    draw_sig_bracket(ax_f_bar, 0.0, 0.85, 65.0, "HR=0.37", tick_drop=4.0, text_pad=1.5, fontsize=4.9)
    draw_sig_bracket(ax_f_bar, 2.15, 3.00, 92.0, "HR=0.28", tick_drop=4.0, text_pad=1.5, fontsize=4.9)
    ax_f_bar.set_xticks(ev_xs)
    ax_f_bar.set_xticklabels(["Cpl\nOS", "Dec\nOS", "Cpl\nM0", "Oth\nM0"], fontsize=5.0)
    ax_f_bar.set_yticks([0, 50, 100]); ax_f_bar.set_ylim(0, 110)
    ax_f_bar.set_xlim(-0.55, 3.55)
    ax_f_bar.set_ylabel("Event rate (%)")

    ax_f_tbl = make_ax(fig, W, H, 136.5, 8.5, 43.0, 19.0, mode="off")
    ax_f_tbl.set_xlim(0.0, 1.0); ax_f_tbl.set_ylim(0.0, 5.2)
    ax_f_tbl.plot([0.0, 1.0], [5.0, 5.0], color="#000000", lw=0.60)
    ax_f_tbl.plot([0.0, 1.0], [3.9, 3.9], color="#000000", lw=0.45)
    ax_f_tbl.plot([0.0, 1.0], [0.2, 0.2], color="#000000", lw=0.60)
    for xh, htxt, ha in [(0.02, "Model", "left"), (0.54, "n", "center"), (0.74, "HR", "center"), (0.98, "P", "right")]:
        ax_f_tbl.text(xh, 4.45, htxt, ha=ha, va="center", fontsize=5.0, color="#000000")
    tbl_rows = [
        ("Meta OS (Cpl)", "137", "0.37", "0.0037"),
        ("B5hi: Cpl vs Dec", "69", "0.37", "0.034"),
        ("M1+C1Q3 adj.", "137", "0.45", "0.047"),
        ("M0 MFS (Cpl)", "39", "0.28", "0.012"),
    ]
    for ri_t, (m_n, n_s, hr_s, p_s) in enumerate(tbl_rows):
        yt = 3.25 - ri_t * 0.85
        ax_f_tbl.text(0.02, yt, m_n, ha="left", va="center", fontsize=4.8, color="#000000")
        ax_f_tbl.text(0.54, yt, n_s, ha="center", va="center", fontsize=4.8, color="#000000")
        ax_f_tbl.text(0.74, yt, hr_s, ha="center", va="center", fontsize=4.8, color="#000000")
        ax_f_tbl.text(0.98, yt, p_s, ha="right", va="center", fontsize=4.8, color="#000000")

    return export_and_audit(fig, "fig7_clinical_survival_and_metastasis")


def main() -> None:
    configure_rc()
    audits = [build_fig5(), build_fig6(), build_fig7()]
    print(json.dumps(audits, indent=2))


if __name__ == "__main__":
    main()
