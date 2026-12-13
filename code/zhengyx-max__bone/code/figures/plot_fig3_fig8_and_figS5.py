#!/usr/bin/env python3
"""Render Main Figure 3 (26/86-gene zero-masked scFoundation orthogonality & baselines), Main Figure 8 (cross-cancer adult bone-metastasis generalization & zero-shot transfer), and Supplementary Figure S5 (counterfactual knockouts)."""
from __future__ import annotations

import json
from pathlib import Path
import sys

from matplotlib.patches import Arc, FancyBboxPatch, Rectangle
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import OUTPUT_ROOT
from figures.style_bone_figures import (
    BONE_ROOT,
    CANCER_COLORS,
    CANCER_DARK,
    CRIMSON_CMAP,
    DATA_DIR,
    DIV_CMAP,
    EXP_OUT,
    MM_TO_IN,
    MY_PALETTE,
    SCORE_CMAP,
    STATE_COLORS,
    STATES,
    WIDTH_MM,
    X_PLUMB_L,
    add_frameless_colorbar,
    add_panel_letter,
    add_top_cohort_brackets,
    configure_rc,
    draw_broken_dashed_header,
    draw_corner_umap_axes,
    draw_ref_line,
    draw_sig_bracket,
    export_and_audit,
    make_ax,
    smooth_kde_curve,
    tint,
)

RES_DIR = EXP_OUT / "benchmarks"
BMET_GEN_DIR = OUTPUT_ROOT / "bone_metastasis"


def build_fig3() -> dict:
    configure_rc()
    umap = pd.read_csv(BONE_ROOT / "primary_osteosarcoma/umap_coordinates/umap_display_cells.tsv.gz", sep="\t")
    oof_orig = pd.read_csv(DATA_DIR / "fig2_scfoundation_oof_cell_coords.tsv", sep="\t")
    oof26 = pd.read_csv(RES_DIR / "os_7919_mask26_oof_predictions.tsv.gz", sep="\t")
    attr26 = pd.read_csv(RES_DIR / "os_mask26_nonprogram_gene_drivers.tsv", sep="\t")
    mod_int = pd.read_csv(RES_DIR / "os_mask26_module_interpretability.tsv", sep="\t")
    bench_pt = pd.read_csv(RES_DIR / "benchmark_all_methods_patient_lopo.tsv", sep="\t")

    merged = umap[["cell_id", "UMAP1", "UMAP2", "accepted_state"]].merge(oof26, on="cell_id", how="inner")

    W, H = WIDTH_MM, 144.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    ax_ov = fig.add_axes([0.0, 0.0, 1.0, 1.0], zorder=0)
    ax_ov.set_xlim(0.0, W); ax_ov.set_ylim(0.0, H); ax_ov.axis("off")

    draw_broken_dashed_header(ax_ov, 60.5, 128.0, 120.0, 11.8, "Simultaneous 26-gene dual-axis zero-masking (all 15 A15 + 5 B5 + 6 MHCII6 = 0)")
    steps_th = [
        (62.5, 23.0, "19,264 genes", "#FFFFFF"),
        (90.5, 29.0, "Mask all 26 AB+MHC", tint(MY_PALETTE["red"], 0.84)),
        (124.5, 25.5, "Frozen 3,072D", tint(MY_PALETTE["blue"], 0.84)),
        (155.0, 23.0, "LOPO & Δe KO", tint(MY_PALETTE["green"], 0.84)),
    ]
    for sx, sw, slbl, sfc in steps_th:
        ax_ov.add_patch(FancyBboxPatch((sx, 129.7), sw, 6.2, boxstyle="round,pad=0.0,rounding_size=0.9", facecolor=sfc, edgecolor="#000000", lw=0.45, zorder=3))
        ax_ov.text(sx + 0.5 * sw, 132.8, slbl, ha="center", va="center", fontsize=5.1, color="#000000", zorder=4)
    for ax0_x, ax1_x in [(85.8, 90.2), (119.8, 124.2), (150.3, 154.7)]:
        ax_ov.annotate("", xy=(ax1_x, 132.8), xytext=(ax0_x, 132.8), arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.26", lw=0.50, color="#000000"), zorder=4)

    # Panel a: 7,919 primary TAMs UMAP
    add_panel_letter(fig, W, H, X_PLUMB_L, 141.8, "a")
    ax_a = make_ax(fig, W, H, 4.5, 75.0, 52.5, 58.0, mode="off")
    for st in STATES:
        sub = merged[merged["accepted_state"] == st]
        if len(sub):
            ax_a.scatter(sub["UMAP1"], sub["UMAP2"], s=1.4, facecolor=STATE_COLORS[st], alpha=0.85, edgecolor="none", rasterized=False, label=st)
    draw_corner_umap_axes(ax_a, xlab="UMAP1", ylab="UMAP2", x0=0.02, y0=0.04, length=0.19)
    ax_a.text(0.98, 0.03, "7,919 primary TAMs", transform=ax_a.transAxes, ha="right", va="bottom", fontsize=5.5, color="#000000")
    ax_a.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.05), ncol=3, markerscale=2.6, fontsize=5.4, handletextpad=0.15, columnspacing=0.45)

    # Panel b: Out-of-patient predictions from 26-gene simultaneously zero-masked embeddings
    add_panel_letter(fig, W, H, 60.0, 125.0, "b")
    for idx_m, (col_m, tit_m, cmap_m, xp_m) in enumerate([
        ("pred_ab_mask26", "Mask-26 A15–B5", CRIMSON_CMAP, 61.5),
        ("pred_mh_mask26", "Mask-26 MHC-II", SCORE_CMAP, 91.0),
    ]):
        ax_m = make_ax(fig, W, H, xp_m, 80.0, 27.5, 39.0, mode="off")
        vals_m = merged[col_m].to_numpy(dtype=float)
        z_m = (vals_m - np.mean(vals_m)) / max(np.std(vals_m, ddof=1), 1e-8)
        v0, v1 = -1.8, 1.8
        order_m = np.argsort(z_m)
        ax_m.scatter(merged["UMAP1"].to_numpy()[order_m], merged["UMAP2"].to_numpy()[order_m],
                     c=np.clip(z_m[order_m], v0, v1), cmap=cmap_m, vmin=v0, vmax=v1,
                     s=1.1, edgecolor="none", rasterized=False)
        ax_m.set_title(tit_m, fontsize=5.7, fontweight="normal", pad=1.5, color="#000000")
        add_frameless_colorbar(fig, W, H, xp_m + 4.8, 75.2, 17.8, 1.7, title="Latent z" if idx_m == 0 else "",
                               cmap=cmap_m, vmin=v0, vmax=v1, ticks=[-1.8, 0.0, 1.8], tick_labels=["−1.8", "0", "1.8"], horizontal=True)

    # Panel c: Head-to-Head Ablation & Dropout Benchmark (scFoundation 3,072D vs Classical Baselines)
    add_panel_letter(fig, W, H, 122.5, 125.0, "c")
    ax_c = make_ax(fig, W, H, 132.5, 76.0, 47.0, 44.0, mode="open_l")
    cond_order = ["Full", "Mask20_AB", "Mask26_Dual", "Mask86_Extended", "Mask26_Drop85"]
    cond_lbls = ["Full", "Mask\n20", "Mask\n26", "Mask\n86", "M26+\nDrop85"]
    xs_c = np.arange(len(cond_order), dtype=float)

    meth_specs = [
        ("scFoundation_3072D", "scFoundation 3,072D", MY_PALETTE["red"], "o", "-", 1.25, 4),
        ("TruncatedSVD30_Ridge", "TruncatedSVD-30", MY_PALETTE["blue"], "s", "--", 0.85, 3),
        ("HVG2000_PCA30_Ridge", "HVG-2000 PCA-30", MY_PALETTE["purple"], "^", "--", 0.85, 3),
        ("Direct3072_Gene_Ridge", "Direct 3,072-gene", MY_PALETTE["grey"], "D", ":", 0.80, 2),
    ]
    for mkey, mlbl, mcol, mk, ls, lw, zo in meth_specs:
        ys_m, q25_m, q75_m = [], [], []
        for cnd in cond_order:
            sub_p = bench_pt[(bench_pt["method"] == mkey) & (bench_pt["condition"] == cnd)]
            dual_v = 0.5 * (sub_p["oof_rho_AB"].to_numpy() + sub_p["oof_rho_MHCII"].to_numpy())
            ys_m.append(float(np.median(dual_v)))
            q25_m.append(float(np.quantile(dual_v, 0.25)))
            q75_m.append(float(np.quantile(dual_v, 0.75)))
        if mkey == "scFoundation_3072D":
            ax_c.fill_between(xs_c, q25_m, q75_m, facecolor=MY_PALETTE["red"], alpha=0.14, edgecolor="none", zorder=1)
        ax_c.plot(xs_c, ys_m, color=mcol, linestyle=ls, lw=lw, marker=mk, ms=3.5 if zo == 4 else 2.8,
                  markeredgecolor="#222222" if zo == 4 else "none", markeredgewidth=0.40, label=mlbl, zorder=zo)

    ax_c.annotate(r"$\mathit{P}$ = 0.0017" + "\nvs PCA-30", xy=(2.0, 0.817), xytext=(1.55, 0.885),
                  fontsize=4.9, color="#000000", ha="center", va="bottom",
                  arrowprops=dict(arrowstyle="-", lw=0.42, color="#000000"))
    ax_c.annotate(r"$\mathit{P}$ = $1.2\times 10^{-4}$" + "\n(14/14 wins)", xy=(4.0, 0.748), xytext=(3.30, 0.642),
                  fontsize=4.9, color="#000000", ha="center", va="top",
                  arrowprops=dict(arrowstyle="-", lw=0.42, color="#000000"))

    ax_c.set_xticks(xs_c); ax_c.set_xticklabels(cond_lbls, fontsize=5.3)
    ax_c.set_yticks([0.65, 0.75, 0.85, 0.95])
    ax_c.set_xlim(-0.3, 4.35); ax_c.set_ylim(0.59, 0.97)
    ax_c.set_ylabel("Dual-axis LOPO Spearman ρ")
    ax_c.legend(frameon=False, loc="lower left", fontsize=4.8, handlelength=1.1, labelspacing=0.22, borderpad=0.05)

    # Panel d: Exact 1:1 Square (49 x 49 mm) Non-Program Gene Drivers on 26-Gene Dual-Masked Axes + Orthogonality Gauge
    add_panel_letter(fig, W, H, X_PLUMB_L, 65.5, "d")
    ax_d = make_ax(fig, W, H, 13.0, 11.0, 49.0, 49.0, mode="closed_box")
    non_prog = attr26[~(attr26["in_A15_B5"] | attr26["in_MHCII6"])].copy()
    ax_d.scatter(non_prog["r_with_mask26_AB_axis"], non_prog["r_with_mask26_MHCII_axis"],
                 s=3.5, facecolor=MY_PALETTE["light_grey"], alpha=0.58, edgecolor="none", rasterized=False, zorder=1)
    draw_ref_line(ax_d, 0.0, "h"); draw_ref_line(ax_d, 0.0, "v")

    callouts_d = [
        ("FTL", MY_PALETTE["red"], 0.57, -0.18, "center", "top"),
        ("FABP5", MY_PALETTE["red"], 0.41, -0.25, "center", "top"),
        ("CD9", MY_PALETTE["red"], 0.50, 0.24, "left", "center"),
        ("LIPA", MY_PALETTE["red"], 0.50, 0.07, "left", "center"),
        ("TREM2", MY_PALETTE["red"], 0.29, 0.20, "right", "bottom"),
        ("ACP5", MY_PALETTE["ochre"], 0.20, -0.16, "right", "top"),
        ("HLA-DQB1", MY_PALETTE["blue"], 0.16, 0.69, "left", "center"),
        ("HLA-DQA1", MY_PALETTE["blue"], -0.05, 0.62, "right", "center"),
        ("C1QB", MY_PALETTE["blue"], 0.05, 0.49, "right", "bottom"),
        ("B2M", MY_PALETTE["blue"], 0.30, 0.36, "left", "top"),
    ]
    for g, col, tx, ty, ha, va in callouts_d:
        row = non_prog[non_prog["gene"] == g]
        if len(row):
            xv, yv = float(row["r_with_mask26_AB_axis"].iloc[0]), float(row["r_with_mask26_MHCII_axis"].iloc[0])
            ax_d.scatter([xv], [yv], s=18, facecolor=col, edgecolor="none", zorder=4)
            ax_d.annotate(g, xy=(xv, yv), xytext=(tx, ty), fontsize=5.2, style="italic", color="#000000", ha=ha, va=va,
                          arrowprops=dict(arrowstyle="-", lw=0.45, color="#000000", shrinkA=1.1, shrinkB=2.0), zorder=5)

    ax_gauge = fig.add_axes([41.0 / W, 43.2 / H, 19.5 / W, 15.2 / H])
    ax_gauge.set_facecolor("none"); ax_gauge.axis("off")
    ax_gauge.set_xlim(-1.25, 1.25); ax_gauge.set_ylim(-0.30, 1.32)
    th = np.linspace(0, np.pi, 100)
    ax_gauge.plot(np.cos(th), np.sin(th), color=MY_PALETTE["light_grey"], lw=0.52)
    ang_rad = np.deg2rad(91.2)
    ax_gauge.annotate("", xy=(0.95, 0.0), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.26", color=MY_PALETTE["red"], lw=0.72))
    ax_gauge.annotate("", xy=(0.95 * np.cos(ang_rad), 0.95 * np.sin(ang_rad)), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.26", color=MY_PALETTE["blue"], lw=0.72))
    ax_gauge.add_patch(Arc((0, 0), 0.62, 0.62, angle=0, theta1=0, theta2=91.2, color="#000000", lw=0.48))
    ax_gauge.text(0.28, 0.34, "91.2°", fontsize=5.4, color="#000000", ha="left", va="bottom")
    ax_gauge.text(0.0, -0.18, "Δe KO: 94.0°", fontsize=4.9, color="#000000", ha="center", va="top")

    ax_d.set_xlim(-0.32, 0.78); ax_d.set_ylim(-0.32, 0.78)
    ax_d.set_xticks([-0.2, 0.2, 0.6]); ax_d.set_yticks([-0.2, 0.2, 0.6])
    ax_d.set_xlabel("Mask-26 scFoundation AB axis (r)")
    ax_d.set_ylabel("Mask-26 scFoundation MHC-II axis (r)")

    # Panel e: 10-Module Biological Regulon Interpretability Profile
    add_panel_letter(fig, W, H, 66.5, 65.5, "e")
    ax_e = make_ax(fig, W, H, 86.0, 11.0, 34.5, 49.0, mode="open_l")
    ax_e.spines["left"].set_visible(False)
    ax_e.tick_params(axis="y", length=0, pad=1.6)

    mod_pretty = [
        ("Hypoxia_Glycolysis", "Hypoxia/glycol."),
        ("UPR_ER_Stress", "UPR / ER stress"),
        ("IFNG_STAT1_Regulon", "IFN-γ / STAT1"),
        ("Costimulation_Tcell", "Costimulation"),
        ("Complement_TissueRes", "Complement/M2"),
        ("Antigen_Proc_NonMHCII6", "Antigen proc."),
        ("OC_Resorption", "OC resorption"),
        ("Efferocytosis_Iron", "Efferocyt./iron"),
        ("Lipid_Efflux_NonB5", "Lipid efflux/LXR"),
        ("Lyso_vATPase_NonA15", "Lyso/V-ATPase"),
    ]
    mi_idx = mod_int.set_index("module")
    y_e = np.arange(len(mod_pretty), dtype=float)
    ax_e.axvline(0.0, color="#000000", lw=0.50, zorder=4)
    ax_e.axhline(5.5, color="#DFE3E8", lw=0.45, linestyle=(0, (2.2, 1.8)), zorder=1)
    for yp, (mkey, mlbl) in zip(y_e, mod_pretty):
        rab = float(mi_idx.loc[mkey, "med_rho_mask26_AB"])
        rmh = float(mi_idx.loc[mkey, "med_rho_mask26_MHCII"])
        ax_e.barh(yp + 0.17, rab, height=0.32, facecolor=MY_PALETTE["red"], alpha=0.88, edgecolor="none", zorder=3)
        ax_e.barh(yp - 0.17, rmh, height=0.32, facecolor=MY_PALETTE["blue"], alpha=0.88, edgecolor="none", zorder=3)
    ax_e.set_yticks(y_e)
    ax_e.set_yticklabels([m[1] for m in mod_pretty], fontsize=5.3)
    ax_e.set_xticks([-0.2, 0.0, 0.4, 0.8])
    ax_e.set_xlim(-0.24, 0.84); ax_e.set_ylim(-0.6, 9.6)
    ax_e.set_xlabel("Disjoint module ρ (Mask-26)")
    leg_e = [
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["red"], edgecolor="none", label="AB axis"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["blue"], edgecolor="none", label="MHC-II axis"),
    ]
    ax_e.legend(handles=leg_e, frameon=False, loc="lower right", fontsize=4.9, handlelength=0.75, borderpad=0.05)

    # Panel f: Exact 1:1 Inner Square + Marginals Bivariate Trajectories
    add_panel_letter(fig, W, H, 123.5, 65.5, "f")
    ax_f = make_ax(fig, W, H, 131.5, 11.0, 39.5, 39.5, mode="closed_box")
    ax_f_top = make_ax(fig, W, H, 131.5, 51.3, 39.5, 8.8, mode="off")
    ax_f_rt = make_ax(fig, W, H, 171.8, 11.0, 8.8, 39.5, mode="off")

    ab_all = 0.5 * (oof_orig["A15"] + oof_orig["B5"])
    oof_orig["AB_gz"] = (ab_all - ab_all.mean()) / ab_all.std(ddof=1)
    oof_orig["MH_gz"] = (oof_orig["MHCII6"] - oof_orig["MHCII6"].mean()) / oof_orig["MHCII6"].std(ddof=1)
    cp = oof_orig[oof_orig["raw_Spearman"] > 0.04]
    dc = oof_orig[oof_orig["raw_Spearman"] < -0.05]

    draw_ref_line(ax_f, 0.0, "h"); draw_ref_line(ax_f, 0.0, "v")
    gx, gy = np.mgrid[-2.4:2.5:60j, -2.4:2.5:60j]
    pos_grid = np.vstack([gx.ravel(), gy.ravel()])
    for sub, col_line, col_fill in [(dc, MY_PALETTE["blue"], MY_PALETTE["sky"]), (cp, MY_PALETTE["red"], MY_PALETTE["red_soft"])]:
        pts2d = np.vstack([sub["AB_gz"].to_numpy(), sub["MH_gz"].to_numpy()])
        zz = np.reshape(gaussian_kde(pts2d, bw_method=0.32)(pos_grid).T, gx.shape)
        lvls = np.quantile(zz[zz > zz.max() * 0.08], [0.35, 0.65, 0.88])
        ax_f.contourf(gx, gy, zz, levels=[lvls[0], zz.max() * 1.05], colors=[col_fill], alpha=0.16, zorder=1)
        ax_f.contour(gx, gy, zz, levels=lvls, colors=[col_line], linewidths=0.55, alpha=0.80, zorder=2)

    bins = np.quantile(oof_orig["AB_gz"], [0.1, 0.3, 0.5, 0.7, 0.9])
    for sub, col, mk, lbl in [
        (cp, MY_PALETTE["red"], "o", "Coupled (" + r"$\mathit{n}$" + f"={len(cp)})"),
        (dc, MY_PALETTE["blue"], "s", "Decoupled (" + r"$\mathit{n}$" + f"={len(dc)})"),
    ]:
        xs, ys = [], []
        for lo, hi in zip(bins[:-1], bins[1:]):
            m = (sub["AB_gz"] >= lo) & (sub["AB_gz"] < hi)
            if m.sum() >= 15:
                xs.append(sub.loc[m, "AB_gz"].median()); ys.append(sub.loc[m, "MH_gz"].median())
        ax_f.plot(xs, ys, color=col, marker=mk, ms=3.8, markeredgecolor=MY_PALETTE["charcoal"], markeredgewidth=0.50, lw=1.20, label=lbl, zorder=5)

    mg = np.linspace(-2.5, 2.5, 200)
    for sub, col in [(dc, MY_PALETTE["blue"]), (cp, MY_PALETTE["red"])]:
        dx = smooth_kde_curve(sub["AB_gz"].to_numpy(), mg, bw=0.28)
        dy = smooth_kde_curve(sub["MH_gz"].to_numpy(), mg, bw=0.28)
        ax_f_top.fill_between(mg, 0, dx, facecolor=col, alpha=0.26, edgecolor="none"); ax_f_top.plot(mg, dx, color=col, lw=0.68)
        ax_f_rt.fill_betweenx(mg, 0, dy, facecolor=col, alpha=0.26, edgecolor="none"); ax_f_rt.plot(dy, mg, color=col, lw=0.68)
    ax_f_top.set_xlim(-2.5, 2.5); ax_f_top.set_ylim(0, 1.08); ax_f_rt.set_ylim(-2.5, 2.5); ax_f_rt.set_xlim(0, 1.08)
    ax_f.set_xlim(-2.5, 2.5); ax_f.set_ylim(-2.5, 2.5)
    ax_f.set_xticks([-2, 0, 2]); ax_f.set_yticks([-2, 0, 2])
    ax_f.set_xlabel("Axis 1: A15–B5 (z)"); ax_f.set_ylabel("Axis 2: MHC-II (z)")
    ax_f.legend(frameon=False, loc="upper left", fontsize=5.0, handlelength=0.90, borderpad=0.06)

    return export_and_audit(fig, "fig3_scfoundation_orthogonal_geometry")


def build_fig8() -> dict:
    """Build Main Figure 8: Cross-Cancer Generalization & Zero-Shot Foundation-Model Transfer
    Across 20 Adult Solid-Tumor Bone-Metastasis Patients (Breast, Lung, Renal, Esophageal + 5 Healthy BM).
    """
    configure_rc()
    df20 = pd.read_csv(RES_DIR / "bmet_20patients_complete_dual_axis_and_scfoundation.tsv", sep="\t")
    pair14 = pd.read_csv(BMET_GEN_DIR / "gse266330_paired_mono_to_tam.tsv", sep="\t")
    all26_cells = pd.read_csv(BMET_GEN_DIR / "gse266330_strict_myeloid_scored_cells.tsv.gz", sep="\t", low_memory=False)
    ctrl_bm = all26_cells[all26_cells["clinical_eligibility_review"] == "healthy_marrow_separate_reference"].groupby("patient_id")["B5"].mean().reset_index()

    cmap_lbl = {"KC": "Renal", "RCC": "Renal", "BC": "Breast", "LC": "Lung", "EC": "Esophageal"}
    pair14["cancer_group"] = pair14["cancer"].map(cmap_lbl).fillna(pair14["cancer"])

    def short_bmet(row) -> str:
        cid = str(row["cancer_id"])
        return cid if row["cohort"] == "GSE266330" else f"R-{cid}"

    df20["short"] = [short_bmet(r) for _, r in df20.iterrows()]

    W, H = WIDTH_MM, 152.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    # Panel a (Top-left): Vector Cross-Cancer Bone-Metastasis Vignette + Paired Mono -> Bone-Met TAM Surge + Healthy BM
    add_panel_letter(fig, W, H, X_PLUMB_L, 150.2, "a")
    ax_a_hdr = make_ax(fig, W, H, 6.0, 136.5, 48.0, 11.5, mode="off")
    ax_a_hdr.set_xlim(0, 48); ax_a_hdr.set_ylim(0, 11.5)
    for yi, (cnm, ccol) in enumerate([("Breast", CANCER_COLORS["Breast"]), ("Lung", CANCER_COLORS["Lung"]), ("Renal", CANCER_COLORS["Renal"])]):
        yy = 9.0 - yi * 3.4
        ax_a_hdr.add_patch(FancyBboxPatch((0.5, yy - 1.2), 14.2, 2.5, boxstyle="round,pad=0,rounding_size=0.7", facecolor=tint(ccol, 0.85), edgecolor=ccol, lw=0.5))
        ax_a_hdr.text(7.6, yy, cnm, ha="center", va="center", fontsize=5.2, color="#000000")
        ax_a_hdr.plot([14.9, 20.5], [yy, 5.6], color="#555555", lw=0.45)
    ax_a_hdr.annotate("", xy=(26.0, 5.6), xytext=(20.5, 5.6), arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.28", lw=0.60, color="#000000"))
    ax_a_hdr.add_patch(FancyBboxPatch((26.4, 1.5), 21.0, 8.2, boxstyle="round,pad=0,rounding_size=1.0", facecolor="#FDF5EE", edgecolor="#C82423", lw=0.60))
    ax_a_hdr.text(36.9, 6.9, "Osteolytic bone", ha="center", va="center", fontsize=5.3, color="#000000")
    ax_a_hdr.text(36.9, 3.6, "metastasis (n = 20)", ha="center", va="center", fontsize=5.1, color="#000000")

    ax_a = make_ax(fig, W, H, 13.0, 100.5, 41.0, 33.0, mode="open_l")
    x_hbm, x_mon, x_tam = 0.0, 1.05, 2.15
    rng_a = np.random.default_rng(5)
    ax_a.scatter(x_hbm + rng_a.uniform(-0.08, 0.08, len(ctrl_bm)), ctrl_bm["B5"], s=14, facecolor=MY_PALETTE["green"], edgecolor="none", zorder=3)
    ax_a.hlines(ctrl_bm["B5"].median(), x_hbm - 0.22, x_hbm + 0.22, color="#000000", lw=1.25, zorder=4)
    ax_a.axvline(0.52, color="#E1E5EA", lw=0.48, linestyle=(0, (2.2, 1.8)), zorder=1)

    for _, r in pair14.iterrows():
        cc = CANCER_COLORS.get(r["cancer_group"], MY_PALETTE["blue"])
        ax_a.plot([x_mon, x_tam], [r["B5_mon"], r["B5_mac"]], color=cc, lw=0.58, alpha=0.68, zorder=2)
        ax_a.scatter([x_mon, x_tam], [r["B5_mon"], r["B5_mac"]], s=13, facecolor=cc, edgecolor="none", zorder=3)
    ax_a.hlines(pair14["B5_mon"].median(), x_mon - 0.22, x_mon + 0.22, color="#000000", lw=1.25, zorder=4)
    ax_a.hlines(pair14["B5_mac"].median(), x_tam - 0.22, x_tam + 0.22, color="#000000", lw=1.25, zorder=4)
    draw_sig_bracket(ax_a, x_mon, x_tam, 2.36, "4.4× surge (14/14+)\n" + r"$\mathit{P} = 1.2\times 10^{-4}$", tick_drop=0.07, text_pad=0.03, fontsize=5.0)
    ax_a.text(x_hbm, -0.20, "n=5", ha="center", va="bottom", fontsize=4.9, color="#000000")
    ax_a.text(0.5 * (x_mon + x_tam), -0.20, "n=14 pairs (Δρ=+0.16)", ha="center", va="bottom", fontsize=4.8, color="#000000")
    ax_a.set_xticks([x_hbm, x_mon, x_tam])
    ax_a.set_xticklabels(["Healthy\nBM", "Met\nMono", "Met\nTAM"], fontsize=5.4)
    ax_a.set_yticks([0.0, 1.0, 2.0])
    ax_a.set_xlim(-0.42, 2.58); ax_a.set_ylim(-0.24, 2.82)
    ax_a.set_ylabel("Mean B5 log-CP10k")

    # Panel b (Top-right wide): 20-Patient Adult Solid-Tumor Bone-Metastasis Nested Concentric Bars vs 1,000 Matched Nulls
    add_panel_letter(fig, W, H, 58.5, 150.2, "b")
    ax_b = make_ax(fig, W, H, 67.5, 100.5, 112.0, 41.5, mode="open_l")

    df_b = df20.assign(
        grp_ord=df20.apply(lambda r: (0 if r["cancer_group"] == "Breast" else (1 if r["cancer_group"] == "Lung" else (2 if r["cohort"] == "GSE266330" and r["cancer_group"] == "Renal" else (3 if r["cancer_group"] == "Esophageal" else 4)))), axis=1)
    ).sort_values(["grp_ord", "obs_adj"], ascending=[True, False]).reset_index(drop=True)

    xs_b = []
    cur_x = 0.0
    prev_g = None
    grp_spans = {}
    for _, r in df_b.iterrows():
        g = int(r["grp_ord"])
        if prev_g is not None and g != prev_g:
            cur_x += 0.65
        xs_b.append(cur_x)
        grp_spans.setdefault(g, []).append(cur_x)
        cur_x += 1.0
        prev_g = g

    ax_b.fill_between(xs_b, df_b["null_adj_q05"].to_numpy(float), df_b["null_adj_q95"].to_numpy(float), facecolor=MY_PALETTE["null_band"], edgecolor="none", zorder=1)
    ax_b.plot(xs_b, df_b["null_adj_med"].to_numpy(float), color=MY_PALETTE["grey"], lw=0.55, linestyle=(0, (2.4, 1.8)), zorder=2)
    ax_b.axhline(0.0, color="#000000", lw=0.50, zorder=2)

    for xp, (_, r) in zip(xs_b, df_b.iterrows()):
        cg = r["cancer_group"]
        ax_b.bar(xp, float(r["obs_raw"]), width=0.68, facecolor=tint(CANCER_COLORS[cg], 0.35), edgecolor="none", zorder=3)
        ax_b.bar(xp, float(r["obs_adj"]), width=0.35, facecolor=CANCER_DARK[cg], edgecolor="none", zorder=4)

    ax_b.set_xticks(xs_b)
    ax_b.set_xticklabels(df_b["short"].tolist(), fontsize=5.1, rotation=42, ha="right")
    ax_b.set_yticks([-0.4, 0.0, 0.4, 0.8])
    ax_b.set_xlim(-0.8, xs_b[-1] + 0.8); ax_b.set_ylim(-0.45, 0.84)
    ax_b.set_ylabel("Within-patient A15–B5 ρ")
    ax_b.text(0.99, 0.94, r"20/20 > 0 ($\mathit{P} = 1.9\times 10^{-6}$ vs matched null)", transform=ax_b.transAxes, ha="right", va="top", fontsize=5.2, color="#000000")

    leg_b = [
        Rectangle((0, 0), 1, 1, facecolor=tint(MY_PALETTE["blue"], 0.35), edgecolor="none", label="Outer: Raw ρ (20/20+)"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["blue_dark"], edgecolor="none", label="Inner: UMI+MT adj. (20/20+)"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["null_band"], edgecolor="none", label="1,000-set null (5–95%)"),
    ]
    ax_b.legend(handles=leg_b, frameon=False, loc="lower right", ncol=3, fontsize=4.8, handlelength=0.75, columnspacing=0.45)
    add_top_cohort_brackets(
        ax_b,
        [
            (grp_spans[0][0], grp_spans[0][-1], "Breast"),
            (grp_spans[1][0], grp_spans[1][-1], "Lung"),
            (grp_spans[2][0], grp_spans[3][-1], "Renal/Esoph. (GSE266330)"),
            (grp_spans[4][0], grp_spans[4][-1], "Renal (GSE202813)"),
        ],
        y_bracket=1.03, y_text=1.07, fontsize=5.2,
    )

    # Panel c (Bottom-left): Ordered 20-Patient Adult Bone-Metastasis B5-MHCII6 Waterfall + Cancer & A15-B5 Tracks
    add_panel_letter(fig, W, H, X_PLUMB_L, 89.5, "c")
    wf_bm = df20.sort_values("b5_mhcii_adj", ascending=False).reset_index(drop=True)

    ax_c_top = make_ax(fig, W, H, 15.0, 84.5, 58.0, 2.2, mode="off")
    for j, r in wf_bm.iterrows():
        ax_c_top.add_patch(Rectangle((j - 0.42, 0), 0.84, 1.0, facecolor=CANCER_COLORS[r["cancer_group"]], edgecolor="none"))
    ax_c_top.set_xlim(-0.6, 19.6); ax_c_top.set_ylim(0, 1)
    ax_c_top.text(-0.8, 0.5, "Cancer", ha="right", va="center", fontsize=5.3, color="#000000")

    ax_c = make_ax(fig, W, H, 15.0, 56.5, 58.0, 27.0, mode="open_l")
    ax_c.spines["bottom"].set_visible(False); ax_c.set_xticks([])
    ax_c.axhline(0.0, color="#000000", lw=0.50, zorder=3)
    for j, r in wf_bm.iterrows():
        v = float(r["b5_mhcii_adj"])
        ax_c.bar(j, v, width=0.72, facecolor=(MY_PALETTE["red"] if v >= 0 else MY_PALETTE["blue"]), edgecolor="none", zorder=2)
    ax_c.set_xlim(-0.6, 19.6); ax_c.set_ylim(-0.34, 0.40); ax_c.set_yticks([-0.2, 0.0, 0.2])
    ax_c.set_ylabel("B5–MHCII6\npartial ρ")
    ax_c.text(2.2, 0.35, "Coupled (n = 9)", fontsize=5.2, color="#000000", ha="left", va="center")
    ax_c.text(16.8, -0.29, "Decoupled (n = 11)", fontsize=5.2, color="#000000", ha="right", va="center")

    ax_c_bot = make_ax(fig, W, H, 15.0, 49.8, 58.0, 5.6, mode="frameless")
    for j, r in wf_bm.iterrows():
        v_ab = float(r["obs_adj"])
        ax_c_bot.add_patch(Rectangle((j - 0.48, -0.48), 0.96, 0.96, facecolor=DIV_CMAP((v_ab + 1.0) / 2.0), edgecolor="#FFFFFF", lw=0.40))
    ax_c_bot.set_xlim(-0.6, 19.6); ax_c_bot.set_ylim(0.5, -0.5)
    ax_c_bot.set_yticks([0]); ax_c_bot.set_yticklabels(["A15–B5"], fontsize=5.2)
    ax_c_bot.set_xticks(range(20)); ax_c_bot.set_xticklabels(wf_bm["short"].tolist(), fontsize=4.8, rotation=50, ha="right")
    ax_c_bot.tick_params(axis="y", length=0, pad=1.5); ax_c_bot.tick_params(axis="x", length=1.3, width=0.45, pad=0.8)

    # Panel d (Middle-bottom-left): Intracellular B5-High MHCII6 Gating across 20 Adult Bone Metastases
    add_panel_letter(fig, W, H, X_PLUMB_L, 38.0, "d")
    ax_d = make_ax(fig, W, H, 26.5, 9.5, 46.5, 27.5, mode="open_l")
    ax_d.spines["left"].set_visible(False); ax_d.tick_params(axis="y", length=0, pad=1.6)
    ax_d.axvline(0.0, color="#000000", lw=0.50, zorder=3)

    gate_specs = [
        ("b5hi_hypoxia_vs_mhcii_adj", "Hypoxia/glycol.", MY_PALETTE["blue"], r"18/20− ($\mathit{P}=2.6\times 10^{-4}$)"),
        ("b5hi_lipid_vs_mhcii_adj", "Lipid efflux", MY_PALETTE["grey"], "n.s."),
        ("b5hi_lyso_vs_mhcii_adj", "Lyso/V-ATPase", MY_PALETTE["grey"], "n.s."),
        ("b5hi_ifng_vs_mhcii_adj", "IFN-γ / STAT1", MY_PALETTE["red"], r"20/20+ ($\mathit{P}=1.9\times 10^{-6}$)"),
    ]
    rng_d = np.random.default_rng(19)
    for yi, (col_k, glbl, gcol, p_str) in enumerate(gate_specs):
        vals = df20[col_k].to_numpy(float)
        med = float(np.median(vals))
        q1, q3 = float(np.quantile(vals, 0.25)), float(np.quantile(vals, 0.75))
        ax_d.barh(yi, med, height=0.52, facecolor=tint(gcol, 0.35), edgecolor="none", zorder=2)
        ax_d.plot([q1, q3], [yi, yi], color="#000000", lw=0.85, zorder=4)
        ax_d.scatter(vals, yi + rng_d.uniform(-0.12, 0.12, len(vals)), s=8.0, facecolor=gcol, alpha=0.75, edgecolor="none", zorder=3)
        if p_str != "n.s.":
            tx = 0.04 if med > 0 else -0.04
            ha = "left" if med > 0 else "right"
            ax_d.text(tx, yi + 0.32, p_str, fontsize=4.7, color="#000000", ha=ha, va="bottom")

    ax_d.set_yticks(range(4)); ax_d.set_yticklabels([g[1] for g in gate_specs], fontsize=5.4)
    ax_d.set_xticks([-0.3, 0.0, 0.3, 0.6])
    ax_d.set_xlim(-0.54, 0.66); ax_d.set_ylim(-0.6, 3.85)
    ax_d.set_xlabel("Partial ρ with MHCII6 inside B5-high TAMs")

    # Panel e (Bottom-middle): 26-Gene Zero-Masked scFoundation 20-Fold LOPO vs PCA-30 + Orthogonality Gauge (84.4°)
    add_panel_letter(fig, W, H, 77.5, 89.5, "e")
    ax_e = make_ax(fig, W, H, 87.0, 42.0, 40.5, 44.5, mode="open_l")
    cols_e = ["lopo_mask26_scf_rho_AB", "lopo_mask26_pca30_rho_AB", "lopo_mask26_scf_rho_MHCII", "lopo_mask26_pca30_rho_MHCII"]
    xe = [0.0, 0.90, 2.20, 3.10]
    ce = [MY_PALETTE["red"], MY_PALETTE["grey"], MY_PALETTE["blue"], MY_PALETTE["grey"]]
    for _, rr in df20.iterrows():
        ax_e.plot([0.0, 0.90], [rr[cols_e[0]], rr[cols_e[1]]], color=MY_PALETTE["light_grey"], lw=0.48, zorder=1)
        ax_e.plot([2.20, 3.10], [rr[cols_e[2]], rr[cols_e[3]]], color=MY_PALETTE["light_grey"], lw=0.48, zorder=1)
    yge = np.linspace(0.35, 0.98, 120)
    rng_e = np.random.default_rng(7)
    for xp, ck, fc, sd in zip(xe, cols_e, ce, [-1, 1, -1, 1]):
        vs = df20[ck].to_numpy(float)
        dens = smooth_kde_curve(vs, yge, bw=0.38) * 0.26
        ax_e.fill_betweenx(yge, xp, xp + sd * dens, facecolor=fc, alpha=0.26, edgecolor="none", zorder=2)
        ax_e.scatter(xp + rng_e.uniform(-0.05, 0.05, len(vs)), vs, s=11, facecolor=fc, edgecolor="none", alpha=0.88, zorder=4)
        ax_e.hlines(np.median(vs), xp - 0.16, xp + 0.16, color="#000000", lw=1.2, zorder=5)
    draw_sig_bracket(ax_e, 2.20, 3.10, 0.96, r"$\mathit{P} = 4.8\times 10^{-5}$", tick_drop=0.025, text_pad=0.01, fontsize=5.0)
    ax_e.set_xticks(xe); ax_e.set_xticklabels(["AB\nscF", "AB\nPCA", "MHC\nscF", "MHC\nPCA"], fontsize=5.3)
    ax_e.set_yticks([0.4, 0.7, 1.0]); ax_e.set_xlim(-0.45, 3.55); ax_e.set_ylim(0.32, 1.06)
    ax_e.set_ylabel("Adult Bone-Met Mask-26 LOPO ρ")

    ax_eg = make_ax(fig, W, H, 87.0, 9.5, 40.5, 24.5, mode="closed_box")
    ax_eg.set_xlim(-1.25, 1.25); ax_eg.set_ylim(-0.32, 1.25)
    ax_eg.set_xticks([]); ax_eg.set_yticks([])
    th = np.linspace(0, np.pi, 100)
    ax_eg.plot(np.cos(th), np.sin(th), color=MY_PALETTE["light_grey"], lw=0.55)
    ang_bm = np.deg2rad(84.4)
    ax_eg.annotate("", xy=(0.92, 0.0), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.28", color=MY_PALETTE["red"], lw=0.80))
    ax_eg.annotate("", xy=(0.92 * np.cos(ang_bm), 0.92 * np.sin(ang_bm)), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.28", color=MY_PALETTE["blue"], lw=0.80))
    ax_eg.add_patch(Arc((0, 0), 0.62, 0.62, angle=0, theta1=0, theta2=84.4, color="#000000", lw=0.50))
    ax_eg.text(0.28, 0.34, "84.4°", fontsize=5.6, color="#000000", ha="left", va="bottom")
    ax_eg.text(0.0, -0.18, "Adult Bone-Met Mask-26 LOPO (cos = 0.097)", fontsize=4.9, color="#000000", ha="center", va="center")

    # Panel f (Bottom-right): 1:1 Closed-Box Zero-Shot Pediatric OS -> Adult Bone-Metastasis Transfer
    add_panel_letter(fig, W, H, 130.5, 89.5, "f")
    ax_f = make_ax(fig, W, H, 136.5, 36.5, 36.5, 36.5, mode="closed_box")
    ax_f_top = make_ax(fig, W, H, 136.5, 73.8, 36.5, 7.5, mode="off")
    ax_f_rt = make_ax(fig, W, H, 173.8, 36.5, 7.0, 36.5, mode="off")

    draw_ref_line(ax_f, 0.0, "h"); draw_ref_line(ax_f, 0.0, "v")
    for cg in ["Breast", "Lung", "Renal", "Esophageal"]:
        sub_c = df20[df20["cancer_group"] == cg]
        if len(sub_c):
            ax_f.scatter(sub_c["zeroshot_OS_to_BMet_mask26_rho_AB"], sub_c["zeroshot_OS_to_BMet_mask26_rho_MHCII"],
                         s=22, facecolor=CANCER_COLORS[cg], edgecolor="#222222", linewidth=0.40, label=f"{cg} (n={len(sub_c)})", zorder=4)

    gx_f = np.linspace(-0.05, 0.96, 150)
    dx_f = smooth_kde_curve(df20["zeroshot_OS_to_BMet_mask26_rho_AB"].to_numpy(float), gx_f, bw=0.35)
    dy_f = smooth_kde_curve(df20["zeroshot_OS_to_BMet_mask26_rho_MHCII"].to_numpy(float), gx_f, bw=0.35)
    ax_f_top.fill_between(gx_f, 0, dx_f, facecolor=MY_PALETTE["red"], alpha=0.24, edgecolor="none"); ax_f_top.plot(gx_f, dx_f, color=MY_PALETTE["red"], lw=0.68)
    ax_f_rt.fill_betweenx(gx_f, 0, dy_f, facecolor=MY_PALETTE["blue"], alpha=0.24, edgecolor="none"); ax_f_rt.plot(dy_f, gx_f, color=MY_PALETTE["blue"], lw=0.68)
    ax_f_top.set_xlim(-0.05, 0.96); ax_f_top.set_ylim(0, 1.08); ax_f_rt.set_ylim(-0.05, 0.96); ax_f_rt.set_xlim(0, 1.08)

    ax_f.text(0.04, 0.96, "Zero-shot OS → Adult Met\nAB: 20/20+ (med. 0.69)\nMHC: 20/20+ (med. 0.77)",
              transform=ax_f.transAxes, ha="left", va="top", fontsize=4.9, color="#000000")
    ax_f.set_xlim(-0.05, 0.96); ax_f.set_ylim(-0.05, 0.96)
    ax_f.set_xticks([0.0, 0.4, 0.8]); ax_f.set_yticks([0.0, 0.4, 0.8])
    ax_f.set_xlabel("Zero-shot Mask-26 AB ρ")
    ax_f.set_ylabel("Zero-shot Mask-26 MHC-II ρ")
    ax_f.legend(frameon=False, loc="lower right", fontsize=4.8, handletextpad=0.15, borderpad=0.05)

    ax_fb = make_ax(fig, W, H, 136.5, 9.5, 43.5, 19.5, mode="off")
    ax_fb.set_xlim(0, 43.5); ax_fb.set_ylim(0, 19.5)
    ax_fb.add_patch(FancyBboxPatch((0.2, 0.2), 43.1, 19.1, boxstyle="round,pad=0,rounding_size=1.0", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.50))
    ax_fb.text(2.0, 15.8, "Cross-cancer transfer summary", fontsize=5.3, color="#000000", ha="left", va="center")
    ax_fb.text(2.0, 11.4, "• Trained: 14 pediatric OS (Mask-26)", fontsize=4.8, color="#000000", ha="left", va="center")
    ax_fb.text(2.0, 7.2, "• Tested: 20 adult BC/LC/RCC/EC Met", fontsize=4.8, color="#000000", ha="left", va="center")
    ax_fb.text(2.0, 3.0, "• Zero target genes & zero retraining", fontsize=4.8, color="#000000", ha="left", va="center")

    return export_and_audit(fig, "fig8_cross_cancer_bone_metastasis")


def build_figS5() -> dict:
    """Build Supplementary Figure S5: Progressive Masking, Angular Stability vs PCA/SVD Collapse,
    Probe-Free Counterfactual Knockout Selectivity, and Endogenous Low-UMI Tertile Benchmark.
    """
    configure_rc()
    bench_sum = pd.read_csv(RES_DIR / "benchmark_all_methods_summary.tsv", sep="\t")
    bench_pt = pd.read_csv(RES_DIR / "benchmark_all_methods_patient_lopo.tsv", sep="\t")
    cf_df = pd.read_csv(RES_DIR / "counterfactual_knockout_geometry_14patients.tsv", sep="\t")

    W, H = WIDTH_MM, 112.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    # Panel a: Separate Axis 1 (AB) & Axis 2 (MHC-II) LOPO curves across all 5 masking/dropout tiers
    add_panel_letter(fig, W, H, X_PLUMB_L, 110.2, "a")
    cond_order = ["Full", "Mask20_AB", "Mask26_Dual", "Mask86_Extended", "Mask26_Drop85"]
    cond_lbls = ["Full", "M20", "M26", "M86", "M26+D85"]
    xs = np.arange(len(cond_order), dtype=float)

    for idx_t, (mcol_name, ylab, xp) in enumerate([
        ("oof_rho_AB", "Axis 1 (AB) LOPO ρ", 13.5),
        ("oof_rho_MHCII", "Axis 2 (MHC-II) LOPO ρ", 65.5),
    ]):
        ax = make_ax(fig, W, H, xp, 63.0, 41.0, 40.5, mode="open_l")
        for mkey, mlbl, col, mk, ls in [
            ("scFoundation_3072D", "scFoundation", MY_PALETTE["red"], "o", "-"),
            ("TruncatedSVD30_Ridge", "SVD-30", MY_PALETTE["blue"], "s", "--"),
            ("HVG2000_PCA30_Ridge", "HVG-PCA30", MY_PALETTE["purple"], "^", "--"),
            ("Direct3072_Gene_Ridge", "Direct 3,072g", MY_PALETTE["grey"], "D", ":"),
        ]:
            ys = [float(bench_pt[(bench_pt["method"] == mkey) & (bench_pt["condition"] == c)][mcol_name].median()) for c in cond_order]
            ax.plot(xs, ys, color=col, ls=ls, lw=1.1 if mkey == "scFoundation_3072D" else 0.8, marker=mk, ms=3.2, label=mlbl)
        ax.set_xticks(xs); ax.set_xticklabels(cond_lbls, fontsize=5.2, rotation=22, ha="right")
        ax.set_ylim(0.62, 0.98); ax.set_yticks([0.65, 0.80, 0.95])
        ax.set_ylabel(ylab)
        if idx_t == 1:
            ax.legend(frameon=False, loc="lower left", fontsize=4.8, handlelength=1.1)

    # Panel b: Within-fold latent orthogonality stability
    add_panel_letter(fig, W, H, 114.0, 110.2, "b")
    ax_b = make_ax(fig, W, H, 124.5, 63.0, 54.0, 40.5, mode="open_l")
    ax_b.axhline(90.0, color="#000000", lw=0.55, linestyle=(0, (3, 2)), zorder=1)
    for mkey, mlbl, col, mk in [
        ("scFoundation_3072D", "scFoundation 3,072D", MY_PALETTE["red"], "o"),
        ("Direct3072_Gene_Ridge", "Direct 3,072-gene", MY_PALETTE["grey"], "D"),
        ("HVG2000_PCA30_Ridge", "HVG-2000 PCA-30", MY_PALETTE["purple"], "^"),
        ("TruncatedSVD30_Ridge", "TruncatedSVD-30", MY_PALETTE["blue"], "s"),
    ]:
        sub_s = bench_sum[bench_sum["method"] == mkey].set_index("condition").loc[cond_order]
        ax_b.errorbar(xs, sub_s["angle_deg_fold_med"], yerr=0.5 * sub_s["angle_deg_fold_iqr"], color=col, marker=mk, ms=3.4, lw=0.95, capsize=1.8, label=mlbl)
    ax_b.set_xticks(xs); ax_b.set_xticklabels(cond_lbls, fontsize=5.2, rotation=22, ha="right")
    ax_b.set_ylim(73.0, 96.8); ax_b.set_yticks([75, 82.5, 90, 95])
    ax_b.set_ylabel("Fold probe angle θ (°)")
    ax_b.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.01), ncol=2, fontsize=4.6, handlelength=1.0, columnspacing=0.45)

    # Panel c: Probe-Free Counterfactual In-Silico Knockout Directional Selectivity
    add_panel_letter(fig, W, H, X_PLUMB_L, 50.5, "c")
    ax_c = make_ax(fig, W, H, 14.5, 10.5, 72.0, 35.5, mode="open_l")
    draw_ref_line(ax_c, 0.0, "h")
    x_cf = [0.0, 0.85, 2.15, 3.00]
    cols_cf = ["knockout_AB_proj_on_wAB", "knockout_AB_proj_on_wMHC", "knockout_MHC_proj_on_wMHC", "knockout_MHC_proj_on_wAB"]
    fcols_cf = [MY_PALETTE["red"], MY_PALETTE["light_grey"], MY_PALETTE["blue"], MY_PALETTE["light_grey"]]
    rng_cf = np.random.default_rng(13)
    for xp, ck, fc in zip(x_cf, cols_cf, fcols_cf):
        vs = cf_df[ck].to_numpy(float)
        ax_c.bar(xp, np.median(vs), width=0.52, facecolor=tint(fc, 0.30), edgecolor="none", zorder=2)
        ax_c.scatter(xp + rng_cf.uniform(-0.10, 0.10, len(vs)), vs, s=12, facecolor=fc, edgecolor="#222222" if fc != MY_PALETTE["light_grey"] else "none", linewidth=0.35, zorder=3)
    ax_c.text(0.42, 0.50, "In-silico KO(A15+B5)\nOn-target 14/14+", ha="center", va="bottom", fontsize=5.0, color="#000000")
    ax_c.text(2.58, 0.42, "In-silico KO(MHCII6)\nOn-target 14/14+", ha="center", va="bottom", fontsize=5.0, color="#000000")
    ax_c.text(1.50, -0.15, f"Probe-free shift angle: med. {cf_df['probe_free_angle_deg'].median():.1f}° (IQR {cf_df['probe_free_angle_deg'].quantile(0.75)-cf_df['probe_free_angle_deg'].quantile(0.25):.1f}°)", ha="center", va="bottom", fontsize=5.0, color="#000000")
    ax_c.set_xticks(x_cf)
    ax_c.set_xticklabels([
        "KO(AB)\n" + r"$\rightarrow \mathrm{w_{AB}}$",
        "KO(AB)\n" + r"$\rightarrow \mathrm{w_{MHC}}$",
        "KO(MHC)\n" + r"$\rightarrow \mathrm{w_{MHC}}$",
        "KO(MHC)\n" + r"$\rightarrow \mathrm{w_{AB}}$",
    ], fontsize=5.2)
    ax_c.set_ylim(-0.17, 0.62); ax_c.set_yticks([-0.1, 0.1, 0.3, 0.5])
    ax_c.set_ylabel("3,072D shift projection")

    # Panel d: Endogenous Low-UMI / High-Dropout Cell Tertile Paired Comparison
    add_panel_letter(fig, W, H, 94.0, 50.5, "d")
    ax_d = make_ax(fig, W, H, 105.5, 10.5, 73.0, 35.5, mode="open_l")
    s_m26 = bench_pt[(bench_pt["method"] == "scFoundation_3072D") & (bench_pt["condition"] == "Mask26_Dual")].set_index("patient_key")
    d_m26 = bench_pt[(bench_pt["method"] == "Direct3072_Gene_Ridge") & (bench_pt["condition"] == "Mask26_Dual")].set_index("patient_key").loc[s_m26.index]
    p_m26 = bench_pt[(bench_pt["method"] == "HVG2000_PCA30_Ridge") & (bench_pt["condition"] == "Mask26_Dual")].set_index("patient_key").loc[s_m26.index]

    xd = [0.0, 0.85, 1.70, 2.95, 3.80, 4.65]
    series_d = [
        (s_m26["oof_rho_AB_lowUMI_tertile"], MY_PALETTE["red"]),
        (p_m26["oof_rho_AB_lowUMI_tertile"], MY_PALETTE["purple"]),
        (d_m26["oof_rho_AB_lowUMI_tertile"], MY_PALETTE["grey"]),
        (s_m26["oof_rho_MHCII_lowUMI_tertile"], MY_PALETTE["blue"]),
        (p_m26["oof_rho_MHCII_lowUMI_tertile"], MY_PALETTE["purple"]),
        (d_m26["oof_rho_MHCII_lowUMI_tertile"], MY_PALETTE["grey"]),
    ]
    for xp, (ser, fc) in zip(xd, series_d):
        vs = ser.to_numpy(float)
        ax_d.bar(xp, np.median(vs), width=0.52, facecolor=tint(fc, 0.32), edgecolor="none", zorder=2)
        ax_d.scatter(xp + rng_cf.uniform(-0.09, 0.09, len(vs)), vs, s=11, facecolor=fc, edgecolor="none", alpha=0.88, zorder=3)
    draw_sig_bracket(ax_d, 0.0, 1.70, 0.90, "P = 0.025 (11/14+)", tick_drop=0.025, text_pad=0.01, fontsize=4.9)
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(["AB\nscF", "AB\nPCA", "AB\nDir", "MHC\nscF", "MHC\nPCA", "MHC\nDir"], fontsize=5.1)
    ax_d.set_ylim(0.45, 0.98); ax_d.set_yticks([0.5, 0.7, 0.9])
    ax_d.set_ylabel("Low-UMI tertile LOPO ρ")

    return export_and_audit(fig, "figS5_dual_masking_and_counterfactual_ablation")


if __name__ == "__main__":
    r3 = build_fig3()
    r8 = build_fig8()
    rs5 = build_figS5()
    print(json.dumps({"fig3": r3, "fig8": r8, "figS5": rs5}, indent=2))
