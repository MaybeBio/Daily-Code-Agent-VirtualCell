#!/usr/bin/env python3
"""Render Supplementary Figures S1-S4 (de novo 20-gene-masked macrophage re-selection, platform boundary controls, within-patient bootstrap & 98 gene deletions, and 9-section Visium maps)."""
from __future__ import annotations

import json
from pathlib import Path
import sys

from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import linregress

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import CONFIG_DIR
from figures.style_bone_figures import (
    BONE_ROOT,
    COHORT_NAMES,
    COLORS,
    DIV_CMAP,
    MM_TO_IN,
    MY_PALETTE,
    PATIENT_ORDER,
    SCORE_CMAP,
    SOURCES,
    SPRINT_OUT,
    STATE_COLORS,
    STATES,
    WIDTH_MM,
    X_PLUMB_L,
    add_frameless_colorbar,
    add_panel_letter,
    add_top_cohort_brackets,
    configure_rc,
    draw_ref_line,
    export_and_audit,
    make_ax,
    short_patient,
    smooth_kde_curve,
    uminus,
)

ROB_OUT = BONE_ROOT / "primary_osteosarcoma/robustness_outputs"
SUM_VIEWS = BONE_ROOT / "primary_osteosarcoma/summary_views"
FX_OUT = BONE_ROOT / "primary_osteosarcoma/state_analysis"
S3_DATA = BONE_ROOT / "primary_osteosarcoma/uncertainty_bootstrap"


def bottom_cohort_legend(fig: plt.Figure, W: float, H: float, y_mm: float = 1.2) -> None:
    handles = [
        Line2D([], [], ls="none", marker="o", color=COLORS[src], markeredgecolor="none", markersize=4.4, label=COHORT_NAMES[src])
        for src in SOURCES
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.50, y_mm / H),
        ncol=4,
        fontsize=5.6,
        handlelength=0.8,
        columnspacing=1.0,
        handletextpad=0.25,
    )


def build_s1() -> dict:
    """Render Supplementary Fig. S1: 4 cohort 15x5 matrices + deletion sensitivity + disjoint rainclouds."""
    plan = json.loads((CONFIG_DIR / "dual_axis_programs.json").read_text(encoding="utf-8"))
    genes_a, genes_b = plan["A15"], plan["B5"]
    pairs = pd.read_csv(ROB_OUT / "patient_cross_program_gene_pairs.tsv", sep="\t", float_precision="round_trip")
    data = pairs.loc[pairs.view.eq("primary") & pairs.metric.eq("raw_Spearman")]
    deletions = pd.read_csv(ROB_OUT / "patient_program_deletions.tsv", sep="\t", float_precision="round_trip")
    data_del = deletions.loc[deletions.view.eq("primary") & deletions.metric.eq("raw_Spearman")]
    known_b = pd.read_csv(SUM_VIEWS / "reference/known_program_panel_b_all_patients.tsv", sep="\t", na_values="NA")

    W, H = WIDTH_MM, 140.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    h_xs = [18.5, 57.5, 96.5, 135.5]
    x_pls = [X_PLUMB_L, 53.0, 92.0, 131.0]
    for i, src in enumerate(SOURCES):
        g = data.loc[data.resource_id.eq(src)]
        summary = g.groupby(["gene_A", "gene_B"]).correlation.median().unstack("gene_B").reindex(index=genes_a, columns=genes_b)
        n_pt = int(g.patient_key.nunique())
        ax = make_ax(fig, W, H, h_xs[i], 81.5, 30.5, 48.0, mode="frameless")
        sname = "Post-chemo" if src == "GSE152048" else ("NCC" if src.startswith("NCC") else src)
        add_panel_letter(fig, W, H, x_pls[i], 136.8, "abcd"[i])
        ax.set_title(f"{sname} (" + r"$\mathit{n}$" + f" = {n_pt})", fontsize=5.9, fontweight="normal", pad=2.0, color="#000000")
        arr = summary.to_numpy(dtype=float)
        for r_i in range(15):
            for c_i in range(5):
                clipped = np.clip((float(arr[r_i, c_i]) + 0.8) / 1.6, 0.0, 1.0)
                ax.add_patch(Rectangle((c_i - 0.5, r_i - 0.5), 1.0, 1.0, facecolor=DIV_CMAP(clipped), edgecolor="#FFFFFF", lw=0.60))
        ax.set_xlim(-0.5, 4.5); ax.set_ylim(14.5, -0.5)
        ax.set_xticks(range(5)); ax.set_xticklabels(genes_b, rotation=90, ha="center", va="top", fontsize=5.4, style="italic")
        ax.set_yticks(range(15))
        ax.set_yticklabels(genes_a if i == 0 else [""] * 15, fontsize=5.3, style="italic")
        ax.tick_params(axis="both", length=0, pad=1.6)

    add_frameless_colorbar(fig, W, H, 169.5, 81.5, 2.4, 48.0, title="ρ", vmin=-0.8, vmax=0.8, ticks=[-0.8, 0.0, 0.8], tick_labels=["−0.8", "0", "0.8"])

    # Panel e
    add_panel_letter(fig, W, H, X_PLUMB_L, 65.8, "e")
    ax_e = make_ax(fig, W, H, 17.5, 17.5, 83.0, 42.0, mode="open_l")
    genes_all = genes_a + genes_b
    single = data_del.loc[data_del.family.isin(["single_A", "single_B"])].copy()
    xticks_e = [i + (0.65 if i >= 15 else 0.0) for i in range(20)]
    ax_e.axhspan(-0.05, 0.05, facecolor=MY_PALETTE["null_band"], edgecolor="none", zorder=0)
    draw_ref_line(ax_e, 0.0, "h")

    for pt in PATIENT_ORDER:
        g = single.loc[single.patient_key.eq(pt)]
        src = g.resource_id.iloc[0]
        xx = np.array([genes_all.index(r.remove_A if pd.notna(r.remove_A) and str(r.remove_A) else r.remove_B) for r in g.itertuples()])
        xx_s = np.where(xx >= 15, xx + 0.65, xx)
        jitter = (PATIENT_ORDER.index(pt) - 10) / 55.0
        ax_e.scatter(xx_s + jitter, g.delta_from_original, s=8.0, facecolor=COLORS[src], edgecolor="none", alpha=0.88, zorder=3)

    for gi, gname in enumerate(genes_all):
        xp_g = xticks_e[gi]
        sub_g = single[(single["remove_A"] == gname) | (single["remove_B"] == gname)]["delta_from_original"].to_numpy(dtype=float)
        if len(sub_g):
            ax_e.hlines(float(np.median(sub_g)), xp_g - 0.25, xp_g + 0.25, color="#000000", lw=1.0, zorder=4)

    ax_e.set_xticks(xticks_e); ax_e.set_xticklabels(genes_all, rotation=90, ha="center", va="top", fontsize=5.2, style="italic")
    ax_e.set_xlim(-0.7, xticks_e[-1] + 0.7); ax_e.set_ylim(-0.13, 0.13); ax_e.set_yticks([-0.1, 0.0, 0.1])
    ax_e.set_ylabel("Δ Spearman ρ (gene removal)")
    add_top_cohort_brackets(ax_e, [(xticks_e[0], xticks_e[14], "A15 genes"), (xticks_e[15], xticks_e[19], "B5 genes")], y_bracket=1.03, y_text=1.07, fontsize=5.5)

    # Panel f
    add_panel_letter(fig, W, H, 105.0, 65.8, "f")
    ax_f = make_ax(fig, W, H, 114.0, 17.5, 64.5, 42.0, mode="open_l")
    kb_p = known_b[known_b["view"] == "primary"].copy()
    meth_order = ["depth_MT", "depth_MT_LAM9_disjoint", "depth_MT_Scar5_disjoint", "depth_MT_C1Q3_disjoint", "depth_MT_all3_disjoint"]
    meth_lbls = ["UMI +\nMT", "+LAM7\n(disj.)", "+Scar3\n(disj.)", "+C1Q3\n(disj.)", "+All 3\n(disj.)"]
    draw_ref_line(ax_f, 0.0, "h")
    yg_f = np.linspace(0.05, 0.85, 120)
    rng = np.random.default_rng(5)
    for xp, mk in enumerate(meth_order):
        sub = kb_p[kb_p["method"] == mk]
        vals = sub["rho"].to_numpy(dtype=float)
        dens = smooth_kde_curve(vals, yg_f, bw=0.35) * 0.30
        ax_f.fill_betweenx(yg_f, xp, xp - dens, facecolor=MY_PALETTE["blue"], alpha=0.20, edgecolor="none", zorder=1)
        for _, r in sub.iterrows():
            col = COLORS.get(r["resource_id"], MY_PALETTE["blue"])
            ax_f.scatter(xp + rng.uniform(0.02, 0.18), r["rho"], s=12, facecolor=col, edgecolor="none", alpha=0.90, zorder=3)
        med_v = float(np.median(vals))
        ax_f.hlines(med_v, xp - 0.22, xp + 0.22, color="#000000", lw=1.20, zorder=4)
        ax_f.text(xp, 0.87, f"{med_v:.2f}", ha="center", va="bottom", fontsize=5.2, color="#000000", clip_on=False)

    ax_f.text(-0.48, 0.87, "Med.", ha="right", va="bottom", fontsize=5.1, color="#000000", clip_on=False)
    ax_f.set_xticks(range(len(meth_order)))
    ax_f.set_xticklabels(meth_lbls, fontsize=5.4)
    ax_f.set_yticks([0.0, 0.4, 0.8])
    ax_f.set_xlim(-0.52, 4.45); ax_f.set_ylim(-0.05, 0.86)
    ax_f.set_ylabel("Conditional A15–B5 partial ρ")

    bottom_cohort_legend(fig, W, H, y_mm=1.2)
    return export_and_audit(fig, "figS1_gene_and_panel_robustness")


def build_s2() -> dict:
    """Render Supplementary Fig. S2: within-state correlations, between-state covariance parity, and assay boundary controls."""
    data = pd.read_csv(FX_OUT / "umap_display_cells.tsv.gz", sep="\t", float_precision="round_trip")
    patients = [p for p in PATIENT_ORDER[:14] if p in set(data["patient_key"])]

    corr = pd.read_csv(FX_OUT / "patient_state_correlations.tsv", sep="\t", float_precision="round_trip")
    c_sub = corr.query("variant=='full_expression' and view=='unadjusted' and method=='fixed90' and QC=='primary' and stratum=='main'")
    mat = c_sub[c_sub.state != "ALL"].pivot(index="patient_key", columns="state", values="adjusted").loc[patients, STATES]

    cov = pd.read_csv(FX_OUT / "patient_covariance_decomposition.tsv", sep="\t", float_precision="round_trip")
    cov_sub = cov.query("variant=='full_expression' and view=='unadjusted' and QC=='primary' and stratum=='main'")
    wide = cov_sub.pivot(index="patient_key", columns="method", values="between_fraction").loc[patients]

    cond = pd.read_csv(SUM_VIEWS / "context/panel_c_all_measurable_conditional_estimates.tsv", sep="\t", na_values="NA")

    W, H = WIDTH_MM, 130.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    # Row 1 Left — Panel a: 14x6 Within-State Matrix
    add_panel_letter(fig, W, H, X_PLUMB_L, 127.2, "a")
    ax_a = make_ax(fig, W, H, 13.5, 72.0, 50.0, 49.5, mode="frameless")
    arr = mat.to_numpy(dtype=float)
    for r_i in range(14):
        for c_i in range(6):
            val = arr[r_i, c_i]
            fc = DIV_CMAP((val + 1.0) / 2.0) if np.isfinite(val) else "#F1F3F5"
            ax_a.add_patch(Rectangle((c_i - 0.5, r_i - 0.5), 1.0, 1.0, facecolor=fc, edgecolor="#FFFFFF", lw=0.55))
            tcol = "#FFFFFF" if (np.isfinite(val) and abs(val) >= 0.70) else "#000000"
            ax_a.text(c_i, r_i, "NA" if not np.isfinite(val) else f"{val:.2f}", ha="center", va="center", fontsize=4.8, color=tcol)
    ax_a.set_xlim(-0.5, 5.5); ax_a.set_ylim(13.5, -0.5)
    ax_a.set_xticks(range(6)); ax_a.set_xticklabels(["C0", "C1", "C2", "C3", "C4", "U"], fontsize=5.4)
    ax_a.set_yticks(range(14)); ax_a.set_yticklabels([short_patient(p) for p in patients], fontsize=5.1)
    ax_a.tick_params(length=0, pad=1.6)
    add_frameless_colorbar(fig, W, H, 64.8, 72.0, 2.0, 49.5, title="ρ", vmin=-1.0, vmax=1.0, ticks=[-1.0, 0.0, 1.0], tick_labels=["−1", "0", "1"])

    # Row 1 Mid — Panel b: Exact 1:1 Square (46 x 46 mm) Between-State Covariance Parity
    add_panel_letter(fig, W, H, 73.5, 127.2, "b")
    ax_b = make_ax(fig, W, H, 83.5, 75.0, 46.0, 46.0, mode="closed_box")
    e_val, f_val = wide.original_RNA.to_numpy(dtype=float), wide.fixed90.to_numpy(dtype=float)
    ax_b.plot([-0.05, 0.65], [-0.05, 0.65], color=MY_PALETTE["ref_dash"], lw=0.50, linestyle=(0, (3, 2.2)), zorder=1)
    draw_ref_line(ax_b, 0.0, "h"); draw_ref_line(ax_b, 0.0, "v")
    for p_k, xv, yv in zip(patients, e_val, f_val):
        src_k = "GSE162454" if p_k.startswith("GSE162454") else ("GSE299023" if p_k.startswith("GSE299023") else "NCC")
        ax_b.scatter([xv], [yv], s=18, facecolor=COLORS[src_k], edgecolor="none", zorder=4)
    ax_b.set_xlim(-0.06, 0.64); ax_b.set_ylim(-0.06, 0.64)
    ax_b.set_xticks([0.0, 0.3, 0.6]); ax_b.set_yticks([0.0, 0.3, 0.6])
    ax_b.set_xlabel("Between-state frac. (RNA)")
    ax_b.set_ylabel("Between-state frac. (Fusion)")
    ax_b.text(0.05, 0.94, f"Med. = {np.median(f_val):.2f}\n(<18% of raw ρ)", transform=ax_b.transAxes, ha="left", va="top", fontsize=5.1, color="#000000")

    # Row 1 Right — Panel c: Assay boundaries
    add_panel_letter(fig, W, H, 133.5, 127.2, "c")
    ax_c = make_ax(fig, W, H, 142.5, 75.0, 37.5, 46.0, mode="open_l")
    cond_p = cond[cond["view"] == "primary"].reset_index(drop=True)
    cond_s = cond[cond["view"] == "strict_QC"].set_index("conditional_endpoint")
    clean_lbl_map = {
        "OsteoCAR_SJOS010930_D1:author_all_TAM_including_OC": "SJ10930",
        "OsteoCAR_SJOS012409_D1:author_nonOC_TAM": "SJ12409\nnon-OC",
        "OsteoCAR_SJOS012409_D1:author_all_TAM_including_OC": "SJ12409\nTAM",
        "OsteoCAR_SJOS012409_D1:author_OC_boundary": "SJ12409\nOC bnd",
        "OsteoCAR_SJOS013769_D1:author_all_TAM_including_OC": "SJ13769\nTAM",
        "OsteoCAR_SJOS013769_D1:author_OC_boundary": "SJ13769\nOC bnd",
        "FLEX:GSM9504298:secondary_A14": "FLEX\nA14",
    }
    eps = [clean_lbl_map.get(s, s) for s in cond_p["conditional_endpoint"]]
    r_col = "partial_rank_depth_MT"
    xp = np.arange(len(cond_p))
    draw_ref_line(ax_c, 0.0, "h")
    ax_c.plot(xp, cond_p[r_col], "o-", color=MY_PALETTE["red"], markerfacecolor=MY_PALETTE["red"],
              markeredgecolor=MY_PALETTE["charcoal"], markeredgewidth=0.45, lw=1.0, ms=3.5, label="Primary QC")
    strict_vals = [float(cond_s.loc[ep, r_col]) if ep in cond_s.index else np.nan for ep in cond_p["conditional_endpoint"]]
    ax_c.plot(xp, strict_vals, "^--", color=MY_PALETTE["blue"], markerfacecolor=MY_PALETTE["blue"],
              markeredgecolor=MY_PALETTE["charcoal"], markeredgewidth=0.45, lw=0.9, ms=3.5, label="Strict QC")
    ax_c.set_xticks(xp); ax_c.set_xticklabels(eps, fontsize=4.6, rotation=42, ha="right")
    ax_c.set_yticks([0.0, 0.3, 0.6]); ax_c.set_ylim(-0.10, 0.70)
    ax_c.set_ylabel("Adjusted ρ (A15–B5)")
    ax_c.legend(loc="upper left", ncol=1, fontsize=4.9, frameon=False)

    # Row 2 Left — Panel d: 100% Stacked Macrophage State Composition Across 14 Naive Tumors
    add_panel_letter(fig, W, H, X_PLUMB_L, 58.0, "d")
    ax_d = make_ax(fig, W, H, 14.5, 13.5, 98.0, 39.5, mode="open_l")
    st_tab = pd.crosstab(data["patient_key"], data["accepted_state"], normalize="index").reindex(index=patients, columns=STATES, fill_value=0.0) * 100.0
    xs_e = np.arange(len(patients), dtype=float)
    bot_e = np.zeros(len(patients))
    for st_full in STATES:
        vals_st = st_tab[st_full].to_numpy(dtype=float)
        ax_d.bar(xs_e, vals_st, bottom=bot_e, width=0.74, facecolor=STATE_COLORS[st_full], edgecolor="#FFFFFF", lw=0.25, label=st_full if st_full != "Unassigned" else "U")
        bot_e += vals_st
    ax_d.set_xlim(-0.6, len(patients) - 0.4); ax_d.set_ylim(0, 100); ax_d.set_yticks([0, 50, 100])
    ax_d.set_ylabel("TAM state (%)")
    ax_d.set_xticks(xs_e); ax_d.set_xticklabels([short_patient(p) for p in patients], rotation=42, ha="right", fontsize=5.2)
    ax_d.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.15), ncol=6, fontsize=5.1, handlelength=0.7, columnspacing=0.50)

    # Row 2 Right — Panel e: State-Intrinsic Median Correlation Bars
    add_panel_letter(fig, W, H, 118.5, 58.0, "e")
    ax_e = make_ax(fig, W, H, 128.0, 13.5, 51.0, 39.5, mode="open_l")
    st_short = ["C0", "C1", "C2", "C3", "C4", "U"]
    y_st = np.arange(6)[::-1]
    ax_e.spines["left"].set_visible(False)
    ax_e.tick_params(axis="y", length=0, pad=1.6)
    ax_e.axvline(0.0, color="#000000", lw=0.50, zorder=3)
    for ci_s, (st_full, yp_s) in enumerate(zip(STATES, y_st)):
        col_vals = arr[:, ci_s]
        fin = col_vals[np.isfinite(col_vals)]
        med_s = float(np.median(fin)) if len(fin) else 0.0
        npos_s = int(np.sum(fin > 0))
        ax_e.barh(yp_s, med_s, height=0.64, facecolor=STATE_COLORS[st_full], edgecolor="none", zorder=2)
        ax_e.text(0.88, yp_s, f"{npos_s}/{len(fin)}+", ha="right", va="center", fontsize=5.0, color="#000000")
    ax_e.set_yticks(y_st); ax_e.set_yticklabels(st_short, fontsize=5.4)
    ax_e.set_xticks([0.0, 0.3, 0.6]); ax_e.set_xlim(-0.05, 0.90)
    ax_e.spines["bottom"].set_bounds(0.0, 0.68)
    ax_e.set_xlabel("Within-state median ρ", loc="left")

    return export_and_audit(fig, "figS2_state_mixture_and_assay_controls")


def build_s3() -> dict:
    """Render Supplementary Fig. S3: within-patient bootstrap violins, omission sensitivity, and precision funnel."""
    effects = pd.read_csv(S3_DATA / "S3_patient_effects.tsv", sep="\t", float_precision="round_trip").set_index("patient_key").loc[PATIENT_ORDER]
    summary = pd.read_csv(S3_DATA / "S3_source_stratified_medians.tsv", sep="\t", float_precision="round_trip")
    omissions = pd.read_csv(S3_DATA / "S3_omissions.tsv", sep="\t", float_precision="round_trip")
    draws = pd.read_csv(S3_DATA / "S3_conditional_cell_bootstrap.tsv.gz", sep="\t", float_precision="round_trip")

    W, H = WIDTH_MM, 142.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    # Panel a: 21-Tumor Bootstrap Violins + Top-Aligned TAM Count n Row
    add_panel_letter(fig, W, H, X_PLUMB_L, 139.5, "a")
    axa = make_ax(fig, W, H, 15.0, 88.5, 163.5, 39.5, mode="open_l")
    x = np.arange(21, dtype=float)
    x[6:] += 0.55; x[10:] += 0.55; x[14:] += 0.95

    arrays = [draws.loc[draws.patient_key.eq(p), "correlation"].to_numpy() for p in PATIENT_ORDER]
    violin = axa.violinplot(arrays, positions=x, widths=0.72, points=160, bw_method=0.28, showmeans=False, showmedians=False, showextrema=False)
    for body, pt in zip(violin["bodies"], PATIENT_ORDER):
        body.set_facecolor(COLORS[effects.loc[pt, "resource_id"]])
        body.set_edgecolor("none"); body.set_alpha(0.32)
    for j, pt in enumerate(PATIENT_ORDER):
        row = effects.loc[pt]
        col = COLORS[row.resource_id]
        q25, q75 = np.quantile(arrays[j], [0.25, 0.75])
        axa.vlines(x[j], q25, q75, colors="#000000", linewidth=0.90, zorder=3)
        axa.scatter(x[j], row.correlation, s=15.0, facecolor=col, edgecolor="none", zorder=4)
        axa.text(x[j], 0.98, str(int(row.n_cells)), ha="center", va="bottom", fontsize=4.5, color="#000000", clip_on=False)
    axa.text(-0.65, 0.98, r"$\mathit{n}$", ha="right", va="bottom", fontsize=5.0, color="#000000", clip_on=False)

    add_top_cohort_brackets(
        axa,
        [(x[0], x[5], "GSE162454"), (x[6], x[9], "GSE299023"), (x[10], x[13], "NCC"), (x[14], x[20], "Post-chemo")],
        y_bracket=1.08, y_text=1.12, fontsize=5.6,
    )
    axa.set(xlim=(-0.7, x[-1] + 0.7), ylim=(0.0, 0.97), yticks=[0.0, 0.5, 0.9])
    axa.set_ylabel("Within-patient Spearman ρ")
    axa.set_xticks(x); axa.set_xticklabels([short_patient(p) for p in PATIENT_ORDER], rotation=42, ha="right", fontsize=5.4)

    # Panel b (Bottom-left upper): Cohort Medians
    add_panel_letter(fig, W, H, X_PLUMB_L, 74.5, "b")
    axb = make_ax(fig, W, H, 15.0, 44.5, 45.0, 26.5, mode="open_l")
    groups = [
        (SOURCES[0], "main_prechemotherapy", "GSE162454"),
        (SOURCES[1], "main_prechemotherapy", "GSE299023"),
        (SOURCES[2], "main_prechemotherapy", "NCC"),
        ("ALL_OBSERVED_SOURCES", "main_prechemotherapy", "Naive"),
        ("ALL_OBSERVED_SOURCES", "postchemotherapy_context", "Chemo"),
    ]
    bx = [0.0, 1.1, 2.2, 3.45, 4.65]
    for xpos, (scope, stratum, lbl) in zip(bx, groups):
        rows = effects.loc[effects.stratum.eq(stratum)]
        if scope != "ALL_OBSERVED_SOURCES":
            rows = rows.loc[rows.resource_id.eq(scope)]
        s = summary.loc[summary.source_scope.eq(scope) & summary.stratum.eq(stratum)].iloc[0]
        fill = MY_PALETTE["grey"] if (scope == "ALL_OBSERVED_SOURCES" and stratum == "main_prechemotherapy") else COLORS.get(scope, COLORS["GSE152048"])
        axb.bar(xpos, s.median_r, width=0.66, facecolor=fill, alpha=0.84, edgecolor="none", zorder=2)
        offs = np.linspace(-0.16, 0.16, len(rows))
        axb.scatter(xpos + offs, rows.correlation.to_numpy(), s=6.5, facecolor="#000000", edgecolor="none", zorder=4)
        axb.errorbar(xpos, s.median_r, yerr=np.array([[s.median_r - s.Q1_r], [s.Q3_r - s.median_r]]), fmt="none", color="#000000", elinewidth=0.50, capsize=1.3, capthick=0.50, zorder=5)
    axb.set(xlim=(-0.6, 5.25), ylim=(0.0, 0.95), yticks=[0.0, 0.5, 0.9])
    axb.set_ylabel("Spearman ρ")
    axb.set_xticks(bx); axb.set_xticklabels([g[2] for g in groups], rotation=28, ha="right", fontsize=5.1)

    # Panel d (Bottom-left lower): Cohort Bootstrap Ridge KDE
    add_panel_letter(fig, W, H, X_PLUMB_L, 35.5, "d")
    axd = make_ax(fig, W, H, 18.0, 13.5, 42.0, 19.5, mode="open_l")
    axd.spines["left"].set_visible(False)
    axd.tick_params(axis="y", length=0, pad=1.5)
    grid_s3 = np.linspace(0.15, 0.92, 200)
    for ri_s, src in enumerate(SOURCES[::-1]):
        pts_src = [p for p in PATIENT_ORDER if effects.loc[p, "resource_id"] == src]
        d_vals = draws.loc[draws["patient_key"].isin(pts_src), "correlation"].to_numpy(dtype=float)
        dens_s = smooth_kde_curve(d_vals, grid_s3, bw=0.22) * 0.72
        yb_s = float(ri_s)
        axd.hlines(yb_s, 0.16, 0.90, color="#D8DCE0", lw=0.40, zorder=1)
        axd.fill_between(grid_s3, yb_s, yb_s + dens_s, facecolor=COLORS[src], alpha=0.32, edgecolor="none", zorder=2)
        axd.plot(grid_s3, yb_s + dens_s, color=COLORS[src], lw=0.72, zorder=3)
    axd.set_yticks([0.28, 1.28, 2.28, 3.28])
    axd.set_yticklabels([COHORT_NAMES[s] for s in SOURCES[::-1]], fontsize=4.8)
    axd.set_xticks([0.2, 0.5, 0.8]); axd.set_xlim(0.15, 0.92); axd.set_ylim(-0.05, 3.95)
    axd.set_xlabel("Bootstrap ρ density")

    # Panel c (Bottom-mid): Omission Waterfall
    add_panel_letter(fig, W, H, 64.5, 74.5, "c")
    axc = make_ax(fig, W, H, 76.5, 13.5, 43.0, 57.5, mode="open_l")
    axc.spines["left"].set_visible(False)
    axc.tick_params(axis="y", length=0, pad=1.6)
    om_order = PATIENT_ORDER[:14] + SOURCES[:3]
    yy = np.r_[np.arange(14), 15.0 + np.arange(3)]
    y_lbls = []
    for pos, unit in zip(yy, om_order):
        row = omissions.loc[omissions.omitted.eq(unit)].iloc[0]
        src = unit if row.omit_unit == "source" else effects.loc[unit, "resource_id"]
        axc.barh(pos, row.delta_median_from_full, height=0.66, facecolor=COLORS[src], edgecolor="none")
        y_lbls.append(("NCC" if unit.startswith("NCC") else unit) if row.omit_unit == "source" else short_patient(unit))
    axc.axvline(0.0, color="#000000", lw=0.50, zorder=4)
    axc.set_yticks(yy); axc.set_yticklabels(y_lbls, fontsize=5.0)
    axc.set(xlim=(-0.08, 0.045), ylim=(18.0, -0.8), xticks=[-0.08, 0.0, 0.04])
    axc.set_xlabel("Δ naive median ρ")

    # Panel e (Bottom-right): Exact 1:1 Square (46 x 46 mm) Precision Funnel
    add_panel_letter(fig, W, H, 123.5, 74.5, "e")
    axe = make_ax(fig, W, H, 133.5, 19.5, 45.5, 45.5, mode="closed_box")
    ci_w = (effects["cell_conditional_CI95_high"] - effects["cell_conditional_CI95_low"]).to_numpy(dtype=float)
    n_c = effects["n_cells"].to_numpy(dtype=float)
    xg_f = np.geomspace(55.0, 3200.0, 120)
    lr_f = linregress(np.log10(n_c), np.log10(ci_w))
    yg_f = 10.0 ** (lr_f.intercept + lr_f.slope * np.log10(xg_f))
    axe.plot(xg_f, yg_f, color="#000000", lw=0.75, linestyle=(0, (3, 2.0)), zorder=2)
    for src in SOURCES:
        sub_e = effects[effects["resource_id"] == src]
        cw_sub = (sub_e["cell_conditional_CI95_high"] - sub_e["cell_conditional_CI95_low"]).to_numpy(dtype=float)
        axe.scatter(sub_e["n_cells"], cw_sub, s=18, facecolor=COLORS[src], edgecolor="none", zorder=4)
    axe.set_xscale("log"); axe.minorticks_off()
    axe.set_xticks([100, 500, 2000]); axe.set_xticklabels(["100", "500", "2,000"], fontsize=5.3)
    axe.set_yticks([0.1, 0.3, 0.5]); axe.set_ylim(0.02, 0.56)
    axe.set_xlabel("TAM cells per tumor (log scale)")
    axe.set_ylabel("95% bootstrap CI width")
    axe.text(0.96, 0.95, f"Slope = {uminus(f'{lr_f.slope:.2f}')}\n(~1/√" + r"$\mathit{n}$" + " scaling)",
             transform=axe.transAxes, ha="right", va="top", fontsize=5.2, color="#000000")

    bottom_cohort_legend(fig, W, H, y_mm=1.2)
    return export_and_audit(fig, "figS3_patient_uncertainty_and_meta")


def build_s4() -> dict:
    """Render Supplementary Fig. S4: 20-gene-masked macrophage re-selection overlap and 9-section Visium atlas."""
    overlap = pd.read_csv(ROB_OUT / "masked_identity_selection_overlap.tsv", sep="\t", float_precision="round_trip")
    d = overlap.loc[overlap.view.eq("primary")].set_index("patient_key").loc[PATIENT_ORDER]
    metrics = pd.read_csv(ROB_OUT / "masked_identity_patient_metrics.tsv", sep="\t", float_precision="round_trip")
    m = metrics.loc[metrics.view.eq("primary")].pivot(index="patient_key", columns="selection", values="raw_Spearman").loc[PATIENT_ORDER]
    spots = pd.read_csv(SPRINT_OUT / "spatial_and_clinical/spatial_visium/probe3_all_sections_spots.tsv", sep="\t")
    p3_sec = pd.read_csv(SPRINT_OUT / "spatial_and_clinical/spatial_visium/probe3_section_level_metrics.tsv", sep="\t").set_index("section")

    W, H = WIDTH_MM, 154.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    # Panel a: Stacked Candidate Cell Bars
    add_panel_letter(fig, W, H, X_PLUMB_L, 151.5, "a")
    ax_a = make_ax(fig, W, H, 14.5, 62.0, 44.0, 81.5, mode="open_l")
    yy = np.arange(21, dtype=float)
    yy[14:] += 0.7
    left = np.zeros(21)
    for col_name, bar_col, lbl in [("n_retained", MY_PALETTE["blue"], "Retained"), ("n_lost", MY_PALETTE["light_grey"], "Lost"), ("n_gained", MY_PALETTE["ochre"], "Gained")]:
        vals = d[col_name].to_numpy(dtype=float)
        ax_a.barh(yy, vals, left=left, height=0.68, facecolor=bar_col, edgecolor="#FFFFFF", lw=0.40, label=lbl)
        left += vals
    ax_a.set_yticks(yy); ax_a.set_yticklabels([short_patient(p) for p in PATIENT_ORDER], fontsize=5.2)
    ax_a.invert_yaxis()
    ax_a.set_xticks([0, 2500, 5000])
    ax_a.set_xlabel("Candidate cells")
    ax_a.legend(loc="lower left", bbox_to_anchor=(-0.04, 1.015), ncol=3, fontsize=5.2, handlelength=0.72, columnspacing=0.42, borderpad=0.0)

    # Panel b: Paired Robustness
    add_panel_letter(fig, W, H, 62.5, 151.5, "b")
    ax_b = make_ax(fig, W, H, 67.5, 62.0, 33.5, 81.5, mode="open_l")
    ax_b.spines["left"].set_visible(False)
    ax_b.tick_params(axis="y", length=0)
    for idx_y, pk in enumerate(PATIENT_ORDER):
        yp = yy[idx_y]
        src = d.loc[pk, "resource_id"]
        v_orig = float(m.loc[pk, "old_original"])
        v_mask = float(m.loc[pk, "masked_reference_supported"])
        ax_b.plot([v_orig, v_mask], [yp, yp], color=MY_PALETTE["light_grey"], lw=0.80, zorder=1)
        ax_b.scatter([v_orig], [yp], s=13, facecolor=MY_PALETTE["grey"], edgecolor="none", zorder=3)
        ax_b.scatter([v_mask], [yp], s=17, facecolor=COLORS[src], edgecolor="none", zorder=4)
    ax_b.set_ylim(yy[-1] + 0.65, -0.65); ax_b.set_yticks([])
    ax_b.set_xlim(0.22, 0.85); ax_b.set_xticks([0.3, 0.5, 0.7])
    ax_b.set_xlabel("Spearman ρ (A15–B5)")
    b_leg = [
        Line2D([], [], ls="", marker="o", ms=4.0, color=MY_PALETTE["grey"], markeredgecolor="none", label="Orig."),
        Line2D([], [], ls="", marker="o", ms=4.0, color=MY_PALETTE["blue"], markeredgecolor="none", label="Masked"),
    ]
    ax_b.legend(handles=b_leg, loc="lower left", bbox_to_anchor=(0.0, 1.015), ncol=2, fontsize=5.2, handletextpad=0.2, columnspacing=0.45, borderpad=0.0)

    # Panel c: 3x3 Small-Multiples 9-Section Visium B5 Atlas
    add_panel_letter(fig, W, H, 106.0, 151.5, "c", tag="Visium B5 atlas (PT1–PT9)")
    secs = [f"PT{i}" for i in range(1, 10)]
    gx0, gy0 = 109.0, 62.0
    cw, ch, gapx, gapy = 21.5, 24.5, 2.2, 4.0
    for idx_s, pt_s in enumerate(secs):
        rr, cc = divmod(idx_s, 3)
        xp = gx0 + cc * (cw + gapx)
        yp = gy0 + (2 - rr) * (ch + gapy)
        ax_s = make_ax(fig, W, H, xp, yp, cw, ch, mode="off")
        sub = spots[spots["section"] == pt_s]
        v0, v1 = sub["B5"].quantile(0.03), sub["B5"].quantile(0.97)
        ax_s.scatter(sub["pxl_col"], sub["pxl_row"], c=np.clip(sub["B5"], v0, v1), cmap=SCORE_CMAP, vmin=v0, vmax=v1, s=1.3, edgecolor="none", rasterized=False)
        ax_s.invert_yaxis(); ax_s.set_aspect("equal")
        r_ab = float(p3_sec.loc[pt_s, "rho_A15_B5_raw"])
        ax_s.set_title(f"{pt_s} (ρ={r_ab:.2f})", fontsize=5.3, fontweight="normal", pad=1.0, color="#000000")

    # Panel d: Exact 1:1 Square (38 x 38 mm) Parity Scatter
    add_panel_letter(fig, W, H, X_PLUMB_L, 51.5, "d")
    ax_d = make_ax(fig, W, H, 18.0, 11.5, 38.0, 38.0, mode="closed_box")
    x_or = m["old_original"].to_numpy(dtype=float)
    y_mk = m["masked_reference_supported"].to_numpy(dtype=float)
    lr_m = linregress(x_or, y_mk)
    ax_d.plot([0.25, 0.85], [0.25, 0.85], color=MY_PALETTE["ref_dash"], lw=0.50, linestyle=(0, (3, 2.2)), zorder=1)
    for src in SOURCES:
        pts_s = [p for p in PATIENT_ORDER if d.loc[p, "resource_id"] == src]
        ax_d.scatter(m.loc[pts_s, "old_original"], m.loc[pts_s, "masked_reference_supported"],
                     s=18, facecolor=COLORS[src], edgecolor="none", zorder=4)
    ax_d.set_xlim(0.28, 0.84); ax_d.set_ylim(0.28, 0.84)
    ax_d.set_xticks([0.3, 0.5, 0.7]); ax_d.set_yticks([0.3, 0.5, 0.7])
    ax_d.set_xlabel("Original selection A15–B5 ρ")
    ax_d.set_ylabel("20-gene-masked ρ")
    ax_d.text(0.04, 0.95, f"r = {lr_m.rvalue:.2f}\n" + r"$\mathit{P}$" + f" = {lr_m.pvalue:.1e}",
              transform=ax_d.transAxes, ha="left", va="top", fontsize=5.1, color="#000000")

    # Panel e: Cohort Jaccard Overlap Raincloud
    add_panel_letter(fig, W, H, 65.5, 51.5, "e")
    ax_e = make_ax(fig, W, H, 76.5, 11.5, 101.5, 36.5, mode="open_l")
    yg_j = np.linspace(0.15, 0.98, 120)
    rng_j = np.random.default_rng(11)
    for xp_j, src in enumerate(SOURCES):
        sub_j = d[d["resource_id"] == src]["Jaccard"].to_numpy(dtype=float)
        dens_j = smooth_kde_curve(sub_j, yg_j, bw=0.42) * 0.28
        ax_e.fill_betweenx(yg_j, xp_j, xp_j - dens_j, facecolor=COLORS[src], alpha=0.28, edgecolor="none", zorder=1)
        ax_e.scatter(xp_j + rng_j.uniform(0.02, 0.16, size=len(sub_j)), sub_j, s=15, facecolor=COLORS[src], edgecolor="none", zorder=3)
        med_j = float(np.median(sub_j))
        ax_e.hlines(med_j, xp_j - 0.20, xp_j + 0.20, color="#000000", lw=1.20, zorder=4)
        ax_e.text(xp_j, 1.02, f"{med_j:.2f}", ha="center", va="bottom", fontsize=5.2, color="#000000", clip_on=False)
    ax_e.text(-0.45, 1.02, "Med.", ha="right", va="bottom", fontsize=5.1, color="#000000", clip_on=False)
    ax_e.set_xticks(range(4)); ax_e.set_xticklabels([COHORT_NAMES[s] for s in SOURCES], fontsize=5.5)
    ax_e.set_yticks([0.2, 0.6, 1.0]); ax_e.set_xlim(-0.5, 3.45); ax_e.set_ylim(0.10, 1.01)
    ax_e.set_ylabel("Candidate Jaccard overlap")

    bottom_cohort_legend(fig, W, H, y_mm=1.2)
    return export_and_audit(fig, "figS4_masked_identity_and_visium_atlas")


def main() -> None:
    configure_rc()
    audits = [build_s1(), build_s2(), build_s3(), build_s4()]
    print(json.dumps(audits, indent=2))


if __name__ == "__main__":
    main()
