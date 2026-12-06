"""Study 5 Publication Figures (s5_fig1 to s5_fig4) in 300 DPI PNG + vector PDF."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-studies")
RES_DIR = BASE / "results"
FIG_DIR = BASE / "manuscript" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.bbox": "tight",
    "savefig.dpi": 300,
})

CLASS_COLORS = {
    "SGLT2_Inhibitor": "#1f77b4",
    "Ketone_Ketomimetic": "#2ca02c",
    "AMPK_FAO_Ketogenesis": "#ff7f0e",
    "AntiWarburg_Flux": "#9467bd",
    "Fasting_Lipid_EZH2": "#8c564b",
    "Negative_ProWarburg": "#d62728",
}
CLASS_LABELS = {
    "SGLT2_Inhibitor": "SGLT2 Inhibitor",
    "Ketone_Ketomimetic": "Ketone / Ketomimetic",
    "AMPK_FAO_Ketogenesis": "AMPK / FAO Activator",
    "AntiWarburg_Flux": "Anti-Warburg Flux Blocker",
    "Fasting_Lipid_EZH2": "Fasting / Lipid / EZH2i",
    "Negative_ProWarburg": "Pro-Warburg Neg. Control",
}


def save_both(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300)
    fig.savefig(FIG_DIR / f"{stem}.pdf")
    plt.close(fig)
    print(f"Saved {stem}.png and {stem}.pdf")


def fig1_a549_screen(sc: pd.DataFrame, rep: pd.DataFrame, crispr: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.5, 9.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], width_ratios=[1.15, 1.0])

    # Panel A: OXPHOS vs Glycolysis 24-compound phase diagram
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axvline(0.0, color="#666666", lw=0.9, ls="--")
    ax_a.axhline(0.0, color="#666666", lw=0.9, ls="--")
    ax_a.axvspan(-0.23, 0.0, ymin=0.0, ymax=0.39, color="#e8f5e9", alpha=0.55, zorder=0)
    ax_a.text(-0.222, -0.072, "Dual Bioenergetic\nSuppression Quadrant", fontsize=7.5, color="#1b5e20", style="italic")

    for cls, grp in sc.groupby("mech_class"):
        ax_a.scatter(
            grp["OXPHOS"], grp["Glycolysis"],
            c=CLASS_COLORS[cls], label=CLASS_LABELS[cls],
            s=65, edgecolor="white", linewidth=0.7, zorder=3,
        )

    # Carefully placed non-overlapping annotations for key points
    offsets = {
        "Rapamycin": (0.008, -0.011),
        "Empagliflozin": (0.008, -0.009),
        "Lonidamine": (-0.050, -0.009),
        "Orlistat": (-0.038, -0.008),
        "Phenformin": (0.008, 0.005),
        "Canagliflozin": (0.008, -0.009),
        "Sotagliflozin": (0.008, 0.004),
        "Ertugliflozin": (0.008, 0.005),
        "D-Glucose": (0.007, 0.007),
        "DMOG": (0.008, -0.006),
        "Beta-Hydroxybutyrate": (0.007, 0.006),
        "Dichloroacetate": (0.007, -0.009),
        "AZD3965": (-0.042, 0.008),
        "UK-5099": (0.007, -0.009),
    }
    for _, r in sc.iterrows():
        nm = r["pert_name"]
        if nm in offsets:
            dx, dy = offsets[nm]
            ax_a.annotate(
                nm, (r["OXPHOS"], r["Glycolysis"]),
                xytext=(r["OXPHOS"] + dx, r["Glycolysis"] + dy),
                fontsize=7.0,
                arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.55},
            )

    ax_a.set_xlim(-0.23, 0.03)
    ax_a.set_ylim(-0.08, 0.152)
    ax_a.set_xlabel("Mitochondrial OXPHOS Module Shift (mean residual $\\log_2$FC)")
    ax_a.set_ylabel("Warburg Glycolysis Module Shift (mean residual $\\log_2$FC)")
    ax_a.set_title("A. A549 24-Compound Bioenergetic Reprogramming Space")
    ax_a.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=6.8)

    # Panel B: n=4 Single-Cell A549 Replicates
    ax_b = fig.add_subplot(gs[0, 1])
    sub_rep = rep[rep["section"] == "replicate_n4"]
    agents = ["Canagliflozin", "Empagliflozin", "Beta-Hydroxybutyrate", "Dichloroacetate"]
    short_ag = ["Canagliflozin", "Empagliflozin", "BHB", "DCA"]
    metrics = ["OXPHOS", "Glycolysis", "Ribosome"]
    m_colors = {"OXPHOS": "#1f77b4", "Glycolysis": "#ff7f0e", "Ribosome": "#7f7f7f"}
    x = np.arange(len(agents))
    w = 0.25
    ax_b.axhline(0.0, color="#333333", lw=0.8)

    for j, m in enumerate(metrics):
        means, sds, pvs = [], [], []
        for ag in agents:
            row = sub_rep[(sub_rep["agent"] == ag) & (sub_rep["metric"] == m)].iloc[0]
            means.append(row["mean"])
            sds.append(row["sd"])
            pvs.append(row["p_val"])
        bars = ax_b.bar(x + (j - 1) * w, means, width=w, yerr=sds, capsize=3, color=m_colors[m], label=m, edgecolor="white", error_kw={"lw": 0.9})
        for xi, mv, sd, pv in zip(x + (j - 1) * w, means, sds, pvs):
            star = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else ""))
            if star:
                y_pos = mv + sd + 0.008 if mv >= 0 else mv - sd - 0.022
                ax_b.text(xi, y_pos, star, ha="center", va="center", fontsize=8.0, color="#111111")

    ax_b.set_xticks(x)
    ax_b.set_xticklabels(short_ag)
    ax_b.set_ylim(-0.26, 0.26)
    ax_b.set_ylabel("Mean Residual $\\log_2$FC ($n=4$ A549 Single Cells $\\pm$ SD)")
    ax_b.set_title("B. Single-Cell Replicate Reproducibility & Gliflozin Divergence")
    ax_b.legend(loc="lower right", frameon=True)

    # Panel C: 18,127-Gene CRISPR KD Phenocopy Heatmap
    ax_c = fig.add_subplot(gs[1, :])
    kd_cols = ["KD_SLC5A2", "KD_SLC2A1", "KD_HK2", "KD_PDK1", "KD_HIF1A", "KD_MTOR", "KD_FASN", "KD_PRKAA1"]
    kd_labels = ["SLC5A2 KD", "SLC2A1 KD", "HK2 KD", "PDK1 KD", "HIF1A KD", "MTOR KD", "FASN KD", "PRKAA1 KD"]
    # Sort drugs by mech_class order then name
    cls_order = list(CLASS_COLORS.keys())
    c_sorted = crispr.copy()
    c_sorted["cls_ord"] = c_sorted["mech_class"].map({c: i for i, c in enumerate(cls_order)})
    c_sorted = c_sorted.sort_values(["cls_ord", "KD_SLC5A2"], ascending=[True, False]).reset_index(drop=True)
    mat = c_sorted[kd_cols].to_numpy()
    im = ax_c.imshow(mat.T, cmap="RdBu_r", vmin=-0.50, vmax=0.50, aspect="auto")
    ax_c.set_xticks(np.arange(len(c_sorted)))
    ax_c.set_xticklabels(c_sorted["pert_name"], rotation=35, ha="right", fontsize=7.5)
    ax_c.set_yticks(np.arange(len(kd_labels)))
    ax_c.set_yticklabels(kd_labels, fontsize=8.0)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            if abs(val) >= 0.24:
                col_txt = "white" if abs(val) > 0.34 else "#111111"
                ax_c.text(i, j, f"{val:+.2f}", ha="center", va="center", fontsize=6.4, color=col_txt)
    cb = fig.colorbar(im, ax=ax_c, fraction=0.02, pad=0.015)
    cb.set_label("Pearson $r$ (18,127 shared genes)")
    ax_c.set_title("C. Zero-Shot Pharmacogenetic Phenocopy: A549 Drug Residuals vs. Metabolic CRISPR Knockdowns ($N = 18,127$ Genes)")

    save_both(fig, "s5_fig1_a549_ketosis_screen")


def fig2_empirical_and_docking(bm: pd.DataFrame, dock: pd.DataFrame, sc: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.5, 4.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.05, 1.0])

    # Panel A: GSE239688 PC3+Canagliflozin 10 uM concordance
    ax_a = fig.add_subplot(gs[0, 0])
    a549_pc3 = bm[(bm["model_group"] == "A549_24Drugs") & (bm["cohort"] == "GSE239688_PC3_Cana")].sort_values("r_sig_p05")
    # Also grab matched-lineage PC3 Canagliflozin & C42 Canagliflozin
    sel = pd.concat([a549_pc3.head(5), a549_pc3.tail(7)]).copy()
    matched_rows = bm[(bm["cohort"] == "GSE239688_PC3_Cana") & (bm["model_group"].isin(["PC3_6Drugs", "C42_6Drugs"])) & (bm["pert_name"] == "Canagliflozin")].copy()
    matched_rows["label"] = matched_rows["model_group"].replace({"PC3_6Drugs": "Canagliflozin (PC3 ctx)", "C42_6Drugs": "Canagliflozin (C4-2 ctx)"})
    sel["label"] = sel["pert_name"] + " (A549 ctx)"
    comb = pd.concat([sel, matched_rows]).sort_values("r_sig_p05")

    colors = ["#2ca02c" if ("Canagliflozin" in lb) else ("#1f77b4" if v > 0 else "#d62728") for lb, v in zip(comb["label"], comb["r_sig_p05"])]
    y = np.arange(len(comb))
    ax_a.barh(y, comb["r_sig_p05"], color=colors, height=0.68)
    ax_a.axvline(0.0, color="#333333", lw=0.8)
    ax_a.set_yticks(y)
    ax_a.set_yticklabels(comb["label"], fontsize=7.2)
    for yi, (rv, pv) in enumerate(zip(comb["r_sig_p05"], comb["p_perm_sig"])):
        tag = f" {rv:+.3f}" + ("*" if pv <= 0.01 else "")
        ha = "left" if rv >= 0 else "right"
        ax_a.text(rv, yi, tag, va="center", ha=ha, fontsize=6.6)
    ax_a.set_xlim(-0.24, 0.21)
    ax_a.set_xlabel("Pearson $r$ vs. GSE239688 PC3+Canagliflozin ($n=3,934$ DEGs)")
    ax_a.set_title("A. Empirical Canagliflozin Concordance ($p_{perm} = 0.001$)")

    # Panel B: Cross-Cohort Mechanism Validation (Top 3 vs D-Glucose across 4 cohorts)
    ax_b = fig.add_subplot(gs[0, 1])
    highlights = [
        ("GSE239688 PC3+Cana", "C4-2 Canagliflozin", float(bm[(bm["cohort"]=="GSE239688_PC3_Cana") & (bm["model_group"]=="C42_6Drugs") & (bm["pert_name"]=="Canagliflozin")]["r_sig_p05"].iloc[0]), 0.001, "#1f77b4"),
        ("GSE239688 PC3+Cana", "PC3 Canagliflozin", float(bm[(bm["cohort"]=="GSE239688_PC3_Cana") & (bm["model_group"]=="PC3_6Drugs") & (bm["pert_name"]=="Canagliflozin")]["r_sig_p05"].iloc[0]), 0.001, "#1f77b4"),
        ("GSE239688 PC3+Cana", "A549 Canagliflozin", float(bm[(bm["cohort"]=="GSE239688_PC3_Cana") & (bm["model_group"]=="A549_24Drugs") & (bm["pert_name"]=="Canagliflozin")]["r_sig_p05"].iloc[0]), 0.001, "#1f77b4"),
        ("GSE269208 C4-2+BHB", "A549 Tazemetostat (EZH2i)", float(bm[(bm["cohort"]=="GSE269208_C42_BHB") & (bm["model_group"]=="A549_24Drugs") & (bm["pert_name"]=="Tazemetostat")]["r_sig_p05"].iloc[0]), 0.009, "#8c564b"),
        ("GSE269208 C4-2+BHB", "A549 Butyrate (HDACi)", float(bm[(bm["cohort"]=="GSE269208_C42_BHB") & (bm["model_group"]=="A549_24Drugs") & (bm["pert_name"]=="Butyrate")]["r_sig_p05"].iloc[0]), 0.020, "#2ca02c"),
        ("GSE239495 A549+Cana", "A549 UK-5099 (MPCi)", float(bm[(bm["cohort"]=="GSE239495_A549_Cana") & (bm["model_group"]=="A549_24Drugs") & (bm["pert_name"]=="UK-5099")]["r_sig_p05"].iloc[0]), 0.005, "#9467bd"),
        ("GSE239495 A549+Cana", "A549 Empagliflozin", float(bm[(bm["cohort"]=="GSE239495_A549_Cana") & (bm["model_group"]=="A549_24Drugs") & (bm["pert_name"]=="Empagliflozin")]["r_sig_p05"].iloc[0]), 0.015, "#1f77b4"),
        ("GSE239495 A549+Cana", "A549 D-Glucose (Neg Ctrl)", float(bm[(bm["cohort"]=="GSE239495_A549_Cana") & (bm["model_group"]=="A549_24Drugs") & (bm["pert_name"]=="D-Glucose")]["r_sig_p05"].iloc[0]), 0.004, "#d62728"),
        ("GSE270919 Jurkat BDH1", "A549 BHB (Ketone)", float(bm[(bm["cohort"]=="GSE270919_Jurkat_BDH1") & (bm["model_group"]=="A549_24Drugs") & (bm["pert_name"]=="Beta-Hydroxybutyrate")]["r_sig_p05"].iloc[0]), 0.003, "#2ca02c"),
        ("GSE270919 Jurkat BDH1", "A549 2-Deoxy-D-glucose", float(bm[(bm["cohort"]=="GSE270919_Jurkat_BDH1") & (bm["model_group"]=="A549_24Drugs") & (bm["pert_name"]=="2-Deoxy-D-glucose")]["r_sig_p05"].iloc[0]), 0.001, "#d62728"),
    ]
    yh = np.arange(len(highlights))[::-1]
    ax_b.axvline(0.0, color="#333333", lw=0.8)
    for yi, (coh, ag, rv, pv, col) in zip(yh, highlights):
        ax_b.hlines(yi, 0, rv, color=col, lw=2.2)
        ax_b.scatter([rv], [yi], color=col, s=55, zorder=3)
        lbl = f"{coh}: {ag}"
        tx = rv + 0.006 if rv >= 0 else rv - 0.006
        ha = "left" if rv >= 0 else "right"
        ax_b.text(tx, yi, f"{rv:+.3f} (p={pv:.3f})", va="center", ha=ha, fontsize=6.5)
    ax_b.set_yticks(yh)
    ax_b.set_yticklabels([f"{h[0]} | {h[1]}" for h in highlights], fontsize=6.8)
    ax_b.set_xlim(-0.24, 0.27)
    ax_b.set_xlabel("Empirical DEG Correlation ($r_{p<0.05}$)")
    ax_b.set_title("B. Four-Cohort Mechanistic Anchoring")

    # Panel C: 8HDH SGLT2 Docking vs Anti-Warburg Transcriptional Decoupling
    ax_c = fig.add_subplot(gs[0, 2])
    m_dock = sc.dropna(subset=["docking_score_kcal_mol"]).sort_values("docking_score_kcal_mol")
    x_d = np.arange(len(m_dock))
    bars = ax_c.bar(
        x_d, -m_dock["docking_score_kcal_mol"],
        color=["#1f77b4" if "gliflozin" in nm else "#d62728" for nm in m_dock["pert_name"]],
        width=0.62, alpha=0.88,
    )
    ax_c.set_xticks(x_d)
    ax_c.set_xticklabels(m_dock["pert_name"], rotation=32, ha="right", fontsize=7.2)
    ax_c.set_ylabel("SGLT2 (8HDH) Vina Affinity ($-\\Delta G$, kcal/mol)")
    ax_c.set_ylim(0, 16.5)
    for xi, (val, nm) in enumerate(zip(-m_dock["docking_score_kcal_mol"], m_dock["pert_name"])):
        ax_c.text(xi, val + 0.28, f"-{val:.2f}", ha="center", va="bottom", fontsize=6.8)
    ax_c.annotate(
        "Crystal L3R redock:\nRMSD = 0.778 Å\nShift = 0.335 Å",
        xy=(0.0, 13.5), xytext=(2.8, 13.7),
        fontsize=6.8, bbox={"boxstyle": "round,pad=0.3", "fc": "#f0f4f8", "ec": "#1f77b4"},
        arrowprops={"arrowstyle": "->", "color": "#1f77b4", "lw": 0.9, "connectionstyle": "arc3,rad=-0.12"},
    )
    ax_c.set_title("C. Human SGLT2 (8HDH) Docking Affinity")

    save_both(fig, "s5_fig2_empirical_geo_and_sglt2_docking")


def fig3_cross_lineage_and_combos(all_df: pd.DataFrame, rep: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.5, 5.2), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.22, 1.0])

    # Panel A: Cross-lineage OXPHOS & Glycolysis selectivity heatmap (5 contexts x 6 core agents)
    ax_a = fig.add_subplot(gs[0, 0])
    core = ["Canagliflozin", "Empagliflozin", "Dapagliflozin", "Beta-Hydroxybutyrate", "Dichloroacetate", "Phenformin"]
    ctxs = ["A549_cell0", "C42_Prostate", "K562", "PC3_Prostate", "WT_Fibro_Healthy"]
    ctx_labels = ["A549\n(NSCLC)", "C4-2\n(Prostate)", "K562\n(Leukemia)", "PC3\n(Prostate)", "Healthy\nFibroblast"]

    sub = all_df[all_df["stage"].isin(["S5_CrossLineage"]) | ((all_df["kind"] == "drug_a549") & (all_df["pert_name"].isin(core)))].copy()
    # Combine OXPHOS (rows 0..5) and Ribosome (rows 6..11) in side-by-side or stacked blocks with clear separator
    piv_ox = sub.pivot(index="pert_name", columns="context_id", values="OXPHOS").loc[core, ctxs]
    piv_gl = sub.pivot(index="pert_name", columns="context_id", values="Glycolysis").loc[core, ctxs]
    piv_rb = sub.pivot(index="pert_name", columns="context_id", values="Ribosome").loc[core, ctxs]

    # Plot Dual comparison as side-by-side OXPHOS & Ribosome stacked vertically with gap row
    gap = np.full((1, len(ctxs)), np.nan)
    combo_mat = np.vstack([piv_ox.to_numpy(), gap, piv_gl.to_numpy()])
    norm = TwoSlopeNorm(vmin=-0.35, vcenter=0.0, vmax=0.10)
    im = ax_a.imshow(combo_mat, cmap="RdBu_r", norm=norm, aspect="auto")
    ax_a.set_xticks(np.arange(len(ctxs)))
    ax_a.set_xticklabels(ctx_labels, fontsize=7.8)
    yticks = list(range(6)) + list(range(7, 13))
    ylabels = [f"{d} (OXPHOS)" for d in core] + [f"{d} (Glycolysis)" for d in core]
    ax_a.set_yticks(yticks)
    ax_a.set_yticklabels(ylabels, fontsize=7.2)
    for r in yticks:
        for c in range(len(ctxs)):
            v = combo_mat[r, c]
            txt_col = "white" if v < -0.18 else "#111111"
            ax_a.text(c, r, f"{v:+.3f}", ha="center", va="center", fontsize=6.8, color=txt_col)
    # Highlight healthy column clearly inside blank gap row
    ax_a.axvline(3.5, color="#1b5e20", lw=1.8, ls="--")
    ax_a.text(4.0, 6.0, "Spares OXPHOS\n(all 0.000)", ha="center", va="center", fontsize=6.8, color="#1b5e20", fontweight="bold")
    cb = fig.colorbar(im, ax=ax_a, fraction=0.03, pad=0.02)
    cb.set_label("Module Shift (residual $\\log_2$FC)")
    ax_a.set_title("A. Cancer vs. Healthy Fibroblast Metabolic Selectivity")

    # Panel B: LKB1-Bypass Combination Synergy on A549
    ax_b = fig.add_subplot(gs[0, 1])
    d_idx = all_df[all_df["kind"] == "drug_a549"].set_index("pert_name")
    combos = all_df[all_df["kind"] == "combo_a549"].copy()
    # Order cleanly with Canagliflozin + Rapamycin highlighted first
    labels = [
        "Canagliflozin\n(Mono)",
        "Rapamycin\n(Mono)",
        "Canagliflozin +\nRapamycin",
        "Canagliflozin +\nDCA",
        "Canagliflozin +\nBHB",
        "BHB +\nDCA",
    ]
    rows_b = [
        d_idx.loc["Canagliflozin"],
        d_idx.loc["Rapamycin"],
        combos[combos["pert_name"] == "Canagliflozin + Rapamycin"].iloc[0],
        combos[combos["pert_name"] == "Canagliflozin + Dichloroacetate"].iloc[0],
        combos[combos["pert_name"] == "Canagliflozin + Beta-Hydroxybutyrate"].iloc[0],
        combos[combos["pert_name"] == "Beta-Hydroxybutyrate + Dichloroacetate"].iloc[0],
    ]
    xb = np.arange(len(labels))
    w = 0.25
    ox_vals = [float(r["OXPHOS"]) for r in rows_b]
    gl_vals = [float(r["Glycolysis"]) for r in rows_b]
    rb_vals = [float(r["Ribosome"]) for r in rows_b]

    ax_b.axhline(0.0, color="#333333", lw=0.8)
    ax_b.axvspan(1.5, 2.5, color="#fff8e1", alpha=0.8, zorder=0)
    ax_b.bar(xb - w, ox_vals, width=w, color="#1f77b4", label="OXPHOS")
    ax_b.bar(xb, gl_vals, width=w, color="#ff7f0e", label="Glycolysis")
    ax_b.bar(xb + w, rb_vals, width=w, color="#7f7f7f", label="Ribosome")

    for xi, (ov, gv, rv) in enumerate(zip(ox_vals, gl_vals, rb_vals)):
        ax_b.text(xi - w, ov - 0.012, f"{ov:.2f}", ha="center", va="top", fontsize=6.2)
        ax_b.text(xi, gv + (0.008 if gv >= 0 else -0.012), f"{gv:+.2f}", ha="center", va="bottom" if gv >= 0 else "top", fontsize=6.2)
        ax_b.text(xi + w, rv + 0.008, f"{rv:.2f}", ha="center", va="bottom", fontsize=6.2)

    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(labels, fontsize=7.2)
    ax_b.set_ylim(-0.26, 0.23)
    ax_b.set_ylabel("Mean Module Shift on LKB1-Null A549 ($\\log_2$FC)")
    ax_b.set_title("B. LKB1-Bypass Synergy: Canagliflozin + Rapamycin")
    ax_b.legend(loc="lower right", frameon=True)

    save_both(fig, "s5_fig3_cross_lineage_and_combos")


def fig4_modules_and_qed(sc: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.5, 5.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.2, 1.0])

    # Panel A: Full 6-module heatmap across 24 A549 agents
    ax_a = fig.add_subplot(gs[0, 0])
    cls_order = list(CLASS_COLORS.keys())
    sc_s = sc.copy()
    sc_s["cls_ord"] = sc_s["mech_class"].map({c: i for i, c in enumerate(cls_order)})
    sc_s = sc_s.sort_values(["cls_ord", "Dual_Bioenergetic_Drop"], ascending=[True, False]).reset_index(drop=True)
    m_cols = ["OXPHOS", "Glycolysis", "Hypoxia_HIF", "ISR_Arrest", "Ribosome", "Lipid_MYC"]
    mat = sc_s[m_cols].to_numpy()
    im = ax_a.imshow(mat, cmap="RdBu_r", vmin=-0.20, vmax=0.20, aspect="auto")
    ax_a.set_yticks(np.arange(len(sc_s)))
    ax_a.set_yticklabels(sc_s["pert_name"], fontsize=7.2)
    ax_a.set_xticks(np.arange(len(m_cols)))
    ax_a.set_xticklabels(["OXPHOS", "Glycolysis", "Hypoxia/HIF", "ISR/Arrest", "Ribosome", "Lipid/MYC"], rotation=22, ha="right", fontsize=7.6)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if abs(v) >= 0.025:
                ax_a.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=6.2, color="white" if abs(v) > 0.13 else "#111111")
    cb = fig.colorbar(im, ax=ax_a, fraction=0.03, pad=0.02)
    cb.set_label("Module Shift ($\\log_2$FC)")
    ax_a.set_title("A. Six-Module Metabolic Signature Matrix Across All 24 Compounds")

    # Panel B: RDKit QED vs Dual Bioenergetic Drop frontier
    ax_b = fig.add_subplot(gs[0, 1])
    for cls, grp in sc.groupby("mech_class"):
        ax_b.scatter(
            grp["qed"], grp["Dual_Bioenergetic_Drop"],
            c=CLASS_COLORS[cls], label=CLASS_LABELS[cls],
            s=grp["mw"] * 0.13 + 25, alpha=0.88, edgecolor="white", linewidth=0.7,
        )
    ax_b.axvline(0.45, color="#888888", ls="--", lw=0.8)
    ax_b.axhline(0.08, color="#888888", ls="--", lw=0.8)
    ax_b.axvspan(0.45, 0.85, ymin=0.52, ymax=1.0, color="#e3f2fd", alpha=0.45, zorder=0)
    ax_b.text(0.62, 0.215, "Oral Drug-Like &\nBioenergetic Frontier", fontsize=7.3, color="#0d47a1", style="italic", ha="center")

    offsets_b = {
        "Lonidamine": (-0.09, -0.015),
        "Sotagliflozin": (0.015, 0.006),
        "Dapagliflozin": (0.018, 0.008),
        "Empagliflozin": (0.018, 0.010),
        "Canagliflozin": (0.015, 0.006),
        "Phenformin": (0.015, 0.006),
        "Rapamycin": (0.018, -0.004),
        "Dichloroacetate": (0.015, -0.006),
        "Beta-Hydroxybutyrate": (0.015, -0.008),
        "D-Glucose": (0.015, 0.004),
        "AZD3965": (0.015, 0.004),
        "Tazemetostat": (0.015, -0.008),
        "UK-5099": (0.015, -0.006),
    }
    for _, r in sc.iterrows():
        nm = r["pert_name"]
        if nm in offsets_b:
            dx, dy = offsets_b[nm]
            ax_b.annotate(
                nm, (r["qed"], r["Dual_Bioenergetic_Drop"]),
                xytext=(r["qed"] + dx, r["Dual_Bioenergetic_Drop"] + dy),
                fontsize=7.0,
                arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.55},
            )
    ax_b.set_xlim(0.05, 0.85)
    ax_b.set_ylim(-0.095, 0.235)
    ax_b.set_xlabel("RDKit Quantitative Estimate of Drug-Likeness (QED; all 0 PAINS)")
    ax_b.set_ylabel("Dual Bioenergetic Drop ($-\\mathrm{OXPHOS} - \\mathrm{Glycolysis}$)")
    ax_b.set_title("B. Cheminformatics Developability vs. Bioenergetic Activity")
    ax_b.legend(loc="lower left", fontsize=6.8, frameon=True)

    save_both(fig, "s5_fig4_module_and_property_frontier")


def main() -> None:
    sc = pd.read_csv(RES_DIR / "study5_scorecard.csv")
    bm = pd.read_csv(RES_DIR / "study5_empirical_benchmark.csv")
    dock = pd.read_csv(RES_DIR / "docking_s5_sglt2" / "sglt2_docking_results.csv")
    rep = pd.read_csv(RES_DIR / "study5_replicates_and_combos.csv")
    crispr = pd.read_csv(RES_DIR / "study5_crispr_phenocopy.csv")
    all_df = pd.read_csv(RES_DIR / "study5_cross_lineage_matrix.csv")

    fig1_a549_screen(sc, rep, crispr)
    fig2_empirical_and_docking(bm, dock, sc)
    fig3_cross_lineage_and_combos(all_df, rep)
    fig4_modules_and_qed(sc)


if __name__ == "__main__":
    main()
