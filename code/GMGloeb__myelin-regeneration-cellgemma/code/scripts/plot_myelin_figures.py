"""Step 5: Generate 4 Publication Figures (mr_fig1 to mr_fig4) in 300 DPI PNG + Vector PDF."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-myelin-regeneration")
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
    "legend.fontsize": 7.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.bbox": "tight",
    "savefig.dpi": 300,
})

CLASS_COLORS = {
    "Muscarinic_Histamine_Remyel": "#1f77b4",
    "Sterol_EBP_CYP51": "#9467bd",
    "Nuclear_Thyroid_Sirtuin": "#2ca02c",
    "Wnt_AMPK_Metabolic": "#ff7f0e",
    "Pyroptosis_Glial_Buffer": "#17becf",
    "Negative_Demyel_Pyro": "#d62728",
}
CLASS_LABELS = {
    "Muscarinic_Histamine_Remyel": "Muscarinic / Histamine",
    "Sterol_EBP_CYP51": "Sterol (EBP / CYP51)",
    "Nuclear_Thyroid_Sirtuin": "Nuclear / Thyroid / Sirtuin",
    "Wnt_AMPK_Metabolic": "Wnt / AMPK / Metabolic",
    "Pyroptosis_Glial_Buffer": "Pyroptosis / Glial Buffer",
    "Negative_Demyel_Pyro": "Demyelination / ATP Control",
}


def save_both(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300)
    fig.savefig(FIG_DIR / f"{stem}.pdf")
    plt.close(fig)
    print(f"Saved {stem}.png and {stem}.pdf")


def fig1_rrms_screen_and_crispr(sc: pd.DataFrame, cr: pd.DataFrame, crispr: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.5, 9.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], width_ratios=[1.15, 1.0])

    # Panel A: 24-compound RRMS OPC Screen: Anti_Pyro_OPC_Score vs Pyroptosis alignment (r_pyro_uncentered)
    ax_a = fig.add_subplot(gs[0, 0])
    sc_act = sc[sc["n_active_genes"] >= 60].copy()
    ax_a.axvline(0.0, color="#666666", lw=0.9, ls="--")
    ax_a.axhline(0.15, color="#666666", lw=0.9, ls="--")
    ax_a.axvspan(-0.13, 0.0, ymin=0.45, ymax=1.0, color="#e8f5e9", alpha=0.55, zorder=0)
    ax_a.text(-0.123, 0.318, "Pro-Remyelination &\nPyroptosis-Sparing Quadrant", fontsize=7.3, color="#1b5e20", style="italic")

    for cls, grp in sc_act.groupby("mech_class"):
        ax_a.scatter(
            grp["r_pyro_uncentered"], grp["Anti_Pyro_OPC_Score"],
            c=CLASS_COLORS[cls], label=CLASS_LABELS[cls],
            s=65, edgecolor="white", linewidth=0.7, zorder=3,
        )

    offsets = {
        "Dimethyl fumarate": (0.012, -0.006),
        "Tamoxifen": (0.006, 0.015),
        "Sobetirome": (0.010, -0.022),
        "Liothyronine": (-0.032, -0.018),
        "JNJ-47965567": (0.010, 0.018),
        "Bexarotene": (0.007, 0.013),
        "TUDCA": (0.006, -0.015),
        "Metformin": (-0.008, -0.022),
        "Bazedoxifene": (-0.030, -0.022),
        "U18666A": (-0.022, -0.022),
        "Clemastine": (-0.022, -0.022),
        "TASIN-1": (-0.032, 0.010),
        "Nicotinamide": (-0.025, 0.012),
        "Cuprizone": (-0.012, 0.016),
    }
    for _, r in sc_act.iterrows():
        nm = r["pert_name"]
        if nm in offsets:
            dx, dy = offsets[nm]
            ax_a.annotate(
                nm, (r["r_pyro_uncentered"], r["Anti_Pyro_OPC_Score"]),
                xytext=(r["r_pyro_uncentered"] + dx, r["Anti_Pyro_OPC_Score"] + dy),
                fontsize=6.9,
                arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.55},
            )

    ax_a.set_xlim(-0.13, 0.095)
    ax_a.set_ylim(-0.01, 0.355)
    ax_a.set_xlabel("Correlation vs. GSE268150 Clinical Pyroptosis Signature ($r_{\\mathrm{pyro}}$)")
    ax_a.set_ylabel("Remyelination OPC Exit & Cytoprotection Score")
    ax_a.set_title("A. Human RRMS Patient OPC Screen: Efficacy vs. Pyroptosis Risk")
    ax_a.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.92, fontsize=6.6)

    # Panel B: 4-Neural-Context Robustness (n=4 human CNS/OPC baselines per anchor)
    ax_b = fig.add_subplot(gs[0, 1])
    sub_n4 = cr[cr["section"] == "neural_n4"]
    agents = ["Sobetirome", "Clemastine", "JNJ-47965567", "Miconazole", "Bazedoxifene", "TASIN-1"]
    short_ag = ["Sobetirome", "Clemastine", "JNJ-4796", "Miconazole", "Bazedoxifene", "TASIN-1"]
    metrics = ["Progenitor_Exit", "r_opc_rescue_uncentered", "r_pyro_uncentered"]
    m_labels = {"Progenitor_Exit": "Progenitor Exit", "r_opc_rescue_uncentered": "Healthy OPC Rescue r", "r_pyro_uncentered": "Pyroptosis r (GSE268150)"}
    m_colors = {"Progenitor_Exit": "#2ca02c", "r_opc_rescue_uncentered": "#1f77b4", "r_pyro_uncentered": "#d62728"}
    x = np.arange(len(agents))
    w = 0.26
    ax_b.axhline(0.0, color="#333333", lw=0.8)
    for j, m in enumerate(metrics):
        means, sds, pvs = [], [], []
        for ag in agents:
            row = sub_n4[(sub_n4["agent"] == ag) & (sub_n4["metric"] == m)].iloc[0]
            means.append(row["mean_or_obs"])
            sds.append(row["sd_or_expected"])
            pvs.append(row["p_val"])
        ax_b.bar(x + (j - 1) * w, means, width=w, yerr=sds, capsize=2.5, color=m_colors[m], label=m_labels[m], edgecolor="white", error_kw={"lw": 0.85})
        for xi, mv, sd, pv in zip(x + (j - 1) * w, means, sds, pvs):
            if pv < 0.05:
                yp = mv + sd + 0.012 if mv >= 0 else mv - sd - 0.018
                ax_b.text(xi, yp, "*", ha="center", va="center", fontsize=9.0, fontweight="bold")

    ax_b.set_xticks(x)
    ax_b.set_xticklabels(short_ag, rotation=18, ha="right")
    ax_b.set_ylim(-0.12, 0.24)
    ax_b.set_ylabel("Mean Value Across 4 Human Neural Contexts ($\\pm$ SD)")
    ax_b.set_title("B. Cross-Cohort Neural Reproducibility (RRMS, SPMS, Organoid, Ctrl)")
    ax_b.legend(loc="upper right", frameon=True, fontsize=6.8)

    # Panel C: 18,127-Gene CRISPR KD Phenocopy Heatmap
    ax_c = fig.add_subplot(gs[1, :])
    kd_cols = ["KD_EBP", "KD_CYP51A1", "KD_LSS", "KD_SREBF2", "KD_CHRM1", "KD_LINGO1", "KD_SIRT2", "KD_MYRF"]
    kd_labels = ["EBP KD", "CYP51A1 KD", "LSS KD", "SREBF2 KD", "CHRM1 KD", "LINGO1 KD", "SIRT2 KD", "MYRF KD"]
    c_sorted = crispr.sort_values("KD_EBP", ascending=False).reset_index(drop=True)
    mat = c_sorted[kd_cols].to_numpy()
    im = ax_c.imshow(mat.T, cmap="RdBu_r", vmin=-0.50, vmax=0.50, aspect="auto")
    ax_c.set_xticks(np.arange(len(c_sorted)))
    ax_c.set_xticklabels(c_sorted["pert_name"], rotation=32, ha="right", fontsize=7.3)
    ax_c.set_yticks(np.arange(len(kd_labels)))
    ax_c.set_yticklabels(kd_labels, fontsize=7.8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            if abs(val) >= 0.16:
                ax_c.text(i, j, f"{val:+.2f}", ha="center", va="center", fontsize=6.2, color="white" if abs(val) > 0.34 else "#111111")
    cb = fig.colorbar(im, ax=ax_c, fraction=0.02, pad=0.015)
    cb.set_label("Pearson $r$ (18,127 shared genes)")
    ax_c.set_title("C. Zero-Shot Pharmacogenetic Phenocopy: RRMS OPC Drugs vs. Sterol & Remyelination CRISPR Knockdowns")

    save_both(fig, "mr_fig1_rrms_screen_and_crispr")


def fig2_empirical_and_multitarget_docking(bm: pd.DataFrame, sc: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.5, 5.0), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.05, 1.0])

    # Panel A: GSE330029 Healthy OPC Rescue (8,536 DEGs)
    ax_a = fig.add_subplot(gs[0, 0])
    opc_bm = bm[(bm["cohort"] == "GSE330029_Healthy_OPC_Rescue") & (bm["model_group"].isin(["RRMS_OPC_Drugs", "SPMS_OPC_6Drugs"]))].copy()
    # Select informative top and bottom agents
    rrms_o = opc_bm[opc_bm["model_group"] == "RRMS_OPC_Drugs"].sort_values("r_sig_p05")
    spms_sobe = opc_bm[(opc_bm["model_group"] == "SPMS_OPC_6Drugs") & (opc_bm["pert_name"] == "Sobetirome")].copy()
    rrms_o["label"] = rrms_o["pert_name"] + " (RRMS OPC)"
    spms_sobe["label"] = "Sobetirome (SPMS OPC)"
    sel = pd.concat([rrms_o.head(4), rrms_o.tail(6), spms_sobe]).sort_values("r_sig_p05")
    colors = ["#2ca02c" if ("Sobetirome" in lb or "Liothyronine" in lb or "U18666A" in lb) else ("#1f77b4" if v > 0 else "#d62728") for lb, v in zip(sel["label"], sel["r_sig_p05"])]
    y = np.arange(len(sel))
    ax_a.barh(y, sel["r_sig_p05"], color=colors, height=0.66)
    ax_a.axvline(0.0, color="#333333", lw=0.8)
    ax_a.set_yticks(y)
    ax_a.set_yticklabels(sel["label"], fontsize=7.0)
    for yi, (rv, pv) in enumerate(zip(sel["r_sig_p05"], sel["p_perm_sig"])):
        ha = "left" if rv >= 0 else "right"
        ax_a.text(rv, yi, f" {rv:+.3f}" + ("*" if pv <= 0.01 else ""), va="center", ha=ha, fontsize=6.5)
    ax_a.set_xlim(-0.095, 0.128)
    ax_a.set_xlabel("Pearson $r$ vs. GSE330029 Healthy OPC Rescue ($n=8,536$ DEGs)")
    ax_a.set_title("A. Healthy Human OPC Transcriptome Restoration")

    # Panel B: Cross-Cohort Mechanistic Validation across GSE297672, GSE268150, GSE298674
    ax_b = fig.add_subplot(gs[0, 1])
    highlights = [
        ("GSE297672 Organoid+Clem", "ATP-Myeloid Bazedoxifene", 0.0819, 0.003, "#9467bd"),
        ("GSE297672 Organoid+Clem", "RRMS OPC Ketoconazole", 0.0617, 0.010, "#9467bd"),
        ("GSE297672 Organoid+Clem", "ATP-Myeloid Clemastine", 0.0544, 0.026, "#1f77b4"),
        ("GSE297672 Organoid+Clem", "ATP-Myeloid Sobetirome", -0.1170, 0.001, "#d62728"),
        ("GSE297672 Remyel vs Demyel", "Ctrl OPC Clemastine", 0.0482, 0.006, "#1f77b4"),
        ("GSE297672 Remyel vs Demyel", "Ctrl OPC Sobetirome", 0.0478, 0.004, "#2ca02c"),
        ("GSE298674 Astro Remyel", "Organoid Sobetirome", 0.0810, 0.001, "#2ca02c"),
        ("GSE268150 Pyroptosis", "RRMS OPC Oxybutynin", 0.0930, 0.039, "#ff7f0e"),
        ("GSE268150 Pyroptosis", "Ctrl OPC Sobetirome", -0.0815, 0.050, "#17becf"),
        ("GSE268150 Pyroptosis", "RRMS OPC Dimethyl fumarate", -0.0849, 0.043, "#17becf"),
    ]
    yh = np.arange(len(highlights))[::-1]
    ax_b.axvline(0.0, color="#333333", lw=0.8)
    for yi, (coh, ag, rv, pv, col) in zip(yh, highlights):
        ax_b.hlines(yi, 0, rv, color=col, lw=2.2)
        ax_b.scatter([rv], [yi], color=col, s=55, zorder=3)
        tx = rv + 0.006 if rv >= 0 else rv - 0.006
        ha = "left" if rv >= 0 else "right"
        ax_b.text(tx, yi, f"{rv:+.3f} (p={pv:.3f})", va="center", ha=ha, fontsize=6.4)
    ax_b.set_yticks(yh)
    ax_b.set_yticklabels([f"{h[0]} | {h[1]}" for h in highlights], fontsize=6.6)
    ax_b.set_xlim(-0.245, 0.20)
    ax_b.set_xlabel("Empirical DEG Correlation ($r_{p<0.05}$)")
    ax_b.set_title("B. Organoid, Astrocyte, & Pyroptosis Anchoring")

    # Panel C: Dual-Target Selectivity: EBP (6OHT) vs CHRM1 (5CXV) Docking
    ax_c = fig.add_subplot(gs[0, 2])
    dk = sc.dropna(subset=["vina_ebp_6OHT"]).copy()
    ax_c.plot([6.8, 11.4], [6.8, 11.4], ls="--", color="#888888", lw=0.9, label="1:1 Parity")
    for _, r in dk.iterrows():
        col = CLASS_COLORS[r["mech_class"]]
        ax_c.scatter(-r["vina_chrm1_5CXV"], -r["vina_ebp_6OHT"], c=col, s=70, edgecolor="white", linewidth=0.7, zorder=3)
    offs_d = {
        "Ketoconazole": (-0.65, 0.15),
        "U18666A": (-0.30, 0.18),
        "TASIN-1": (-0.12, 0.22),
        "Tamoxifen": (0.12, 0.10),
        "Clemastine": (0.14, -0.06),
        "Oxybutynin": (0.12, -0.18),
        "Benztropine": (-1.30, 0.16),
        "Bazedoxifene": (-0.35, 0.25),
        "Miconazole": (0.20, -0.18),
        "Quetiapine": (-0.18, -0.32),
    }
    for _, r in dk.iterrows():
        nm = r["pert_name"]
        dx, dy = offs_d.get(nm, (0.08, 0.08))
        ax_c.annotate(
            nm, (-r["vina_chrm1_5CXV"], -r["vina_ebp_6OHT"]),
            xytext=(-r["vina_chrm1_5CXV"] + dx, -r["vina_ebp_6OHT"] + dy),
            fontsize=6.7, arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.5},
        )
    ax_c.text(7.0, 10.65, "EBP-Selective Region\n(6OHT RMSD: 1.215 Å)", fontsize=6.8, color="#4a148c", style="italic")
    ax_c.text(9.05, 7.2, "Muscarinic M1-\nSelective Region", fontsize=6.8, color="#0d47a1", style="italic")
    ax_c.set_xlim(6.8, 11.2)
    ax_c.set_ylim(7.0, 11.5)
    ax_c.set_xlabel("Human CHRM1 (5CXV) Affinity ($-\\Delta G$, kcal/mol)")
    ax_c.set_ylabel("Human EBP (6OHT) Affinity ($-\\Delta G$, kcal/mol)")
    ax_c.set_title("C. EBP vs. M1 Muscarinic Target Selectivity")

    save_both(fig, "mr_fig2_empirical_and_multitarget_docking")


def fig3_pyroptosis_rescue_and_lineages(all_df: pd.DataFrame, cr: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.5, 5.2), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.05])

    # Panel A: 6-Context Cross-Lineage Progenitor Exit & Inflammasome Matrix
    ax_a = fig.add_subplot(gs[0, 0])
    core6 = ["Sobetirome", "Clemastine", "Bazedoxifene", "TASIN-1", "Miconazole", "JNJ-47965567"]
    ctxs = ["RRMS_OPC", "SPMS_OPC", "Demyel_Organoid", "Ctrl_OPC", "ATP_Myeloid", "Reactive_Astrocyte"]
    ctx_lbs = ["RRMS\nOPC", "SPMS\nOPC", "Demyel\nOrganoid", "Ctrl\nOPC", "ATP\nMyeloid", "Reactive\nAstrocyte"]

    sub = all_df[all_df["pert_name"].isin(core6) & (~all_df["kind"].str.startswith("combo"))].copy()
    piv_exit = sub.pivot(index="pert_name", columns="context_id", values="Progenitor_Exit").loc[core6, ctxs]
    piv_inf = sub.pivot(index="pert_name", columns="context_id", values="Inflam_Antigen_Myeloid").loc[core6, ctxs]
    gap = np.full((1, len(ctxs)), np.nan)
    cmat = np.vstack([piv_exit.to_numpy(), gap, piv_inf.to_numpy()])
    norm = TwoSlopeNorm(vmin=-0.12, vcenter=0.0, vmax=0.22)
    im = ax_a.imshow(cmat, cmap="RdBu_r", norm=norm, aspect="auto")
    ax_a.set_xticks(np.arange(len(ctxs)))
    ax_a.set_xticklabels(ctx_lbs, fontsize=7.4)
    yticks = list(range(6)) + list(range(7, 13))
    ax_a.set_yticks(yticks)
    ax_a.set_yticklabels([f"{d} (Prog. Exit)" for d in core6] + [f"{d} (Inflam/Pyro)" for d in core6], fontsize=7.0)
    for r in yticks:
        for c in range(len(ctxs)):
            v = cmat[r, c]
            tcol = "white" if v > 0.14 or v < -0.09 else "#111111"
            ax_a.text(c, r, f"{v:+.3f}", ha="center", va="center", fontsize=6.4, color=tcol)
    ax_a.axvline(3.5, color="#333333", lw=1.4, ls="--")
    ax_a.text(4.5, 6.0, "Non-OPC Immune & Glial Lineages", ha="center", va="center", fontsize=6.9, fontweight="bold", color="#333333")
    cb = fig.colorbar(im, ax=ax_a, fraction=0.03, pad=0.02)
    cb.set_label("Module Shift (residual $\\log_2$FC)")
    ax_a.set_title("A. Six-Context Lineage Specificity & Inflammatory Profile")

    # Panel B: Clemastine Pyroptosis Reversal Across Combinations (RRMS_OPC & ATP_Myeloid)
    ax_b = fig.add_subplot(gs[0, 1])
    sub_c = cr[(cr["metric"] == "r_pyro_uncentered") & (cr["section"].str.startswith("combo_"))].copy()
    # Include Clemastine baselines cleanly
    clem_rrms = float(all_df[(all_df["kind"] == "drug_rrms_opc") & (all_df["pert_name"] == "Clemastine")]["r_pyro_uncentered"].iloc[0])
    clem_atp = float(all_df[(all_df["kind"] == "ctx_ATP_Myeloid") & (all_df["pert_name"] == "Clemastine")]["r_pyro_uncentered"].iloc[0])
    plot_items = [
        ("Clemastine Mono (RRMS OPC)", clem_rrms, "#d62728"),
        ("Clem + JNJ-47965567 (RRMS OPC)", float(sub_c[(sub_c["context_id"]=="RRMS_OPC") & (sub_c["agent"]=="Clemastine + JNJ-47965567")]["mean_or_obs"].iloc[0]), "#2ca02c"),
        ("Clem + MCC950 (RRMS OPC)", float(sub_c[(sub_c["context_id"]=="RRMS_OPC") & (sub_c["agent"]=="Clemastine + MCC950")]["mean_or_obs"].iloc[0]), "#17becf"),
        ("Clem + DMF (RRMS OPC)", float(sub_c[(sub_c["context_id"]=="RRMS_OPC") & (sub_c["agent"]=="Clemastine + Dimethyl fumarate")]["mean_or_obs"].iloc[0]), "#ff7f0e"),
        ("Metformin + Clem (RRMS OPC)", float(sub_c[(sub_c["context_id"]=="RRMS_OPC") & (sub_c["agent"]=="Metformin + Clemastine")]["mean_or_obs"].iloc[0]), "#ff7f0e"),
        ("Bazedoxifene + Sobetirome (RRMS)", float(sub_c[(sub_c["context_id"]=="RRMS_OPC") & (sub_c["agent"]=="Bazedoxifene + Sobetirome")]["mean_or_obs"].iloc[0]), "#9467bd"),
        ("Clemastine Mono (ATP Myeloid)", clem_atp, "#d62728"),
        ("Clem + JNJ-47965567 (ATP Myeloid)", float(sub_c[(sub_c["context_id"]=="ATP_Myeloid") & (sub_c["agent"]=="Clemastine + JNJ-47965567")]["mean_or_obs"].iloc[0]), "#2ca02c"),
        ("Clem + MCC950 (ATP Myeloid)", float(sub_c[(sub_c["context_id"]=="ATP_Myeloid") & (sub_c["agent"]=="Clemastine + MCC950")]["mean_or_obs"].iloc[0]), "#17becf"),
        ("Clem + DMF (ATP Myeloid)", float(sub_c[(sub_c["context_id"]=="ATP_Myeloid") & (sub_c["agent"]=="Clemastine + Dimethyl fumarate")]["mean_or_obs"].iloc[0]), "#ff7f0e"),
    ]
    yb = np.arange(len(plot_items))[::-1]
    ax_b.axvline(0.0, color="#333333", lw=0.8)
    ax_b.axhspan(3.5, 4.5, color="#f5f5f5", alpha=0.0)
    ax_b.axhline(3.5, color="#888888", ls="--", lw=0.9)
    for yi, (lbl, rv, col) in zip(yb, plot_items):
        ax_b.barh(yi, rv, color=col, height=0.65)
        ha = "left" if rv >= 0 else "right"
        tx = rv + 0.004 if rv >= 0 else rv - 0.004
        star = "*" if (rv < -0.10) else ""
        ax_b.text(tx, yi, f"{rv:+.3f}{star}", va="center", ha=ha, fontsize=6.7)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([p[0] for p in plot_items], fontsize=7.0)
    ax_b.set_xlim(-0.18, 0.13)
    ax_b.set_xlabel("Correlation vs. GSE268150 Clinical Pyroptosis Signature ($r_{\\mathrm{pyro}}$)")
    ax_b.set_title("B. P2RX7 / NLRP3 Blockade Reverses Clemastine Pyroptosis Signature")

    save_both(fig, "mr_fig3_pyroptosis_rescue_and_lineages")


def fig4_modules_and_qed(sc: pd.DataFrame, all_df: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.5, 5.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.2, 1.0])

    # Panel A: 6-module heatmap across all 24 RRMS_OPC compounds
    ax_a = fig.add_subplot(gs[0, 0])
    mito_map = dict(zip(all_df[all_df["kind"] == "drug_rrms_opc"]["pert_name"], all_df[all_df["kind"] == "drug_rrms_opc"]["Mito_Respiration"]))
    sc_s = sc.copy()
    sc_s["Mito_Respiration"] = sc_s["pert_name"].map(mito_map)
    sc_s = sc_s.sort_values("Anti_Pyro_OPC_Score", ascending=False).reset_index(drop=True)
    m_cols = ["Progenitor_Exit", "Sterol_Mevalonate", "NRF2_Cytoprotection", "Oligo_ECM_Remodeling", "Mito_Respiration", "Inflam_Antigen_Myeloid"]
    m_lbls = ["Progenitor Exit", "Sterol / Mevalonate", "NRF2 Cytoprotect", "Oligo / ECM Remod.", "Mito OXPHOS", "Inflam / Antigen"]
    mat = sc_s[m_cols].to_numpy()
    norm = TwoSlopeNorm(vmin=-0.22, vcenter=0.0, vmax=0.22)
    im = ax_a.imshow(mat, cmap="RdBu_r", norm=norm, aspect="auto")
    ax_a.set_yticks(np.arange(len(sc_s)))
    ax_a.set_yticklabels(sc_s["pert_name"], fontsize=7.1)
    ax_a.set_xticks(np.arange(len(m_lbls)))
    ax_a.set_xticklabels(m_lbls, rotation=24, ha="right", fontsize=7.5)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if abs(v) >= 0.020:
                ax_a.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=6.0, color="white" if abs(v) > 0.14 else "#111111")
    cb = fig.colorbar(im, ax=ax_a, fraction=0.03, pad=0.02)
    cb.set_label("Module Shift ($\\log_2$FC)")
    ax_a.set_title("A. Six-Module Remyelination & Safety Signature Matrix (RRMS OPC)")

    # Panel B: RDKit QED vs Anti_Pyro_OPC_Score
    ax_b = fig.add_subplot(gs[0, 1])
    sc_act = sc[sc["n_active_genes"] >= 60].copy()
    for cls, grp in sc_act.groupby("mech_class"):
        ax_b.scatter(
            grp["qed"], grp["Anti_Pyro_OPC_Score"],
            c=CLASS_COLORS[cls], label=CLASS_LABELS[cls],
            s=grp["mw"] * 0.14 + 24, alpha=0.88, edgecolor="white", linewidth=0.7,
        )
    ax_b.axvline(0.50, color="#888888", ls="--", lw=0.8)
    ax_b.axhline(0.15, color="#888888", ls="--", lw=0.8)
    ax_b.axvspan(0.50, 0.92, ymin=0.52, ymax=1.0, color="#e3f2fd", alpha=0.45, zorder=0)
    ax_b.text(0.71, 0.285, "CNS Drug-Like &\nSafe Remyelination Frontier", fontsize=7.3, color="#0d47a1", style="italic", ha="center")

    offsets_b = {
        "Dimethyl fumarate": (0.015, 0.008),
        "Tamoxifen": (0.015, 0.006),
        "JNJ-47965567": (0.015, 0.006),
        "Bexarotene": (-0.015, 0.024),
        "Sobetirome": (-0.025, -0.024),
        "Liothyronine": (0.015, -0.008),
        "Nicotinamide": (0.015, 0.008),
        "Clemastine": (0.015, -0.008),
        "Metformin": (0.015, -0.004),
        "TUDCA": (0.015, -0.012),
        "Bazedoxifene": (0.015, -0.008),
        "XAV939": (-0.020, 0.022),
        "TASIN-1": (-0.115, -0.004),
    }
    for _, r in sc_act.iterrows():
        nm = r["pert_name"]
        if nm in offsets_b:
            dx, dy = offsets_b[nm]
            ax_b.annotate(
                nm, (r["qed"], r["Anti_Pyro_OPC_Score"]),
                xytext=(r["qed"] + dx, r["Anti_Pyro_OPC_Score"] + dy),
                fontsize=6.9, arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.55},
            )
    ax_b.set_xlim(0.15, 0.92)
    ax_b.set_ylim(-0.01, 0.31)
    ax_b.set_xlabel("RDKit Quantitative Estimate of Drug-Likeness (QED)")
    ax_b.set_ylabel("Remyelination OPC Exit & Cytoprotection Score")
    ax_b.set_title("B. Cheminformatics Drug-Likeness vs. Remyelination Activity")
    ax_b.legend(loc="lower left", fontsize=6.7, frameon=True)

    save_both(fig, "mr_fig4_modules_and_qed")


def main() -> None:
    sc = pd.read_csv(RES_DIR / "myelin_scorecard.csv")
    bm = pd.read_csv(RES_DIR / "myelin_empirical_benchmark.csv")
    cr = pd.read_csv(RES_DIR / "myelin_combos_and_replicates.csv")
    crispr = pd.read_csv(RES_DIR / "myelin_crispr_phenocopy.csv")
    all_df = pd.read_csv(RES_DIR / "myelin_cross_lineage_matrix.csv")

    fig1_rrms_screen_and_crispr(sc, cr, crispr)
    fig2_empirical_and_multitarget_docking(bm, sc)
    fig3_pyroptosis_rescue_and_lineages(all_df, cr)
    fig4_modules_and_qed(sc, all_df)


if __name__ == "__main__":
    main()
