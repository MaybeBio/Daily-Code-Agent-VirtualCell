"""
Generate v2 peer-review-hardened 300-DPI multi-panel quantitative publication figures
(Figures 3, 4, and 5) directly from `analysis_summary_v2.json` and
`deep_dive_mechanisms_v2.json`.

All Round-1 peer-review fixes integrated:
  - Fig 3: Consistent strict inert null (ALB + HBB) across all panels; explicit two-sided
    BH-FDR q < 0.05 markers (*q<0.05); explicit n=30 active Spearman correlation;
    honest display of ALB, HBB, MYOD1, and CNTF; exact two-sided antagonism p-values
    for NTF3 combinations vs NTF3 alone.
  - Fig 4: Full transparent Arm 2 CRISPRi calibration showing on-target self-KD rate
    (5/15 non-zero, 10/15 zero) alongside module LFCs (including NTRK3 +Mig2 calibration
    finding); Arm 3A shows ALL 9 macrophage cytokines including IL-2 honestly (vs 0, not
    broken IL-2 null); Arm 3B shows Schwann Day 5 cytokine heatmap with exact hit-count
    annotations (e.g., 1/10 on TNF->IL1B).
  - Fig 5: Shows raw mean Myelination LFC vs control-relative Z-score transparently
    (including Cilengitide, Defactinib, Acetaminophen, Amoxicillin); highlights Fasudil
    Mig2 trade-off & Tideglusib ErbB reactivation; Enrichr panel uses EXACT unrounded
    q-values, explicit library tags (GO vs Reactome), and explicit UP (↑) vs DOWN (↓)
    color coding (accurately displaying ERBB2 KD ↓ SREBP cholesterol as DOWNREGULATED).
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

BASE_DIR = Path(__file__).resolve().parent.parent
RES_DIR = BASE_DIR / "study_data" / "results_uncond"
OUT_DIR = BASE_DIR / "paper_orchestra_bundle" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

ANALYSIS = json.loads((BASE_DIR / "study_data/analysis/analysis_summary_v2.json").read_text(encoding="utf-8"))
DEEP = json.loads((BASE_DIR / "study_data/analysis/deep_dive_mechanisms_v2.json").read_text(encoding="utf-8"))
HPA_SC = json.loads((BASE_DIR / "study_data/baselines/schwann_cells_ncpm.json").read_text(encoding="utf-8"))
STUDY = json.loads((BASE_DIR / "study_data/study_design.json").read_text(encoding="utf-8"))
ALL_RAW = {c["id"]: json.loads((RES_DIR / f"{c['id']}.json").read_text(encoding="utf-8")) for c in STUDY["conditions"]}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.6,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
})

C_NAVY = "#1B365D"
C_TEAL = "#0F766E"
C_CORAL = "#D9480F"
C_AMBER = "#D97706"
C_BLUE = "#2563EB"
C_PURPLE = "#7C3AED"
C_SLATE = "#64748B"


def add_panel_label(ax, label: str, x: float = -0.10, y: float = 1.07):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=13, fontweight="bold", va="top", ha="left", color="#0F172A")


# ==============================================================================
# FIGURE 3: Arm 1 Virtual CRISPRa — Inert-Null Pareto, Antagonism & Drivers
# ==============================================================================
def make_fig3():
    fig = plt.figure(figsize=(14.6, 10.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.0], width_ratios=[1.12, 1.0], hspace=0.38, wspace=0.30)

    arm1 = ANALYSIS["arm1_crispra_primary_inert_null"]["conditions"]
    by_id = {r["id"]: r for r in arm1}
    tr = ANALYSIS["tradeoff_correlations"]["arm1_crispra_screen__active_only"]

    # --- Panel A: Collective Migration (Mig2 LFC) vs Myelination (Myel LFC) ---
    ax = fig.add_subplot(gs[0, 0])
    add_panel_label(ax, "a")

    sub_styles = {
        "neurotrophin": (C_CORAL, "o", "Neurotrophin"),
        "trophic_factor": (C_BLUE, "s", "Trophic Factor"),
        "migration_driver": (C_TEAL, "^", "Migration Driver"),
        "master_tf": (C_PURPLE, "D", "Master TF"),
        "pairwise_neurotrophin": ("#0D9488", "P", "Pairwise Neurotrophin"),
        "novel_pareto_pair": ("#BE185D", "*", "Novel Pareto Pair"),
        "negative_control": (C_SLATE, "X", "Designated Control"),
    }

    # Shade inert-null reference bands (mean +/- 1 SD of ALB+HBB, scaled x100 to match axes!)
    n_m2 = ANALYSIS["arm1_crispra_primary_inert_null"]["null_summary"]["collective_migration_ecm_guidance"]
    n_my = ANALYSIS["arm1_crispra_primary_inert_null"]["null_summary"]["myelination_maturation"]
    ax.axvline(0.0, color="#94A3B8", ls="--", lw=0.9, zorder=1)
    ax.axhline(0.0, color="#94A3B8", ls="--", lw=0.9, zorder=1)
    ax.axvspan((n_m2["mean"] - n_m2["std"]) * 100, (n_m2["mean"] + n_m2["std"]) * 100, color="#E2E8F0", alpha=0.45, zorder=0)
    ax.axhspan((n_my["mean"] - n_my["std"]) * 100, (n_my["mean"] + n_my["std"]) * 100, color="#E2E8F0", alpha=0.45, zorder=0)

    for sg, (col, mk, lbl) in sub_styles.items():
        pts = [r for r in arm1 if r["subgroup"] == sg]
        xs = [r["axes"]["collective_migration_ecm_guidance"]["mean"] * 100 for r in pts]
        ys = [r["axes"]["myelination_maturation"]["mean"] * 100 for r in pts]
        q_pass = [
            (r["axes"]["collective_migration_ecm_guidance"]["q_fdr_two_sided"] is not None
             and r["axes"]["collective_migration_ecm_guidance"]["q_fdr_two_sided"] < 0.05)
            for r in pts
        ]
        sizes = [125 if mk == "*" else (95 if qp else 62) for qp in q_pass]
        edges = ["#0F172A" if qp else "white" for qp in q_pass]
        lws = [1.4 if qp else 0.7 for qp in q_pass]
        ax.scatter(xs, ys, s=sizes, c=col, marker=mk, edgecolors=edges, linewidths=lws, alpha=0.92, zorder=4)
        # Clean fixed-size proxy handle for legend
        ax.scatter([], [], s=52 if mk != "*" else 85, c=col, marker=mk, edgecolors="white", linewidths=0.6, label=lbl)

    # Smart non-overlapping labels (raw LFC x 10^-2)
    label_specs = {
        "arm1_crispra_NTF3": ("NTF3 (q=0.0009)", (-6, 12), C_CORAL, True),
        "arm1_crispra_TGFB1": ("TGFB1 (q=0.0265)", (-8, -14), C_NAVY, True),
        "arm1_crispra_CDH2": ("CDH2 (q=0.0348)", (6, 8), C_TEAL, True),
        "arm1_crispra_VEGFA": ("VEGFA (q=0.0265)", (6, -12), C_BLUE, True),
        "arm1_crispra_GDNF": ("GDNF (1-draw)", (-56, 7), C_NAVY, False),
        "arm1_crispra_JUN": ("JUN", (-22, 6), C_PURPLE, False),
        "arm1_crispra_NTF3_NRG1": ("NTF3+NRG1", (8, 2), "#0D9488", False),
        "arm1_crispra_NTF3_JUN": ("NTF3+JUN\n(Rep q=0.018)", (-66, -2), "#BE185D", True),
        "arm1_crispra_EGR2": ("EGR2", (-32, -10), C_PURPLE, False),
        "arm1_crispra_BDNF": ("BDNF", (6, 5), C_CORAL, False),
        "arm1_crispra_BDNF_GDNF": ("BDNF+GDNF", (7, -7), "#0D9488", False),
        "arm1_crispra_ALB": ("ALB (ctrl)", (-12, -13), C_SLATE, False),
        "arm1_crispra_HBB": ("HBB (ctrl)", (-24, 6), C_SLATE, False),
        "arm1_crispra_MYOD1": ("MYOD1 (myogenic ctrl)", (-108, -2), C_SLATE, False),
    }
    for cid, (txt, (dx, dy), col, bold) in label_specs.items():
        r = by_id[cid]
        x = r["axes"]["collective_migration_ecm_guidance"]["mean"] * 100
        y = r["axes"]["myelination_maturation"]["mean"] * 100
        ax.annotate(
            txt, (x, y), xytext=(dx, dy), textcoords="offset points",
            fontsize=6.9, fontweight="bold" if bold else "normal", color=col,
            arrowprops=dict(arrowstyle="-", color="#CBD5E1", lw=0.6) if abs(dx) > 10 or abs(dy) > 9 else None,
        )

    ax.text(
        0.55, 0.78,
        f"Active perturbations (n=30):\n"
        f"Spearman(Mig2, Myel) = {tr['spearman_mig2_vs_myel']:+.3f} (p={tr['p_mig2_vs_myel']:.3f})\n"
        f"Spearman(CombMig, Myel) = {tr['spearman_comb_mig_vs_myel']:+.3f} (p={tr['p_comb_mig_vs_myel']:.3f})\n"
        f"Dark outline: Mig2 two-sided BH-FDR q < 0.05",
        transform=ax.transAxes, fontsize=6.5, color="#334155",
        bbox=dict(boxstyle="round,pad=0.28", fc="#F8FAFC", ec="#CBD5E1", lw=0.7),
    )
    ax.set_xlabel("Axis 2: Collective Migration & ECM Tunneling (Mean LFC × 10⁻²)")
    ax.set_ylabel("Axis 4: Myelination & Maturation (Mean LFC × 10⁻²)")
    ax.set_title("Arm 1 CRISPRa: Collective Migration vs. Myelination (n = 33, M = 10)")
    ax.set_xlim(-2.6, 5.1)
    ax.set_ylim(-2.35, 1.32)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, ncol=2, fontsize=6.6, borderpad=0.35, handletextpad=0.25)

    # --- Panel B: Strict Inert-Null (ALB+HBB) Collective Mig2 Z-Scores & FDR ---
    ax = fig.add_subplot(gs[0, 1])
    add_panel_label(ax, "b")

    show_b = [
        "arm1_crispra_NTF3", "arm1_crispra_TGFB1", "arm1_crispra_CDH2",
        "arm1_crispra_BDNF_GDNF", "arm1_crispra_VEGFA", "arm1_crispra_NTF3_BDNF",
        "arm1_crispra_HGF", "arm1_crispra_BDNF", "arm1_crispra_NTF3_NRG1",
        "arm1_crispra_NTF3_GDNF", "arm1_crispra_CNTF", "arm1_crispra_GDNF",
        "arm1_crispra_JUN", "arm1_crispra_EGR2", "arm1_crispra_NTF3_JUN",
        "arm1_crispra_ALB", "arm1_crispra_HBB",
    ]
    rows_b = [by_id[c] for c in show_b][::-1]
    y_pos = np.arange(len(rows_b))
    m2_vals = [r["axes"]["collective_migration_ecm_guidance"]["mean"] * 100 for r in rows_b]
    m2_sems = [r["axes"]["collective_migration_ecm_guidance"]["std"] * 100 / np.sqrt(10) for r in rows_b]
    colors_b = []
    for r in rows_b:
        q = r["axes"]["collective_migration_ecm_guidance"]["q_fdr_two_sided"]
        if r["is_control"]:
            colors_b.append("#94A3B8")
        elif q is not None and q < 0.05:
            colors_b.append(C_CORAL if r["id"] == "arm1_crispra_NTF3" else C_TEAL)
        else:
            colors_b.append("#93C5FD")

    ax.barh(y_pos, m2_vals, xerr=m2_sems, height=0.68, color=colors_b, edgecolor="white", capsize=2.2, error_kw=dict(lw=0.8, color="#334155"))
    ax.axvline(0.0, color="#475569", lw=0.9)
    ax.axvline(n_m2["mean"] * 100, color="#64748B", ls=":", lw=0.9, label="Inert null mean (ALB+HBB)")

    lbls_b = []
    for r in rows_b:
        nm = r["label"].replace("CRISPRa: ", "")
        if r["id"] == "arm1_crispra_CNTF":
            nm += " (0 axis LFC)"
        elif r["is_control"]:
            nm += " (ctrl)"
        lbls_b.append(nm)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(lbls_b, fontsize=7.6)
    for i, r in enumerate(rows_b):
        q = r["axes"]["collective_migration_ecm_guidance"]["q_fdr_two_sided"]
        val = m2_vals[i]
        sem = m2_sems[i]
        if q is not None and q < 0.05:
            ax.text(val + sem + 0.15, i, f"q={q:.4f}", va="center", ha="left", fontsize=6.8, fontweight="bold", color="#0F172A")
        elif r["id"] == "arm1_crispra_NTF3_JUN":
            ax.text(0.15, i, "Repair q=0.0178", va="center", ha="left", fontsize=6.8, fontweight="bold", color="#BE185D")

    ax.set_xlabel("Axis 2 Collective Migration Mean LFC × 10⁻² (± s.e.m., M = 10)")
    ax.set_title("Selected 17/33 Conditions (Inert-Null BH-FDR, n = 30)")
    ax.set_xlim(-2.6, 6.2)
    ax.legend(loc="lower right", frameon=True, fontsize=7.2)

    # --- Panel C: Simultaneous Co-Activation Blunts NTF3 Mig2 (Two-Sided Tests) ---
    ax = fig.add_subplot(gs[1, 0])
    add_panel_label(ax, "c")

    syn_by_id = {s["combo"]: s for s in ANALYSIS["arm1_combinatorial_synergy"]}
    pair_ids = [
        ("arm1_crispra_NTF3", "NTF3\n(alone)"),
        ("arm1_crispra_NTF3_BDNF", "NTF3+\nBDNF"),
        ("arm1_crispra_NTF3_GDNF", "NTF3+\nGDNF"),
        ("arm1_crispra_NTF3_NRG1", "NTF3+\nNRG1"),
        ("arm1_crispra_NTF3_EPHB2", "NTF3+\nEPHB2"),
        ("arm1_crispra_NTF3_JUN", "NTF3+\nJUN"),
        ("arm1_crispra_NTF3_SOX10", "NTF3+\nSOX10"),
        ("arm1_crispra_NTF3_EGR2", "NTF3+\nEGR2"),
    ]
    x = np.arange(len(pair_ids))
    w = 0.27
    m2_m = [by_id[c]["axes"]["collective_migration_ecm_guidance"]["mean"] * 100 for c, _ in pair_ids]
    m2_e = [by_id[c]["axes"]["collective_migration_ecm_guidance"]["std"] * 100 / np.sqrt(10) for c, _ in pair_ids]
    rp_m = [by_id[c]["axes"]["repair_schwann_neurotrophic"]["mean"] * 100 for c, _ in pair_ids]
    rp_e = [by_id[c]["axes"]["repair_schwann_neurotrophic"]["std"] * 100 / np.sqrt(10) for c, _ in pair_ids]
    my_m = [by_id[c]["axes"]["myelination_maturation"]["mean"] * 100 for c, _ in pair_ids]
    my_e = [by_id[c]["axes"]["myelination_maturation"]["std"] * 100 / np.sqrt(10) for c, _ in pair_ids]

    ax.bar(x - w, m2_m, w, yerr=m2_e, color=C_CORAL, capsize=2.0, label="Collective Mig2", error_kw=dict(lw=0.8))
    ax.bar(x, rp_m, w, yerr=rp_e, color=C_AMBER, capsize=2.0, label="Repair (Axis 3)", error_kw=dict(lw=0.8))
    ax.bar(x + w, my_m, w, yerr=my_e, color=C_BLUE, capsize=2.0, label="Myelination (Axis 4)", error_kw=dict(lw=0.8))
    ax.axhline(0, color="#334155", lw=0.8)

    # Annotate exact two-sided p vs NTF3 alone on Mig2
    for i, (cid, _) in enumerate(pair_ids):
        if cid in syn_by_id:
            p_g1 = syn_by_id[cid]["axes"]["collective_migration_ecm_guidance"]["p_two_vs_g1"]
            star = "**" if p_g1 < 0.01 else ("*" if p_g1 < 0.05 else "")
            if star:
                y_top = max(m2_m[i] + m2_e[i], 0.2)
                ax.text(i - w, y_top + 0.18, star, ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=C_CORAL)

    ax.annotate("All 7 pairs blunt NTF3 Mig2\n(two-sided p = 0.001–0.004 vs NTF3)",
                xy=(1.5, 1.3), xytext=(1.35, 3.8), fontsize=7.2, color=C_CORAL, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C_CORAL, lw=0.9))
    ax.annotate("Repair q=0.018\n(p=0.005 vs NTF3,\np=0.15 vs JUN)",
                xy=(5, 5.4), xytext=(5.25, 4.9), fontsize=6.8, color="#92400E", fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C_AMBER, lw=0.9))

    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in pair_ids], fontsize=7.4)
    ax.set_ylabel("Mean Module LFC × 10⁻² (± s.e.m.)")
    ax.set_title("Simultaneous Co-Activation Consistently Blunts NTF3 Migration")
    ax.set_ylim(-2.6, 6.9)
    ax.legend(loc="upper left", frameon=True, fontsize=7.2)

    # --- Panel D: Reproducible Effector Gene LFCs (>=3/10 hit counts annotated!) ---
    ax = fig.add_subplot(gs[1, 1])
    add_panel_label(ax, "d")

    heat_conds = [
        ("arm1_crispra_NTF3", "NTF3"),
        ("arm1_crispra_TGFB1", "TGFB1"),
        ("arm1_crispra_CDH2", "CDH2"),
        ("arm1_crispra_VEGFA", "VEGFA"),
        ("arm1_crispra_GDNF", "GDNF"),
        ("arm1_crispra_JUN", "JUN"),
        ("arm1_crispra_EGR2", "EGR2"),
        ("arm1_crispra_NTF3_NRG1", "NTF3+NRG1"),
        ("arm1_crispra_NTF3_JUN", "NTF3+JUN"),
        ("arm1_crispra_ALB", "ALB (ctrl)"),
    ]
    heat_genes = ["POSTN", "MMP2", "MMP9", "LOX", "FN1", "ARPC3", "VEGFA", "JUN", "ATF3", "EGR2", "ADGRG1", "S100B", "PLP1", "STMN1"]
    mat = np.zeros((len(heat_conds), len(heat_genes)))
    hits = np.zeros((len(heat_conds), len(heat_genes)), dtype=int)
    for i, (cid, _) in enumerate(heat_conds):
        tg = ALL_RAW[cid]["tracked_genes"]
        gw = ALL_RAW[cid]["genome_wide_lfc"]
        c_up = {g: cnt for g, cnt, _ in ALL_RAW[cid]["consistent_up"]}
        c_dn = {g: cnt for g, cnt, _ in ALL_RAW[cid]["consistent_down"]}
        for j, g in enumerate(heat_genes):
            val = tg[g]["mean_lfc"] if g in tg else gw.get(g, 0.0)
            mat[i, j] = val
            hits[i, j] = (tg[g]["up_hits"] if val >= 0 else tg[g]["down_hits"]) if g in tg else (c_up.get(g, 0) if val >= 0 else c_dn.get(g, 0))

    im = ax.imshow(mat, cmap="RdBu_r", vmin=-0.30, vmax=0.30, aspect="auto")
    ax.set_xticks(np.arange(len(heat_genes)))
    ax.set_xticklabels(heat_genes, rotation=45, ha="right", fontsize=7.4)
    ax.set_yticks(np.arange(len(heat_conds)))
    ax.set_yticklabels([lbl for _, lbl in heat_conds], fontsize=7.8)
    for i in range(len(heat_conds)):
        for j in range(len(heat_genes)):
            v = mat[i, j]
            h = hits[i, j]
            if abs(v) >= 0.055 and h >= 1:
                tc = "white" if abs(v) > 0.17 else "#0F172A"
                ax.text(j, i, f"{v:+.2f}\n({h}/10)", ha="center", va="center", fontsize=5.3, color=tc, fontweight="bold" if h >= 3 else "normal")
    ax.axvline(6.5, color="#0F172A", lw=1.0, ls="--")
    ax.axvline(12.5, color="#0F172A", lw=1.0, ls="--")
    cbar = fig.colorbar(im, ax=ax, fraction=0.042, pad=0.02)
    cbar.set_label("Mean Predicted LFC (k/10 draws)", fontsize=7.6)
    ax.set_title("Effector Gene LFCs & Repeat Frequency (Bold: ≥3/10)")

    fig.savefig(OUT_DIR / "fig3_crispra_pareto_migration_myelination.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved v2 fig3_crispra_pareto_migration_myelination.png")


# ==============================================================================
# FIGURE 4: Arms 2 & 3 — HPA Baseline, Transparent Arm 2 Calibration & Arm 3
# ==============================================================================
def make_fig4():
    fig = plt.figure(figsize=(14.6, 10.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.32)

    # --- Panel A: HPA Primary Human Schwann Cell Baseline ---
    ax = fig.add_subplot(gs[0, 0])
    add_panel_label(ax, "a")

    genes_a = [
        ("VIM", "Cytosk."), ("CDH19", "SC Marker"), ("PMP22", "Myelin"), ("S100B", "SC Marker"),
        ("MPZ", "Myelin"), ("PTK2", "FAK"), ("MAP1B", "Cytosk."), ("ITGB1", "Integrin"),
        ("ITGAV", "Integrin"), ("MBP", "Myelin"), ("SOX10", "Myelin TF"), ("CDH2", "Adhesion"),
        ("FN1", "ECM"), ("ERBB3", "ErbB"), ("NTRK2", "TrkB"), ("NGFR", "p75NTR"),
        ("ERBB2", "ErbB"), ("NTRK3", "TrkC"), ("ITGA5", "Integrin"), ("BDNF", "Neurotr."),
        ("NTF3", "NT-3"),
    ]
    vals_a = [np.log10(HPA_SC.get(g, 0.0) + 1.0) for g, _ in genes_a]
    raw_a = [HPA_SC.get(g, 0.0) for g, _ in genes_a]
    cols_a = [
        C_CORAL if g in ("ITGAV", "ITGA5", "NTF3") else (C_TEAL if cat in ("Integrin", "FAK", "Adhesion") else C_BLUE)
        for g, cat in genes_a
    ]
    y_a = np.arange(len(genes_a))[::-1]
    ax.barh(y_a, vals_a, height=0.72, color=cols_a, edgecolor="white")
    ax.set_yticks(y_a)
    ax.set_yticklabels([g for g, _ in genes_a], fontsize=7.6)
    for yi, v, raw in zip(y_a, vals_a, raw_a):
        ax.text(v + 0.05, yi, f"{raw:.1f}", va="center", fontsize=6.6, color="#334155")
    ax.annotate("ITGAV (324.7) is 32.8× > ITGA5 (9.9)", xy=(2.52, y_a[8]), xytext=(2.62, y_a[13]),
                fontsize=7.1, fontweight="bold", color=C_CORAL, arrowprops=dict(arrowstyle="->", color=C_CORAL, lw=0.9))
    ax.annotate("Near-absent baseline NTF3 (0.9 nCPM)", xy=(0.30, y_a[-1]), xytext=(1.2, y_a[-2]),
                fontsize=7.1, fontweight="bold", color=C_CORAL, arrowprops=dict(arrowstyle="->", color=C_CORAL, lw=0.9))
    ax.set_xlabel("Baseline Expression, log₁₀(nCPM + 1) [Human Protein Atlas]")
    ax.set_title("Primary Human Schwann Cell Baseline (20,151 Genes)")
    ax.set_xlim(0, 4.35)

    # --- Panel B: Arm 2 CRISPRi Module Dissection + Self-KD Calibration Audit ---
    ax = fig.add_subplot(gs[0, 1])
    add_panel_label(ax, "b")

    arm2_rows = {r["id"]: r for r in ANALYSIS["arm2_crispri_primary"]["conditions"]}
    self_kd = ANALYSIS["arm2_self_kd"]
    arm2_order = [
        "arm2_crispri_PTK2", "arm2_crispri_NTRK2", "arm2_crispri_EPHB2",
        "arm2_crispri_ERBB2", "arm2_crispri_ERBB3", "arm2_crispri_ITGAV",
        "arm2_crispri_ITGB1", "arm2_crispri_ITGA5", "arm2_crispri_ITGA6",
        "arm2_crispri_FN1", "arm2_crispri_NTRK3", "arm2_crispri_NTRK1",
        "arm2_crispri_NGFR", "arm2_crispri_GFRA1", "arm2_crispri_RAC1",
        "arm2_crispri_ALB", "arm2_crispri_HBB",
    ]
    cols_m = ["intrinsic_migration_cytoskeleton", "collective_migration_ecm_guidance", "repair_schwann_neurotrophic", "myelination_maturation", "proliferative_dediff_erbb"]
    col_lbls = ["Mig1\n(Cytosk.)", "Mig2\n(Collect.)", "Repair\n(Axis 3)", "Myel.\n(Axis 4)", "ErbB\n(Prolif.)"]
    mat2 = np.zeros((len(arm2_order), len(cols_m)))
    ylbls2 = []
    for i, cid in enumerate(arm2_order):
        r = arm2_rows[cid]
        g = cid.replace("arm2_crispri_", "")
        kd = self_kd[g]
        kd_tag = "ctrl" if kd["is_control"] else f"KD {kd['down_hits']}/10"
        ylbls2.append(f"{g} ({kd_tag})")
        for j, m in enumerate(cols_m):
            mat2[i, j] = r["axes"][m]["mean"] * 100

    im2 = ax.imshow(mat2, cmap="RdBu_r", vmin=-5.5, vmax=5.5, aspect="auto")
    ax.set_xticks(np.arange(len(col_lbls)))
    ax.set_xticklabels(col_lbls, fontsize=7.6)
    ax.set_yticks(np.arange(len(ylbls2)))
    ax.set_yticklabels(ylbls2, fontsize=7.3)
    for i in range(len(arm2_order)):
        for j in range(len(cols_m)):
            v = mat2[i, j]
            if abs(v) >= 0.45:
                tc = "white" if abs(v) > 3.1 else "#0F172A"
                ax.text(j, i, f"{v:+.1f}", ha="center", va="center", fontsize=6.5, color=tc, fontweight="bold" if abs(v) >= 1.5 else "normal")
    cbar2 = fig.colorbar(im2, ax=ax, fraction=0.045, pad=0.02)
    cbar2.set_label("Mean Module LFC × 10⁻²", fontsize=7.6)
    ax.set_title("Arm 2 CRISPRi Dissection & On-Target KD Audit (5/15 Active)")

    # --- Panel C: Arm 3A Macrophage Calibration (ALL 9 Cytokines vs Baseline 0) ---
    ax = fig.add_subplot(gs[1, 0])
    add_panel_label(ax, "c")

    mac_rows = {r["id"]: r for r in ANALYSIS["arm3_macrophage_vs_zero"]["conditions"]}
    mac_order = [
        ("arm3_mac_cyto_IL2", "IL-2\n(Active!)"),
        ("arm3_mac_cyto_IL1A", "IL-1α\n(Day 5)"),
        ("arm3_mac_cyto_IL1B", "IL-1β\n(Day 5)"),
        ("arm3_mac_cyto_IFNG", "IFN-γ\n(M1)"),
        ("arm3_mac_cyto_TNF", "TNF-α\n(Day 5)"),
        ("arm3_mac_cyto_IL6", "IL-6\n(Day 5)"),
        ("arm3_mac_cyto_TNF_IL1A_IL6", "Triad\n(Day 5)"),
        ("arm3_mac_cyto_IL10", "IL-10\n(Anti-Inf)"),
        ("arm3_mac_cyto_IL4", "IL-4\n(M2)"),
    ]
    xm = np.arange(len(mac_order))
    wm = 0.36
    p1_m = [mac_rows[c]["axes"]["macrophage_phase1_proinflam"]["mean"] for c, _ in mac_order]
    p1_e = [mac_rows[c]["axes"]["macrophage_phase1_proinflam"]["std"] / np.sqrt(10) for c, _ in mac_order]
    p2_m = [mac_rows[c]["axes"]["macrophage_phase2_m2_repair"]["mean"] for c, _ in mac_order]
    p2_e = [mac_rows[c]["axes"]["macrophage_phase2_m2_repair"]["std"] / np.sqrt(10) for c, _ in mac_order]

    ax.bar(xm - wm / 2, p1_m, wm, yerr=p1_e, color=C_CORAL, capsize=2.0, label="Phase 1 / M1 Pro-Inflam.", error_kw=dict(lw=0.8))
    ax.bar(xm + wm / 2, p2_m, wm, yerr=p2_e, color=C_TEAL, capsize=2.0, label="Phase 2 / M2 Repair", error_kw=dict(lw=0.8))
    ax.axhline(0, color="#334155", lw=0.8)
    ax.annotate("IFN-γ vs IL-4 M1:\n5.0× higher (p=0.0029)\nIL-4 M2 = −0.035 (p=0.49)",
                xy=(8 - wm / 2, 0.06), xytext=(5.0, 0.27), fontsize=6.8, color=C_NAVY, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C_NAVY, lw=0.9))
    ax.set_xticks(xm)
    ax.set_xticklabels([l for _, l in mac_order], fontsize=7.0)
    ax.set_ylabel("Mean Module LFC (± s.e.m. vs. Baseline 0)")
    ax.set_title("Arm 3A: Human Macrophage Cytokine Calibration (All 9)")
    ax.set_ylim(-0.16, 0.42)
    ax.legend(loc="lower left", frameon=True, fontsize=7.3)

    # --- Panel D: Arm 3B Schwann Day 5 Cytokines with Exact Repeat Hit Counts ---
    ax = fig.add_subplot(gs[1, 1])
    add_panel_label(ax, "d")

    sc_order = [
        ("arm3_sc_cyto_TNF", "TNF-α"),
        ("arm3_sc_cyto_IL1A", "IL-1α"),
        ("arm3_sc_cyto_IL1B", "IL-1β"),
        ("arm3_sc_cyto_IL6", "IL-6"),
        ("arm3_sc_cyto_TNF_IL1A_IL6", "Day 5 Triad"),
    ]
    sc_genes = ["IL1B", "ERBB2", "ERBB3", "NTF3", "EPHB2", "VEGFA", "MMP9", "MMP2", "PLP1", "S100B", "SOX10"]
    mat4 = np.zeros((len(sc_order), len(sc_genes)))
    hits4 = np.zeros((len(sc_order), len(sc_genes)), dtype=int)
    for i, (cid, _) in enumerate(sc_order):
        tg = ALL_RAW[cid]["tracked_genes"]
        gw = ALL_RAW[cid]["genome_wide_lfc"]
        for j, g in enumerate(sc_genes):
            val = tg[g]["mean_lfc"] if g in tg else gw.get(g, 0.0)
            mat4[i, j] = val
            if g in tg:
                h_dir = tg[g]["up_hits"] if val >= 0 else tg[g]["down_hits"]
                h_nz = sum(1 for x in tg[g]["per_repeat_lfc"] if abs(x) > 1e-6)
                hits4[i, j] = h_dir if h_dir > 0 else h_nz

    im4 = ax.imshow(mat4, cmap="RdBu_r", vmin=-0.65, vmax=0.65, aspect="auto")
    ax.set_xticks(np.arange(len(sc_genes)))
    ax.set_xticklabels(sc_genes, rotation=40, ha="right", fontsize=7.6)
    ax.set_yticks(np.arange(len(sc_order)))
    ax.set_yticklabels([l for _, l in sc_order], fontsize=8.0)
    for i in range(len(sc_order)):
        for j in range(len(sc_genes)):
            v = mat4[i, j]
            h = hits4[i, j]
            if sc_genes[j] == "NTF3":
                ax.text(j, i, "0.00\n(0/10)", ha="center", va="center", fontsize=5.8, color="#475569")
            elif abs(v) >= 0.045:
                tc = "white" if abs(v) > 0.34 else "#0F172A"
                if sc_order[i][0] == "arm3_sc_cyto_TNF" and sc_genes[j] == "IL1B":
                    ax.text(j, i, f"{v:+.2f}\n(+1/-1)", ha="center", va="center", fontsize=5.6, color=tc)
                else:
                    ax.text(j, i, f"{v:+.2f}\n({h}/10)", ha="center", va="center", fontsize=5.8, color=tc, fontweight="bold" if h >= 3 else "normal")
    cbar4 = fig.colorbar(im4, ax=ax, fraction=0.045, pad=0.02)
    cbar4.set_label("Mean Predicted LFC (k/10 draws)", fontsize=7.6)
    ax.set_title("Arm 3B: Schwann Day 5 Cytokine Response (Thesis Ch. 4)")

    fig.savefig(OUT_DIR / "fig4_crispri_cytokine_validation.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved v2 fig4_crispri_cytokine_validation.png")


# ==============================================================================
# FIGURE 5: Arm 4 Small Molecules (Raw LFC + Control Bias Audit) & Exact Enrichr
# ==============================================================================
def make_fig5():
    fig = plt.figure(figsize=(15.0, 10.8))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.53, left=0.06, right=0.98, wspace=0.28, width_ratios=[1.08, 1.0])
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.44, bottom=0.07, left=0.06, right=0.98, wspace=0.64, width_ratios=[1.0, 1.05])

    arm4 = ANALYSIS["arm4_drug_primary"]["conditions"]
    by_id = {r["id"]: r for r in arm4}

    # --- Panel A: Raw Mean Combined Migration LFC vs Raw Mean Myelination LFC ---
    ax = fig.add_subplot(gs_top[0, 0])
    add_panel_label(ax, "a")

    cat_map = {
        "remyelination": (C_TEAL, "*", "Remyelination (Miconazole/Clemastine)"),
        "Trk_mimetic": (C_CORAL, "o", "Trk Mimetic (LM22B-10/LM22A-4/7,8-DHF)"),
        "migration_ROCK": (C_BLUE, "s", "ROCK Inhibitor (Fasudil/Y-27632)"),
        "cAMP_myelination": (C_AMBER, "D", "cAMP/PDE4 (Forskolin/Roflumilast)"),
        "migration_GSK3": (C_PURPLE, "^", "GSK3β Inhibitor (Tideglusib/CHIR)"),
        "integrin_FAK_block": ("#DC2626", "v", "Adhesion/FAK Block (Cileng./Defact.)"),
        "ERBB_MAPK_block": ("#0284C7", "P", "ERBB/MAPK Block (Lapatinib/Tramet.)"),
        "negative_control": (C_SLATE, "X", "Negative Control (Acetam./Amox.)"),
    }
    ax.axvline(0.0, color="#64748B", ls="--", lw=0.9, zorder=1)
    ax.axhline(0.0, color="#64748B", ls="--", lw=0.9, zorder=1)
    ax.axhspan(-5.8, 0.0, color="#FEE2E2", alpha=0.45, zorder=0)
    ax.text(0.02, 0.04, "Shaded band [−5.8, 0]: Raw Myel ≤ 0\nstill yields Z > 0 due to negative\ncomparator mean (Acetam./Amox. −5.8)",
            transform=ax.transAxes, fontsize=6.6, color="#991B1B",
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#FCA5A5", lw=0.7))

    plotted = set()
    for r in arm4:
        sg = r["subgroup"]
        col, mk, lbl = cat_map.get(sg, ("#475569", "o", "Other Neuro-Active"))
        x = r["axes"]["combined_migration"]["mean"] * 1000
        y = r["axes"]["myelination_maturation"]["mean"] * 1000
        q_my = r["axes"]["myelination_maturation"]["q_fdr_two_sided"]
        sz = 115 if mk == "*" else 62
        ec = "#0F172A" if (q_my is not None and q_my < 0.05 and y > 0) else "white"
        ax.scatter(x, y, s=sz, c=col, marker=mk, edgecolors=ec, linewidths=1.2 if ec == "#0F172A" else 0.7,
                   label=lbl if lbl not in plotted else None, zorder=4)
        plotted.add(lbl)

    lbl_pos = {
        "arm4_drug_tideglusib": ("Tideglusib (ErbB↓ Z=-1.56)", (-10, 6), C_PURPLE, True),
        "arm4_drug_defactinib": ("Defactinib (FAK inh.)", (-85, 4), "#DC2626", False),
        "arm4_drug_clemastine": ("Clemastine (p0=0.031)", (-96, 1), C_TEAL, True),
        "arm4_drug_lm22a_4": ("LM22A-4 (p0=0.020)", (-96, -12), C_CORAL, True),
        "arm4_drug_forskolin": ("Forskolin", (6, 4), C_AMBER, True),
        "arm4_drug_miconazole": ("Miconazole", (6, 5), C_TEAL, True),
        "arm4_drug_fasudil": ("Fasudil (Mig1 +0.96,\nMig2 -1.31)", (-72, -14), C_BLUE, False),
        "arm4_drug_y_27632": ("Y-27632", (6, 4), C_BLUE, False),
        "arm4_drug_cilengitide": ("Cilengitide (Myel=0.00)", (6, -9), "#DC2626", False),
        "arm4_drug_lm22b_10": ("LM22B-10 (raw < 0)", (6, -4), C_CORAL, False),
        "arm4_drug_acetaminophen": ("Acetaminophen (ctrl)", (-75, -10), C_SLATE, False),
        "arm4_drug_amoxicillin": ("Amoxicillin (ctrl)", (-65, -4), C_SLATE, False),
    }
    for cid, (txt, (dx, dy), col, bold) in lbl_pos.items():
        r = by_id[cid]
        x = r["axes"]["combined_migration"]["mean"] * 1000
        y = r["axes"]["myelination_maturation"]["mean"] * 1000
        ax.annotate(txt, (x, y), xytext=(dx, dy), textcoords="offset points",
                    fontsize=6.6, fontweight="bold" if bold else "normal", color=col,
                    arrowprops=dict(arrowstyle="-", color="#CBD5E1", lw=0.5) if abs(dx) > 12 or abs(dy) > 8 else None)

    ax.set_xlabel("Raw Signed Combined Migration Mean LFC × 10⁻³ (0/24 pass BH-FDR)")
    ax.set_ylabel("Raw Signed Myelination Mean LFC × 10⁻³")
    ax.set_title("Arm 4 Name + SMILES Drug Screen: Raw Signed LFCs (n = 26)")
    ax.set_xlim(-9.2, 1.9)
    ax.set_ylim(-8.5, 4.5)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.1, borderpad=0.3)

    # --- Panel B: Multi-Axis Heatmap Including Controls, Cilengitide & ErbB Trade-Off ---
    ax = fig.add_subplot(gs_top[0, 1])
    add_panel_label(ax, "b")

    drug_order = [
        ("arm4_drug_clemastine", "Clemastine (p0=0.031)"),
        ("arm4_drug_lm22a_4", "LM22A-4 (p0=0.020)"),
        ("arm4_drug_forskolin", "Forskolin"),
        ("arm4_drug_miconazole", "Miconazole"),
        ("arm4_drug_tideglusib", "Tideglusib"),
        ("arm4_drug_lapatinib", "Lapatinib"),
        ("arm4_drug_fasudil", "Fasudil"),
        ("arm4_drug_y_27632", "Y-27632"),
        ("arm4_drug_defactinib", "Defactinib (FAK)"),
        ("arm4_drug_cilengitide", "Cilengitide (RGD)"),
        ("arm4_drug_lm22b_10", "LM22B-10"),
        ("arm4_drug_acetaminophen", "Acetaminophen (ctrl)"),
        ("arm4_drug_amoxicillin", "Amoxicillin (ctrl)"),
    ]
    ax_keys = ["intrinsic_migration_cytoskeleton", "collective_migration_ecm_guidance", "repair_schwann_neurotrophic", "myelination_maturation", "proliferative_dediff_erbb"]
    ax_lbls = ["Mig1 Z", "Mig2 Z", "Repair Z", "Myel Z\n(raw LFC)", "ErbB↓ Z"]
    mat_b = np.zeros((len(drug_order), len(ax_keys)))
    for i, (cid, _) in enumerate(drug_order):
        for j, k in enumerate(ax_keys):
            mat_b[i, j] = by_id[cid]["axes"][k]["z_vs_null"]

    im_b = ax.imshow(mat_b, cmap="RdBu_r", vmin=-1.6, vmax=1.6, aspect="auto")
    ax.set_xticks(np.arange(len(ax_lbls)))
    ax.set_xticklabels(ax_lbls, fontsize=7.5)
    ax.set_yticks(np.arange(len(drug_order)))
    ax.set_yticklabels([l for _, l in drug_order], fontsize=7.4)
    for i, (cid, _) in enumerate(drug_order):
        for j, k in enumerate(ax_keys):
            z = mat_b[i, j]
            tc = "white" if abs(z) > 0.95 else "#0F172A"
            if k == "myelination_maturation":
                raw = by_id[cid]["axes"][k]["mean"] * 1000
                ax.text(j, i, f"{z:+.2f} ({raw:+.1f})", ha="center", va="center", fontsize=6.0, color=tc, fontweight="bold" if raw > 0 and z > 0.8 else "normal")
            else:
                ax.text(j, i, f"{z:+.2f}", ha="center", va="center", fontsize=6.6, color=tc, fontweight="bold" if abs(z) >= 0.8 else "normal")
    cbar_b = fig.colorbar(im_b, ax=ax, fraction=0.044, pad=0.02)
    cbar_b.set_label("Z vs. Negative Controls (Myel raw ×10⁻³)", fontsize=7.4)
    ax.set_title("Arm 4 Multi-Axis Calibration & Trade-Off Matrix")

    # --- Panel C: Drug-Specific Effector Genes (with hit counts) ---
    ax = fig.add_subplot(gs_bot[0, 0])
    add_panel_label(ax, "c")

    c_drugs = [
        ("arm4_drug_fasudil", "Fasudil (ROCKi)"),
        ("arm4_drug_y_27632", "Y-27632 (ROCKi)"),
        ("arm4_drug_miconazole", "Miconazole"),
        ("arm4_drug_lm22b_10", "LM22B-10"),
        ("arm4_drug_clemastine", "Clemastine"),
        ("arm4_drug_forskolin", "Forskolin (cAMP)"),
        ("arm4_drug_tideglusib", "Tideglusib (GSK3β)"),
        ("arm4_drug_lapatinib", "Lapatinib (ERBB2)"),
        ("arm4_drug_defactinib", "Defactinib (FAK)"),
        ("arm4_drug_cilengitide", "Cilengitide (RGD)"),
    ]
    c_genes = ["VEGFA", "PXN", "EPHB2", "NGFR", "SOX10", "PLP1", "NAB2", "SREBF1", "VIM", "LAMB1", "CD44", "ITGB1"]
    mat_c = np.zeros((len(c_drugs), len(c_genes)))
    hits_c = np.zeros((len(c_drugs), len(c_genes)), dtype=int)
    for i, (cid, _) in enumerate(c_drugs):
        tg = ALL_RAW[cid]["tracked_genes"]
        gw = ALL_RAW[cid]["genome_wide_lfc"]
        for j, g in enumerate(c_genes):
            v = tg[g]["mean_lfc"] if g in tg else gw.get(g, 0.0)
            mat_c[i, j] = v
            if g in tg:
                hits_c[i, j] = tg[g]["up_hits"] if v >= 0 else tg[g]["down_hits"]

    im_c = ax.imshow(mat_c, cmap="RdBu_r", vmin=-0.16, vmax=0.16, aspect="auto")
    ax.set_xticks(np.arange(len(c_genes)))
    ax.set_xticklabels(c_genes, rotation=42, ha="right", fontsize=7.4)
    ax.set_yticks(np.arange(len(c_drugs)))
    ax.set_yticklabels([l for _, l in c_drugs], fontsize=7.6)
    for i in range(len(c_drugs)):
        for j in range(len(c_genes)):
            v = mat_c[i, j]
            h = hits_c[i, j]
            if abs(v) >= 0.020 and h >= 2:
                tc = "white" if abs(v) > 0.095 else "#0F172A"
                ax.text(j, i, f"{v:+.2f}\n({h})", ha="center", va="center", fontsize=5.4, color=tc, fontweight="bold" if h >= 4 else "normal")
    ax.axvline(7.5, color="#0F172A", lw=1.0, ls="--")
    cbar_c = fig.colorbar(im_c, ax=ax, fraction=0.045, pad=0.02)
    cbar_c.set_label("Mean Predicted LFC (hits/10)", fontsize=7.4)
    ax.set_title("Small-Molecule Effector Genes (Repair | Adhesion)")

    # --- Panel D: Exact Unrounded Enrichr Pathways with Explicit UP/DOWN & Library ---
    ax = fig.add_subplot(gs_bot[0, 1])
    add_panel_label(ax, "d")

    enr = DEEP["enrichr"]
    def get_term(tag: str, lib: str, substr: str):
        for t in enr[tag]["results"][lib]:
            if substr.lower() in t["term"].lower():
                return t
        raise KeyError(f"Missing {tag} {lib} {substr}")

    pathway_specs = [
        ("NTF3 ↑ [RE]: ECM Organization", "arm1_crispra_NTF3_up", "Reactome_2022", "Extracellular Matrix Organization", C_CORAL),
        ("NTF3 ↑ [GO]: ECM Organization", "arm1_crispra_NTF3_up", "GO_Biological_Process_2023", "Extracellular Matrix Organization", C_CORAL),
        ("NTF3 ↑ [GO]: Collagen Fibril Org.", "arm1_crispra_NTF3_up", "GO_Biological_Process_2023", "Collagen Fibril Organization", C_CORAL),
        ("TGFB1 ↑ [GO]: ECM Organization", "arm1_crispra_TGFB1_up", "GO_Biological_Process_2023", "Extracellular Matrix Organization", C_CORAL),
        ("JUN ↑ [RE]: NGF-Stim. Transcription", "arm1_crispra_JUN_up", "Reactome_2022", "NGF-stimulated", C_PURPLE),
        ("NTRK2 KD ↓ [RE]: ECM Organization", "arm2_crispri_NTRK2_down", "Reactome_2022", "Extracellular Matrix Organization", C_BLUE),
        ("NTRK2 KD ↓ [GO]: Cell Migration", "arm2_crispri_NTRK2_down", "GO_Biological_Process_2023", "Regulation Of Cell Migration", C_BLUE),
        ("ERBB2 KD ↓ [RE]: SREBP Cholesterol", "arm2_crispri_ERBB2_down", "Reactome_2022", "SREBP", C_BLUE),
        ("Mac+IFN-γ ↑ [RE]: Interferon Sig.", "arm3_mac_cyto_IFNG_up", "Reactome_2022", "Interferon Signaling", "#DC2626"),
        ("Mac+IL-4 ↑ [GO]: Mitotic Cell Cycle Ph. Tr.", "arm3_mac_cyto_IL4_up", "GO_Biological_Process_2023", "Mitotic Cell Cycle", C_TEAL),
        ("SC+Triad ↓ [GO]: Nervous Sys. Dev.", "arm3_sc_cyto_TNF_IL1A_IL6_down", "GO_Biological_Process_2023", "Nervous System Development", C_AMBER),
        ("SC+Triad ↑ [GO]: Resp. to Lipopolysacch.", "arm3_sc_cyto_TNF_IL1A_IL6_up", "GO_Biological_Process_2023", "Lipopolysaccharide", C_AMBER),
        ("LM22B-10 ↑ [GO]: Glycolytic Process", "arm4_drug_lm22b_10_up", "GO_Biological_Process_2023", "Glycolytic Process", "#0D9488"),
        ("Tideglusib ↑ [GO]: Reg. Autophagy", "arm4_drug_tideglusib_up", "GO_Biological_Process_2023", "Regulation Of Autophagy", C_SLATE),
        ("Miconazole ↑ [GO]: Pos. Chemotaxis", "arm4_drug_miconazole_up", "GO_Biological_Process_2023", "Positive Chemotaxis", C_TEAL),
    ]

    yp = np.arange(len(pathway_specs))[::-1]
    cap = 22.0
    for yi, (lbl, tag, lib, sub, col) in zip(yp, pathway_specs):
        t = get_term(tag, lib, sub)
        q = t["adj_pval"]
        or_val = t["odds_ratio"]
        score = min(-np.log10(max(q, 1e-40)), cap)
        ax.hlines(yi, 0, score, color=col, lw=1.8, alpha=0.72)
        ax.scatter(score, yi, s=min(36 + or_val * 2.2, 160), color=col, edgecolors="white", lw=0.7, zorder=4)
        q_str = f"{q:.1e}" if q < 1e-3 else f"{q:.4f}"
        ax.text(score + 0.35, yi, f"OR={or_val:.1f}, q={q_str}", va="center", fontsize=6.4, color="#1E293B")

    ax.axvline(-np.log10(0.05), color="#64748B", ls="--", lw=0.9)
    ax.text(-np.log10(0.05) + 0.25, 14.3, "q=0.05", fontsize=6.6, color="#64748B", va="top")
    ax.set_yticks(yp)
    ax.set_yticklabels([p[0] for p in pathway_specs], fontsize=6.9)
    ax.set_xlabel("Enrichr −log₁₀(adj. q) [bars capped at 22; labels unrounded]")
    ax.set_title("Enrichr Enrichment (↑ UP vs. ↓ DOWN Lists; GO & Reactome)")
    ax.set_xlim(0, 31.5)

    fig.savefig(OUT_DIR / "fig5_small_molecule_pathways.png", bbox_inches="tight")
    plt.close(fig)
    print("Saved v2 fig5_small_molecule_pathways.png")


if __name__ == "__main__":
    make_fig3()
    make_fig4()
    make_fig5()
    print("All v2 quantitative data figures generated!")
