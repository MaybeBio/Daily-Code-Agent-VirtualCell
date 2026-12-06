"""Generate 4-panel publication figure for Orthogonal Human Genetics & NCI-ALMANAC Cisplatin Synergy.

Panel A: Human Genetic Causal Anchoring (Open Targets 26.9 eGFR GWAS & High-Conf eGFR GWAS)
         across all six 10-donor KPMP AKI tested drugs — showing selective enrichment for VORINOSTAT alone.
Panel B: NCI-ALMANAC 100-drug Cisplatin Synergy Rank Curve (NCI-60 pan-cancer benchmark, SYNERGxDB)
         showing VORINOSTAT #1 by mean (+57.1) / #2 by median (+57.0) vs FDA protectant AMIFOSTINE (#71, -24.0).
Panel C: Paired Head-to-Head Tissue-Lineage Cisplatin Synergy (VORINOSTAT vs AMIFOSTINE across 57 matched
         NCI-60 cell lines, mean Δ=+87.0, paired p=1.76e-13).
Panel D: Platinum Specificity (Cisplatin vs Oxaliplatin vs Carboplatin across NCI-60) for Vorinostat vs Amifostine.
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
_art_env = os.environ.get("CISPROTECT_ARTIFACT_DIR")
ARTIFACT_DIR = Path(_art_env) if _art_env else None


def main() -> None:
    gen = pd.read_csv(RESULTS_DIR / "human_genetic_enrichment_10donor.csv")
    alm = pd.read_csv(RESULTS_DIR / "synergxdb_cisplatin_nci_almanac_all100.csv")
    tis = pd.read_csv(RESULTS_DIR / "synergxdb_vorinostat_vs_amifostine_by_tissue.csv")
    plat = pd.read_csv(RESULTS_DIR / "synergxdb_platinum_specificity.csv")

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "xtick.color": "#1e293b",
        "ytick.color": "#1e293b",
        "text.color": "#0f172a",
    })

    fig = plt.figure(figsize=(20.2, 6.6), dpi=300, facecolor="white")
    # Explicit subplot positions [left, bottom, width, height] for crystal-clear spacing & zero overlap
    axA = fig.add_axes([0.045, 0.165, 0.250, 0.675])
    axB = fig.add_axes([0.340, 0.165, 0.220, 0.675])
    axC = fig.add_axes([0.648, 0.165, 0.195, 0.675])
    axD = fig.add_axes([0.875, 0.165, 0.112, 0.675])

    # ------------------------------------------------------------------
    # PANEL A: Human Genetic Causal Anchoring (Open Targets 26.9 eGFR GWAS)
    # ------------------------------------------------------------------
    drug_order = ["VORINOSTAT", "TELMISARTAN", "FENOFIBRATE", "BICALUTAMIDE", "BARICITINIB", "PANTOPRAZOLE"]
    drug_labels = [
        "Vorinostat\n(HDACi)",
        "Telmisartan\n(ARB/PPARγ)",
        "Fenofibrate\n(PPARα)",
        "Bicalutamide\n(AR block)",
        "Baricitinib\n(JAK1/2i)",
        "Pantoprazole\n(Neg. Ctrl)",
    ]
    g_all = gen[gen["genetic_set"] == "OT_eGFR_GWAS"].set_index("drug").loc[drug_order]
    g_hc = gen[gen["genetic_set"] == "OT_eGFR_HighConf"].set_index("drug").loc[drug_order]

    x = np.arange(len(drug_order))
    w = 0.36
    # Put High-Conf (taller for Vorinostat) on LEFT, All eGFR GWAS on RIGHT so annotations never cross bars!
    axA.bar(
        x - w / 2,
        g_hc["fold_enrichment"],
        width=w,
        color=["#0284c7" if d == "VORINOSTAT" else "#cbd5e1" for d in drug_order],
        edgecolor="#0f172a",
        linewidth=0.7,
        label="High-Conf. eGFR GWAS (gen ≥ 0.50, n = 1,452)",
        zorder=3,
    )
    axA.bar(
        x + w / 2,
        g_all["fold_enrichment"],
        width=w,
        color=["#0f766e" if d == "VORINOSTAT" else "#94a3b8" for d in drug_order],
        edgecolor="#0f172a",
        linewidth=0.7,
        label="Open Targets eGFR GWAS (n = 3,657)",
        zorder=3,
    )
    axA.axhline(1.0, color="#dc2626", linestyle="--", linewidth=1.1, zorder=2, label="Null expectation (1.0×)")

    for i, d in enumerate(drug_order):
        fe1 = g_all.loc[d, "fold_enrichment"]
        fe2 = g_hc.loc[d, "fold_enrichment"]
        if d == "VORINOSTAT":
            axA.text(
                i - w / 2 + 0.08,
                fe2 + 0.08,
                "3.03× (8/35)\np = 0.0039**",
                ha="center",
                va="bottom",
                fontsize=7.6,
                fontweight="bold",
                color="#0369a1",
            )
            axA.annotate(
                "2.25× (15/35)\np = 0.0010**",
                xy=(i + w / 2 + 0.04, fe1),
                xytext=(i + 0.62, 2.38),
                ha="left",
                va="center",
                fontsize=7.6,
                fontweight="bold",
                color="#0f766e",
                arrowprops=dict(arrowstyle="-|>", color="#0f766e", lw=1.0, connectionstyle="arc3,rad=-0.10"),
                zorder=6,
            )
        else:
            axA.text(i - w / 2, fe2 + 0.05, f"{fe2:.2f}×", ha="center", va="bottom", fontsize=7.0, color="#64748b")
            axA.text(i + w / 2, fe1 + 0.05, f"{fe1:.2f}×", ha="center", va="bottom", fontsize=7.0, color="#475569")

    callout_txt = (
        "Vorinostat consensus rescued AKI genes (≥3/10 donors):\n"
        "• High-Conf eGFR GWAS: DCDC2, TPM1, ARHGAP29,\n"
        "  SDC1, PAX8 (CKD), IFITM3, ADAMTS1, MUC1\n"
        "• GWAS × Kidney Cortex eGene coloc: CDH6 (5/10)\n"
        "• Kidney Cortex eGenes: PON2 (5/10), HAVCR1, GTF2H5"
    )
    axA.text(
        0.98, 0.725, callout_txt, transform=axA.transAxes,
        ha="right", va="top", fontsize=6.9, color="#0f172a",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#f0fdfa", edgecolor="#0f766e", linewidth=0.9),
    )

    axA.set_xticks(x)
    axA.set_xticklabels(drug_labels, fontsize=7.6)
    axA.set_xlim(-0.62, 5.60)
    axA.set_ylabel("Fold Enrichment Over Background (19,231 genes)", fontsize=9.1, fontweight="bold")
    axA.set_ylim(0, 3.85)
    axA.grid(axis="y", linestyle=":", alpha=0.45, zorder=0)
    axA.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cbd5e1")
    axA.set_title("A. Selective Human eGFR GWAS Enrichment\n(Consensus 10-Donor KPMP AKI Rescued Genes)", fontsize=10.2, fontweight="bold", pad=10)

    # ------------------------------------------------------------------
    # PANEL B: NCI-ALMANAC 100-Drug Cisplatin Synergy Rank Curve
    # ------------------------------------------------------------------
    alm_sorted = alm.sort_values(["median_comboscore", "mean_comboscore"], ascending=[False, False]).reset_index(drop=True)
    ranks = np.arange(1, len(alm_sorted) + 1)
    meds = alm_sorted["median_comboscore"].values

    axB.axhspan(50, 85, color="#ecfdf5", alpha=0.72, zorder=0)
    axB.axhspan(-115, -20, color="#fef2f2", alpha=0.5, zorder=0)
    axB.axhline(0, color="#334155", linestyle="-", linewidth=0.9, zorder=1)
    axB.axhline(50, color="#059669", linestyle="--", linewidth=0.9, alpha=0.8, zorder=1)
    axB.axhline(-13.0, color="#64748b", linestyle=":", linewidth=1.0, zorder=1)

    axB.plot(ranks, meds, color="#94a3b8", linewidth=1.3, zorder=2)
    axB.scatter(ranks, meds, s=16, color="#cbd5e1", edgecolor="#64748b", linewidth=0.4, zorder=3)

    highlights = {
        "ROMIDEPSIN": ("#1 Romidepsin (+58.5)\n(sister HDACi)", "#0284c7", (14, 68), "left"),
        "VORINOSTAT": ("#2 VORINOSTAT (+57.0)\n(#1 mean +57.1, 87% >0)\np = 6.35×10⁻¹⁹ vs others", "#0f766e", (14, 34), "left"),
        "DEXRAZOXANE": ("#9 Dexrazoxane (+21.0)", "#2563eb", (24, 15), "left"),
        "ALLOPURINOL": ("#31 Allopurinol (+0.5)", "#475569", (44, 6), "left"),
        "RUXOLITINIB": ("#61 Ruxolitinib (-17.0)", "#d97706", (16, -42), "left"),
        "AMIFOSTINE": ("#71 AMIFOSTINE (-24.0)\n(FDA cisplatin protectant:\ntumor antagonism!)", "#dc2626", (18, -78), "left"),
    }
    for key, (label, col, xytext, ha) in highlights.items():
        row = alm_sorted[alm_sorted["partner_upper"] == key]
        if row.empty:
            continue
        rk = int(row["rank_by_median_cs"].iloc[0])
        val = float(row["median_comboscore"].iloc[0])
        sz = 95 if key in ("VORINOSTAT", "AMIFOSTINE") else 55
        marker = "D" if key == "VORINOSTAT" else ("X" if key == "AMIFOSTINE" else "o")
        axB.scatter([rk], [val], s=sz, color=col, edgecolor="#0f172a", linewidth=0.9, marker=marker, zorder=6)
        axB.annotate(
            label,
            xy=(rk, val),
            xytext=xytext,
            ha=ha,
            va="center",
            fontsize=7.2 if key not in ("VORINOSTAT", "AMIFOSTINE") else 7.6,
            fontweight="bold" if key in ("VORINOSTAT", "AMIFOSTINE") else "normal",
            color=col,
            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, connectionstyle="arc3,rad=0.12"),
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=col, alpha=0.94, lw=0.8) if key in ("VORINOSTAT", "AMIFOSTINE") else None,
            zorder=7,
        )

    axB.text(98, 52.5, "Strong Synergy (≥+50)", ha="right", va="bottom", fontsize=7.0, color="#047857", style="italic")
    axB.text(98, -11.0, "100-drug median (-13.0)", ha="right", va="bottom", fontsize=6.9, color="#475569")

    axB.set_xlim(-2, 103)
    axB.set_ylim(-110, 82)
    axB.set_xlabel("Rank Among 100 FDA Drugs + Cisplatin (NCI-ALMANAC)", fontsize=8.8, fontweight="bold")
    axB.set_ylabel("Median NCI ComboScore (NCI-60 Panel)", fontsize=9.1, fontweight="bold")
    axB.grid(axis="y", linestyle=":", alpha=0.4, zorder=0)
    axB.set_title("B. Pan-Cancer Cisplatin Synergy Rank\n(NCI-ALMANAC / SYNERGxDB, 100 × 60)", fontsize=10.2, fontweight="bold", pad=10)

    # ------------------------------------------------------------------
    # PANEL C: Tissue-Lineage Paired Dumbbell (Vorinostat vs Amifostine, UNOBSTRUCTED!)
    # ------------------------------------------------------------------
    tis_plot = tis[tis["vor_n_lines"] >= 2].sort_values("vor_median_cs", ascending=True).reset_index(drop=True)
    y = np.arange(len(tis_plot))
    tissue_pretty = {
        "blood": "Leukemia / Blood (n=6)",
        "ovary": "Ovarian★ (n=7)",
        "lung": "NSCLC Lung★ (n=8)",
        "breast": "Breast (n=6)",
        "brain": "CNS / Brain (n=6)",
        "prostate": "Prostate (n=2)",
        "kidney": "Renal / RCC (n=8)",
        "skin": "Melanoma (n=9)",
        "colorectal": "Colorectal (n=7)",
    }

    axC.axvline(0, color="#334155", linestyle="-", linewidth=0.9, zorder=1)
    axC.axvline(50, color="#059669", linestyle="--", linewidth=0.85, alpha=0.75, zorder=1)
    axC.axvspan(50, 125, color="#ecfdf5", alpha=0.65, zorder=0)
    axC.axvspan(-108, 0, color="#fef2f2", alpha=0.38, zorder=0)

    for idx, r in tis_plot.iterrows():
        axC.plot([r["ami_median_cs"], r["vor_median_cs"]], [idx, idx], color="#64748b", linewidth=1.9, zorder=2)
    axC.scatter(tis_plot["ami_median_cs"], y, s=68, color="#dc2626", marker="X", edgecolor="#0f172a", lw=0.7, zorder=4, label="Cisplatin + Amifostine")
    axC.scatter(tis_plot["vor_median_cs"], y, s=74, color="#0f766e", marker="D", edgecolor="#0f172a", lw=0.7, zorder=5, label="Cisplatin + Vorinostat")

    for idx, r in tis_plot.iterrows():
        axC.text(r["vor_median_cs"] + 4.0, idx, f"+{r['vor_median_cs']:.0f}", va="center", ha="left", fontsize=7.6, fontweight="bold", color="#0f766e")
        axC.text(r["ami_median_cs"] - 4.0, idx, f"{r['ami_median_cs']:.0f}", va="center", ha="right", fontsize=7.4, color="#b91c1c")

    axC.set_yticks(y)
    axC.set_yticklabels([tissue_pretty.get(t, t.title()) for t in tis_plot["tissue"]], fontsize=8.3)
    axC.set_xlim(-106, 120)
    axC.set_ylim(-0.7, len(tis_plot) + 0.65)
    axC.set_xlabel("Median NCI ComboScore\n(+ Tumor Synergy / - Tumor Protection)", fontsize=8.7, fontweight="bold")
    axC.grid(axis="x", linestyle=":", alpha=0.4, zorder=0)
    axC.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cbd5e1")
    axC.set_title("C. Matched NCI-60 Head-to-Head\n(Vor > Ami: 53/57 = 93%, p = 1.76×10⁻¹³)", fontsize=10.2, fontweight="bold", pad=10)

    # ------------------------------------------------------------------
    # PANEL D: Platinum Specificity (Cisplatin vs Oxaliplatin vs Carboplatin)
    # ------------------------------------------------------------------
    plat_order = ["CISPLATIN", "OXALIPLATIN", "CARBOPLATIN"]
    vor_p = plat[plat["partner"] == "VORINOSTAT"].set_index("platinum").loc[plat_order]
    ami_p = plat[plat["partner"] == "AMIFOSTINE"].set_index("platinum").loc[plat_order]

    px = np.arange(len(plat_order))
    pw = 0.36
    axD.axhline(0, color="#334155", linewidth=0.9, zorder=1)
    axD.axhline(50, color="#059669", linestyle="--", linewidth=0.8, alpha=0.7, zorder=1)
    axD.axhspan(50, 80, color="#ecfdf5", alpha=0.6, zorder=0)
    axD.axhspan(-42, 0, color="#fef2f2", alpha=0.35, zorder=0)

    axD.bar(
        px - pw / 2,
        vor_p["median_comboscore"],
        width=pw,
        color=["#0f766e", "#64748b", "#64748b"],
        edgecolor="#0f172a",
        lw=0.7,
        label="Vorinostat",
        zorder=3,
    )
    axD.bar(
        px + pw / 2,
        ami_p["median_comboscore"],
        width=pw,
        color="#ef4444",
        edgecolor="#0f172a",
        lw=0.7,
        alpha=0.85,
        label="Amifostine",
        zorder=3,
    )
    for i, p_name in enumerate(plat_order):
        v1 = vor_p.loc[p_name, "median_comboscore"]
        v2 = ami_p.loc[p_name, "median_comboscore"]
        axD.text(i - pw / 2, v1 + (2.5 if v1 >= 0 else -2.5), f"{v1:+.0f}",
                 ha="center", va="bottom" if v1 >= 0 else "top",
                 fontsize=7.6, fontweight="bold", color="#0f766e" if v1 > 0 else "#334155")
        axD.text(i + pw / 2, v2 - 2.5, f"{v2:+.0f}", ha="center", va="top", fontsize=7.4, color="#b91c1c")

    axD.text(0 - pw / 2 + 0.08, 66.5, "p=1.2×10⁻⁸", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#0f766e")

    axD.set_xticks(px)
    axD.set_xticklabels(["Cispl.\n(AKI)", "Oxali.", "Carbo."], fontsize=8.0)
    axD.set_xlim(-0.62, 2.58)
    axD.set_ylim(-38, 78)
    axD.set_ylabel("Median ComboScore", fontsize=8.8, fontweight="bold")
    axD.grid(axis="y", linestyle=":", alpha=0.4, zorder=0)
    axD.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cbd5e1")
    axD.set_title("D. Platinum Specificity\n(NCI-60 Panel)", fontsize=10.2, fontweight="bold", pad=10)

    # Super-title & cleanly wrapped 2-line footer caption
    fig.suptitle(
        "Orthogonal Validation of Vorinostat: Causal Human Kidney Genetics & Pan-Cancer Cisplatin Synergy",
        fontsize=13.5,
        fontweight="bold",
        y=0.962,
        color="#0f172a",
    )
    fig.text(
        0.5,
        0.022,
        "★ Frontline clinical cisplatin solid-tumor indications: Amifostine is FDA-approved specifically for cisplatin nephroprotection in ovarian cancer yet exhibits median -79.0 ComboScore antagonism\n"
        "vs. Vorinostat +91.0 (+170-point reversal; NSCLC Lung +81.5 vs. -37.5). Paired 57-line NCI-60 test includes n=1 mesothelioma line (-43 vs -56; paired Wilcoxon p = 8.57×10⁻¹⁰; t-test p = 1.76×10⁻¹³).",
        ha="center",
        va="bottom",
        fontsize=8.0,
        color="#475569",
    )

    out_repo = RESULTS_DIR / "orthogonal_genetics_and_synergy_figure.png"
    fig.savefig(out_repo, dpi=300)
    print(f"Saved clean 4-panel figure to: {out_repo}")
    if ARTIFACT_DIR is not None:
        ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
        out_art = ARTIFACT_DIR / "orthogonal_genetics_and_synergy_figure.png"
        shutil.copy2(out_repo, out_art)
        print(f"Copied figure to artifact dir: {out_art}")


if __name__ == "__main__":
    main()
