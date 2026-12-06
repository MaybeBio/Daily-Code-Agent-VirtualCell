"""Generate Elsevier / Kidney International Reports compliant Graphical Abstract (300 DPI).

Specs: Landscape 14.0 x 6.2 in (4200 x 1860 px @ 300 DPI), exceeds Elsevier minimum 531 x 1328 px,
crisp vector-rendered boxes, visual mini-charts, zero text overlap, legible at journal thumbnail scale.
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = Path(__file__).resolve().parents[1]
SUB_DIR = ROOT / "manuscript" / "submission_package"
SUB_DIR.mkdir(parents=True, exist_ok=True)
_art_env = os.environ.get("CISPROTECT_ARTIFACT_DIR")
ARTIFACT_DIR = Path(_art_env) if _art_env else None


def draw_card(ax, x, y, w, h, fc="#ffffff", ec="#cbd5e1", lw=1.4, r=0.015, zorder=2):
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.004,rounding_size={r}",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=zorder,
    )
    ax.add_patch(box)
    return box


def draw_arrow(ax, x1, y1, x2, y2, color="#0f766e"):
    arr = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>,head_length=9,head_width=6",
        color=color, linewidth=2.4, zorder=10,
    )
    ax.add_patch(arr)


def main() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    })

    fig = plt.figure(figsize=(14.0, 6.2), dpi=300, facecolor="#f8fafc")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # ------------------------------------------------------------------
    # TOP TITLE BANNER (Elsevier KI Reports deep navy/teal clinical style)
    # ------------------------------------------------------------------
    draw_card(ax, 0.015, 0.875, 0.970, 0.105, fc="#0f172a", ec="#0f172a", lw=0, r=0.014, zorder=2)
    ax.text(
        0.50, 0.946,
        "CellGemma Operating Envelope Audit & Multi-Modal Onconephrology Drug Repurposing",
        ha="center", va="center", fontsize=15.0, fontweight="bold", color="#ffffff", zorder=3,
    )
    ax.text(
        0.50, 0.903,
        "307 Bit-Exact bfloat16 Inferences  •  Adult Human KPMP v1.5 (20 Donors)  •  OpenFDA FAERS (N = 79,026)  •  Open Targets eGFR GWAS  •  NCI-ALMANAC (100 × 60)",
        ha="center", va="center", fontsize=8.8, color="#99f6e4", fontweight="bold", zorder=3,
    )

    # ------------------------------------------------------------------
    # COLUMN 1: FOUNDATION MODEL OPERATING ENVELOPE AUDIT
    # ------------------------------------------------------------------
    c1_x, c1_w = 0.018, 0.295
    draw_card(ax, c1_x, 0.135, c1_w, 0.715, fc="#ffffff", ec="#cbd5e1", lw=1.4, r=0.015, zorder=2)
    draw_card(ax, c1_x, 0.785, c1_w, 0.065, fc="#1e3a5f", ec="#1e3a5f", lw=0, r=0.012, zorder=3)
    ax.text(c1_x + c1_w / 2, 0.818, "1. Audit google/cellgemma-e4b", ha="center", va="center",
            fontsize=11.0, fontweight="bold", color="#ffffff", zorder=4)

    # Red OOD failure box
    draw_card(ax, c1_x + 0.014, 0.495, c1_w - 0.028, 0.265, fc="#fef2f2", ec="#ef4444", lw=1.2, r=0.012, zorder=3)
    ax.text(c1_x + 0.026, 0.735, "OUT-OF-DISTRIBUTION FAILURES", ha="left", va="center",
            fontsize=8.6, fontweight="bold", color="#b91c1c", zorder=4)
    ax.text(
        c1_x + 0.026, 0.610,
        "✗  Bulk Kidney Organoids (GSE145085):\n"
        "     Severe early-stopping collapse (med. 47 genes)\n"
        "✗  Renal Endothelium (KPMP EC):\n"
        "     5/6 runs collapsed (10–49 +only genes)\n"
        "✗  Inorganic Platinum SMILES (Cisplatin):\n"
        "     0/30 canonical p53/AKI hits (CDKN1A, HAVCR1)",
        ha="left", va="center", fontsize=7.8, color="#7f1d1d", linespacing=1.42, zorder=4,
    )

    # Green validated domain box
    draw_card(ax, c1_x + 0.014, 0.160, c1_w - 0.028, 0.308, fc="#f0fdfa", ec="#0f766e", lw=1.3, r=0.012, zorder=3)
    ax.text(c1_x + 0.026, 0.442, "VALIDATED OPERATING ENVELOPE", ha="left", va="center",
            fontsize=8.6, fontweight="bold", color="#0f766e", zorder=4)
    ax.text(
        c1_x + 0.026, 0.300,
        "✓  Adult Human KPMP Proximal Tubules:\n"
        "     0% collapse (190/190 full outputs; 8.08 GB MLX)\n"
        "✓  10 Independent Healthy Human Kidneys:\n"
        "     IFNG recapitulates 2,771 human AKI DEGs at\n"
        "     88.9% accuracy (r = +0.669, P = 4.1×10⁻⁸)\n"
        "✓  Organic FDA Drugs & Cytokines:\n"
        "     Faithful pathway & state-dependent responses",
        ha="left", va="center", fontsize=7.8, color="#134e4a", linespacing=1.40, zorder=4,
    )

    # Arrow 1 -> 2
    draw_arrow(ax, c1_x + c1_w + 0.003, 0.49, c1_x + c1_w + 0.031, 0.49, color="#0f766e")

    # ------------------------------------------------------------------
    # COLUMN 2: 60-DRUG SCREEN & 10-PATIENT PAIRED VERIFICATION
    # ------------------------------------------------------------------
    c2_x, c2_w = 0.348, 0.295
    draw_card(ax, c2_x, 0.135, c2_w, 0.715, fc="#ffffff", ec="#cbd5e1", lw=1.4, r=0.015, zorder=2)
    draw_card(ax, c2_x, 0.785, c2_w, 0.065, fc="#0f766e", ec="#0f766e", lw=0, r=0.012, zorder=3)
    ax.text(c2_x + c2_w / 2, 0.818, "2. Screen 60 FDA Drugs → 10 AKI Kidneys", ha="center", va="center",
            fontsize=10.6, fontweight="bold", color="#ffffff", zorder=4)

    # Top box: 60-drug screen
    draw_card(ax, c2_x + 0.014, 0.585, c2_w - 0.028, 0.178, fc="#f8fafc", ec="#94a3b8", lw=1.0, r=0.012, zorder=3)
    ax.text(c2_x + 0.026, 0.740, "60 ORGANIC FDA DRUGS ON ADULT AKI PT", ha="left", va="center",
            fontsize=8.2, fontweight="bold", color="#1e293b", zorder=4)
    ax.text(
        c2_x + 0.026, 0.656,
        "•  27 curated onconephrology + 33 blind ChEMBL\n"
        "•  Nephrotoxins caught blind at bottom of screen:\n"
        "   #60 Pantoprazole (+0.50), #57 Ondansetron (+0.38),\n"
        "   #54 Lansoprazole (+0.27) — all FAERS-confirmed",
        ha="left", va="center", fontsize=7.6, color="#334155", linespacing=1.38, zorder=4,
    )

    # Middle mini bar chart inset inside Column 2: 10-Patient Paired AKI Reversal
    ax_bar = fig.add_axes([c2_x + 0.098, 0.318, c2_w - 0.118, 0.222])
    drugs_c2 = ["Pantoprazole (Ctrl)", "Iloprost (FP)", "Fenofibrate", "Telmisartan", "Baricitinib", "Bicalutamide", "VORINOSTAT"]
    vals_c2 = [0.238, 0.123, -0.019, -0.038, -0.061, -0.109, -0.239]
    cols_c2 = ["#dc2626", "#94a3b8", "#64748b", "#64748b", "#64748b", "#0284c7", "#0f766e"]
    y_pos = range(len(drugs_c2))
    ax_bar.barh(y_pos, vals_c2, color=cols_c2, edgecolor="#0f172a", linewidth=0.5, height=0.62)
    ax_bar.axvline(0, color="#334155", linewidth=0.8)
    ax_bar.set_yticks(y_pos)
    ax_bar.set_yticklabels(drugs_c2, fontsize=6.9, fontweight="bold")
    ax_bar.set_xlim(-0.30, 0.30)
    ax_bar.set_xticks([-0.25, 0, 0.25])
    ax_bar.tick_params(axis="x", labelsize=6.6)
    ax_bar.set_xlabel("10-Patient Mean AKI r (Negative = Rescue)", fontsize=6.8, fontweight="bold", labelpad=2)
    ax_bar.set_title("10-Donor Paired AKI Verification", fontsize=8.0, fontweight="bold", color="#0f172a", pad=4)
    ax_bar.set_facecolor("#ffffff")
    for sp in ("top", "right"):
        ax_bar.spines[sp].set_visible(False)
    ax_bar.text(-0.12, 6, "8/10*", ha="center", va="center", fontsize=6.9, fontweight="bold", color="#ffffff")

    # Bottom biomarker badge
    draw_card(ax, c2_x + 0.014, 0.148, c2_w - 0.028, 0.095, fc="#eff6ff", ec="#2563eb", lw=1.1, r=0.010, zorder=3)
    ax.text(
        c2_x + c2_w / 2, 0.196,
        "Precision Biomarker Stratification (n = 10 AKI Patients):\n"
        "Vorinostat rescue scales with baseline HAVCR1 (KIM-1)\n"
        "Spearman r = −0.758, P = 0.011  |  Paired FDR = 0.0163",
        ha="center", va="center", fontsize=7.5, fontweight="bold", color="#1e3a8a", linespacing=1.32, zorder=4,
    )

    # Arrow 2 -> 3
    draw_arrow(ax, c2_x + c2_w + 0.003, 0.49, c2_x + c2_w + 0.031, 0.49, color="#0f766e")

    # ------------------------------------------------------------------
    # COLUMN 3: SIX-PILLAR CONVERGENCE ON VORINOSTAT
    # ------------------------------------------------------------------
    c3_x, c3_w = 0.678, 0.306
    draw_card(ax, c3_x, 0.135, c3_w, 0.715, fc="#ffffff", ec="#0f766e", lw=2.0, r=0.015, zorder=2)
    draw_card(ax, c3_x, 0.785, c3_w, 0.065, fc="#047857", ec="#047857", lw=0, r=0.012, zorder=3)
    ax.text(c3_x + c3_w / 2, 0.818, "3. Six-Pillar Winner: VORINOSTAT", ha="center", va="center",
            fontsize=11.0, fontweight="bold", color="#ffffff", zorder=4)

    # Pillar cards (Genetics + FAERS)
    draw_card(ax, c3_x + 0.014, 0.644, c3_w - 0.028, 0.122, fc="#f0fdfa", ec="#0f766e", lw=1.0, r=0.010, zorder=3)
    ax.text(c3_x + 0.025, 0.746, "CAUSAL HUMAN KIDNEY GENETICS (SELECTIVE)", ha="left", va="center",
            fontsize=7.9, fontweight="bold", color="#0f766e", zorder=4)
    ax.text(
        c3_x + 0.025, 0.686,
        "•  3.03× High-Conf. eGFR GWAS (8/35, P = 0.0039)\n"
        "•  2.25× All Open Targets eGFR GWAS (15/35, P = 0.0010)\n"
        "•  Rescues CDH6 (coloc), PAX8, MUC1, SDC1, DCDC2\n"
        "•  All other 5 drugs: null GWAS enrichment (P = 0.25–0.98)",
        ha="left", va="center", fontsize=7.1, color="#134e4a", linespacing=1.28, zorder=4,
    )

    draw_card(ax, c3_x + 0.014, 0.542, c3_w - 0.028, 0.088, fc="#f8fafc", ec="#94a3b8", lw=1.0, r=0.010, zorder=3)
    ax.text(c3_x + 0.025, 0.610, "OPENFDA FAERS (79,026 CISPLATIN REPORTS)", ha="left", va="center",
            fontsize=7.9, fontweight="bold", color="#1e293b", zorder=4)
    ax.text(
        c3_x + 0.025, 0.568,
        "•  Vorinostat: ROR = 0.841 (N = 151, non-nephrotoxic)\n"
        "•  Controls: Pantoprazole 1.51 | Ondansetron 1.27 | Gentamicin 3.18",
        ha="left", va="center", fontsize=7.1, color="#334155", linespacing=1.30, zorder=4,
    )

    # Mini grouped bar chart inside Column 3: NCI-ALMANAC Head-to-Head (Vorinostat vs Amifostine)
    ax_syn = fig.add_axes([c3_x + 0.062, 0.278, c3_w - 0.080, 0.222])
    cats = ["All NCI-60\n(n=57)", "Ovarian★\n(n=7)", "Lung★\n(n=8)", "Renal\n(n=8)"]
    vor_s = [57.0, 91.0, 81.5, 54.5]
    ami_s = [-24.0, -79.0, -37.5, -37.5]
    x_s = range(len(cats))
    w_s = 0.36
    ax_syn.bar([i - w_s / 2 for i in x_s], vor_s, width=w_s, color="#0f766e", edgecolor="#0f172a", lw=0.6, label="Vorinostat")
    ax_syn.bar([i + w_s / 2 for i in x_s], ami_s, width=w_s, color="#dc2626", edgecolor="#0f172a", lw=0.6, label="Amifostine")
    ax_syn.axhline(0, color="#334155", lw=0.8)
    vor_lbls = ["+57", "+91", "+81.5", "+54.5"]
    ami_lbls = ["−24", "−79", "−37.5", "−37.5"]
    for i, (v, a, vl, al) in enumerate(zip(vor_s, ami_s, vor_lbls, ami_lbls)):
        ax_syn.text(i - w_s / 2, v + 4, vl, ha="center", va="bottom", fontsize=6.4, fontweight="bold", color="#0f766e")
        ax_syn.text(i + w_s / 2, a - 5, al, ha="center", va="top", fontsize=6.4, fontweight="bold", color="#b91c1c")
    ax_syn.set_xticks(x_s)
    ax_syn.set_xticklabels(cats, fontsize=6.7, fontweight="bold")
    ax_syn.tick_params(axis="x", pad=2)
    ax_syn.set_ylim(-106, 116)
    ax_syn.set_yticks([-80, -40, 0, 40, 80])
    ax_syn.tick_params(axis="y", labelsize=6.5)
    ax_syn.set_ylabel("NCI ComboScore", fontsize=6.9, fontweight="bold")
    ax_syn.set_title("NCI-ALMANAC Cisplatin Synergy (#1 Mean / #2 Med. of 100)", fontsize=7.4, fontweight="bold", color="#0f172a", pad=4)
    ax_syn.legend(loc="lower left", fontsize=6.4, frameon=True, facecolor="white", edgecolor="#cbd5e1")
    ax_syn.set_facecolor("#ffffff")
    for sp in ("top", "right"):
        ax_syn.spines[sp].set_visible(False)

    draw_card(ax, c3_x + 0.014, 0.146, c3_w - 0.028, 0.062, fc="#ecfdf5", ec="#059669", lw=1.0, r=0.008, zorder=3)
    ax.text(
        c3_x + c3_w / 2, 0.177,
        "Vorinostat > Amifostine in 53/57 (93%) tumor lines (P = 1.76×10⁻¹³)\n"
        "Specific to Cisplatin (+57) vs. Carboplatin (−14) & Oxaliplatin (−13)",
        ha="center", va="center", fontsize=7.0, fontweight="bold", color="#047857", linespacing=1.28, zorder=4,
    )

    # ------------------------------------------------------------------
    # BOTTOM CONCLUSION BAR
    # ------------------------------------------------------------------
    draw_card(ax, 0.015, 0.020, 0.970, 0.088, fc="#0f766e", ec="#0f766e", lw=0, r=0.012, zorder=2)
    ax.text(
        0.50, 0.075,
        "CONCLUSION: Operating CellGemma within its verified adult human proximal-tubule domain + six-pillar triangulation identifies",
        ha="center", va="center", fontsize=9.8, fontweight="bold", color="#ecfdf5", zorder=3,
    )
    ax.text(
        0.50, 0.041,
        "biomarker-stratified (HAVCR1-high) VORINOSTAT — simultaneously reversing human AKI tubules & synergizing with cisplatin in solid tumors.",
        ha="center", va="center", fontsize=10.2, fontweight="bold", color="#ffffff", zorder=3,
    )

    out_sub = SUB_DIR / "Graphical_Abstract.png"
    fig.savefig(out_sub, dpi=300)
    print(f"Saved Graphical Abstract: {out_sub}")
    if ARTIFACT_DIR is not None:
        ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
        out_art = ARTIFACT_DIR / "graphical_abstract_kir.png"
        shutil.copy2(out_sub, out_art)
        print(f"Copied Graphical Abstract to artifact dir: {out_art}")


if __name__ == "__main__":
    main()
