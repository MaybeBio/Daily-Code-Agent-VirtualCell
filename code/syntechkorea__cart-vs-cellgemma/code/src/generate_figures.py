"""Step 6: Generate 4 publication-quality portfolio figures from Step 3-5 results."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

FIG_DIR = Path("figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "AppleGothic"],
    "axes.edgecolor": "#cbd5e1",
    "axes.linewidth": 1.0,
    "axes.grid": True,
    "grid.color": "#e2e8f0",
    "grid.linestyle": "--",
    "grid.alpha": 0.7,
    "figure.facecolor": "white",
    "axes.facecolor": "#fcfcfd",
})


def load_all():
    cohort = json.loads(Path("results/clinical_cohort_summary.json").read_text())
    bench = json.loads(Path("results/step4_benchmark_results.json").read_text())
    screen = json.loads(Path("results/step5_virtual_screen_results.json").read_text())
    return cohort, bench, screen


def make_fig1(cohort: dict) -> None:
    patients = cohort["patients"]
    cr = [p for p in patients if p["response"] == "CR"]
    pd = [p for p in patients if p["response"] == "PD"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4), dpi=220)

    # Panel A: Patient-level Stemness vs Exhaustion scatter
    ax1.scatter(
        [p["signatures"]["Exhaustion_Dysfunction"] for p in cr],
        [p["signatures"]["Stemness_Memory"] for p in cr],
        s=110, color="#0d9488", edgecolor="#0f172a", linewidth=1.2, label="Complete Responder (CR, n=4)", zorder=4
    )
    ax1.scatter(
        [p["signatures"]["Exhaustion_Dysfunction"] for p in pd],
        [p["signatures"]["Stemness_Memory"] for p in pd],
        s=110, color="#e11d48", marker="s", edgecolor="#0f172a", linewidth=1.2, label="Progressive Disease (PD, n=4)", zorder=4
    )
    for p in patients:
        ax1.annotate(
            p["id"],
            (p["signatures"]["Exhaustion_Dysfunction"], p["signatures"]["Stemness_Memory"]),
            xytext=(6, 4), textcoords="offset points", fontsize=9, fontweight="bold", color="#334155"
        )
    ax1.set_xlabel("Exhaustion / Dysfunction Signature (log1p)", fontsize=10.5, fontweight="bold")
    ax1.set_ylabel("Stemness / Memory Signature (log1p)", fontsize=10.5, fontweight="bold")
    ax1.set_title("A. Clinical CAR-T Infusion Products (GSE151511, 32,460 cells)", fontsize=11, fontweight="bold", pad=10)
    ax1.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.8)

    # Panel B: Cohort Mean Comparison Bar Chart
    sigs = ["Stemness_Memory", "Exhaustion_Dysfunction", "TRM_Signature", "Effector_Cytotoxicity"]
    labels = ["Stemness /\nMemory", "Exhaustion /\nDysfunction", "TRM\nSignature", "Effector /\nCytotoxicity"]
    cr_vals = [cohort["cohort_means"]["CR"][s] for s in sigs]
    pd_vals = [cohort["cohort_means"]["PD"][s] for s in sigs]
    x = np.arange(len(sigs))
    w = 0.34
    ax2.bar(x - w / 2, cr_vals, w, color="#0d9488", edgecolor="#0f172a", linewidth=0.8, label="CR Mean (n=4)")
    ax2.bar(x + w / 2, pd_vals, w, color="#e11d48", edgecolor="#0f172a", linewidth=0.8, label="PD Mean (n=4)")
    for i, (cv, pv) in enumerate(zip(cr_vals, pd_vals)):
        diff = cv - pv
        top = max(cv, pv) + 0.04
        col = "#0f766e" if diff > 0 else "#be123c"
        ax2.text(i, top, f"Δ={diff:+.3f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=col)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Mean Signature Expression (log1p)", fontsize=10.5, fontweight="bold")
    ax2.set_ylim(0, 1.78)
    ax2.set_title("B. Responder (CR) vs Non-Responder (PD) Signatures", fontsize=11, fontweight="bold", pad=10)
    ax2.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.8)

    plt.tight_layout()
    plt.savefig(FIG_DIR / "fig1_clinical_cohort.png", bbox_inches="tight")
    plt.close()


def make_fig2(bench: dict) -> None:
    items = bench["benchmarks"]
    baseline_cos = bench["mean_shift_baseline"]["clinical_reversal_cosine"]
    # Sort by clinical_reversal_cosine descending
    items_sorted = sorted(items, key=lambda x: x["clinical_reversal_cosine"], reverse=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=220)

    names = [f"{r['gene']} KO" for r in items_sorted]
    cos_vals = [r["clinical_reversal_cosine"] for r in items_sorted]
    colors = ["#e11d48" if r["expected"] == "Impair" else "#0d9488" for r in items_sorted]

    y = np.arange(len(names))
    ax1.barh(y, cos_vals, color=colors, edgecolor="#0f172a", linewidth=0.8, height=0.62)
    ax1.axvline(baseline_cos, color="#64748b", linestyle="--", linewidth=1.8, label=f"Mean-Shift Baseline ({baseline_cos:+.3f})")
    ax1.axvline(0.0, color="#0f172a", linewidth=1.0)
    for i, v in enumerate(cos_vals):
        offset = 0.006 if v >= 0 else -0.006
        ha = "left" if v >= 0 else "right"
        ax1.text(v + offset, i, f"{v:+.3f}", va="center", ha=ha, fontsize=9, fontweight="bold", color="#0f172a")
    ax1.set_yticks(y)
    ax1.set_yticklabels(names, fontsize=9.8, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(-0.25, 0.08)
    ax1.set_xlabel("Clinical Reversal Cosine Similarity (vs CR − PD)", fontsize=10, fontweight="bold")
    ax1.set_title("A. Positive Controls vs FOXO1 LoF Control (Clinical Alignment)", fontsize=10.5, fontweight="bold", pad=10)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.5)

    # Panel B: Stemness vs Exhaustion Delta
    stem_vals = [r["delta_stemness"] for r in items_sorted]
    exh_vals = [r["delta_exhaustion"] for r in items_sorted]
    ax2.barh(y - 0.17, stem_vals, height=0.32, color="#2563eb", edgecolor="#0f172a", linewidth=0.7, label="Δ Stemness / Memory")
    ax2.barh(y + 0.17, exh_vals, height=0.32, color="#f59e0b", edgecolor="#0f172a", linewidth=0.7, label="Δ Exhaustion / Dysfunction")
    ax2.axvline(0.0, color="#0f172a", linewidth=1.0)
    ax2.set_yticks(y)
    ax2.set_yticklabels(names, fontsize=9.8, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlabel("Predicted Signature Δ (Stage 2 ExpressionDecoder LFC)", fontsize=10, fontweight="bold")
    ax2.set_title("B. Predicted Stemness vs Exhaustion Shifts", fontsize=10.5, fontweight="bold", pad=10)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.5)

    plt.tight_layout()
    plt.savefig(FIG_DIR / "fig2_positive_control_benchmark.png", bbox_inches="tight")
    plt.close()


def make_fig3(bench: dict, screen: dict) -> None:
    # Combine all 23 perturbations
    all_pts = []
    for r in bench["benchmarks"]:
        grp = "Negative Control (FOXO1 KO)" if r["expected"] == "Impair" else "Lab Positive Control"
        all_pts.append({
            "label": f"{r['gene']} KO",
            "group": grp,
            "cos": r["clinical_reversal_cosine"],
            "ther": r["therapeutic_score"],
            "s1": r["stage1_net_reversal"],
        })
    for r in screen["screen_results"]:
        gmap = {
            "Single_KO": "Novel Single KO",
            "Dual_KO": "Combinatorial Dual KO",
            "Cytokine": "Cytokine (parse decoder)",
        }
        all_pts.append({
            "label": r["label"].replace(" stimulation", ""),
            "group": gmap[r["group"]],
            "cos": r["clinical_reversal_cosine"],
            "ther": r["therapeutic_score"],
            "s1": r["stage1_net_reversal"],
        })

    style = {
        "Lab Positive Control": ("#0d9488", "o", 115),
        "Negative Control (FOXO1 KO)": ("#e11d48", "X", 130),
        "Novel Single KO": ("#2563eb", "s", 105),
        "Combinatorial Dual KO": ("#7c3aed", "D", 115),
        "Cytokine (parse decoder)": ("#d97706", "^", 120),
    }

    fig, ax = plt.subplots(figsize=(10.5, 5.4), dpi=220)
    baseline_cos = bench["mean_shift_baseline"]["clinical_reversal_cosine"]
    ax.axvline(baseline_cos, color="#94a3b8", linestyle="--", linewidth=1.5, label=f"Mean-Shift Baseline ({baseline_cos:+.3f})")
    ax.axvline(0.0, color="#cbd5e1", linestyle="-", linewidth=1.0)
    ax.axhline(0.0, color="#cbd5e1", linestyle="-", linewidth=1.0)

    # Highlight Top-Right "Ideal Rescue Zone"
    ax.axvspan(-0.06, 0.13, ymin=0.66, ymax=0.98, color="#ecfdf5", alpha=0.55, zorder=0)
    ax.text(0.035, 0.23, "High-Priority Rescue Zone\n(Clinical Reversal ↑ & Stem−Exh ↑)", ha="center", va="top",
            fontsize=8.8, fontweight="bold", color="#047857")

    for grp, (col, mk, sz) in style.items():
        sub = [p for p in all_pts if p["group"] == grp]
        ax.scatter(
            [p["cos"] for p in sub],
            [p["ther"] for p in sub],
            c=col, marker=mk, s=sz, edgecolor="#0f172a", linewidth=0.9, label=grp, zorder=4
        )

    # Annotate key points cleanly
    key_labels = {
        "TET2 KO": (6, 6),
        "NR4A3 KO": (6, 6),
        "PTPN2 KO": (6, 5),
        "PDCD1 KO": (-58, 6),
        "TET2+EGR2 dKO": (-85, 6),
        "NR4A3+CBLB dKO": (6, -12),
        "ZC3H12A KO": (-70, -14),
        "PRDM1+NR4A3 dKO": (-102, 5),
        "FOXO1 KO": (-62, -13),
        "TGFB1": (-46, -14),
        "IL7": (6, -4),
        "IL15": (6, -4),
        "DNMT3A KO": (6, -12),
        "BATF KO": (6, 5),
    }
    for p in all_pts:
        if p["label"] in key_labels:
            dx, dy = key_labels[p["label"]]
            ax.annotate(
                p["label"], (p["cos"], p["ther"]),
                xytext=(dx, dy), textcoords="offset points",
                fontsize=8.5, fontweight="bold", color="#1e293b",
                arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.7) if abs(dx) > 20 else None
            )

    ax.set_xlabel("Clinical Reversal Cosine Similarity (Predicted LFC vs Clinical CR − PD)", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Therapeutic Score (Δ Stemness − Δ Exhaustion)", fontsize=10.5, fontweight="bold")
    ax.set_title("Reverse-Translational Virtual Perturbation Landscape (23 Interventions on Clinical PD CAR-T)", fontsize=11.5, fontweight="bold", pad=12)
    ax.set_xlim(-0.24, 0.13)
    ax.set_ylim(-0.76, 0.26)
    ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.5, ncol=2)

    plt.tight_layout()
    plt.savefig(FIG_DIR / "fig3_virtual_screen_landscape.png", bbox_inches="tight")
    plt.close()


def make_fig4(bench: dict, screen: dict) -> None:
    b_map = {r["gene"]: r for r in bench["benchmarks"]}
    s_map = {r["label"]: r for r in screen["screen_results"]}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=220)

    # Panel A: Dual-KO Exhaustion Buffering (PRDM1 vs PRDM1+NR4A3, EGR2 vs TET2+EGR2)
    pairs = [
        ("PRDM1 KO\n(Single)", b_map["PRDM1"]["delta_exhaustion"], "#f59e0b"),
        ("PRDM1+NR4A3\n(Dual KO)", s_map["PRDM1+NR4A3 dKO"]["delta_exhaustion"], "#0d9488"),
        ("EGR2 KO\n(Single)", b_map["EGR2"]["delta_exhaustion"], "#f59e0b"),
        ("TET2+EGR2\n(Dual KO)", s_map["TET2+EGR2 dKO"]["delta_exhaustion"], "#7c3aed"),
    ]
    x = np.arange(len(pairs))
    vals = [p[1] for p in pairs]
    cols = [p[2] for p in pairs]
    ax1.bar(x, vals, color=cols, edgecolor="#0f172a", linewidth=0.9, width=0.55)
    for i, v in enumerate(vals):
        ax1.text(i, v + 0.008, f"{v:+.4f}", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#0f172a")
    ax1.annotate("−98.6% Exh\n(Jung STM 2022)", xy=(1, 0.015), xytext=(0.55, 0.16),
                 ha="center", fontsize=8.8, fontweight="bold", color="#0f766e",
                 arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.4))
    ax1.annotate("−93.6% Exh\n(Novel Synergy)", xy=(3, 0.028), xytext=(2.55, 0.18),
                 ha="center", fontsize=8.8, fontweight="bold", color="#6d28d9",
                 arrowprops=dict(arrowstyle="->", color="#6d28d9", lw=1.4))
    ax1.set_xticks(x)
    ax1.set_xticklabels([p[0] for p in pairs], fontsize=9.5, fontweight="bold")
    ax1.set_ylabel("Predicted Exhaustion Signature Δ", fontsize=10, fontweight="bold")
    ax1.set_ylim(0, 0.28)
    ax1.set_title("A. Combinatorial Dual-KO Exhaustion Buffering", fontsize=10.8, fontweight="bold", pad=10)

    # Panel B: Decoder-Independent Stage 1 Clinical Concordance (Top 10)
    combined = [
        (f"{r['gene']} KO", r["stage1_net_reversal"], "#0d9488" if r["expected"] == "Rescue" else "#e11d48")
        for r in bench["benchmarks"]
    ] + [
        (r["label"].replace(" stimulation", " (Cyto)"), r["stage1_net_reversal"],
         "#2563eb" if r["group"] == "Single_KO" else ("#7c3aed" if r["group"] == "Dual_KO" else "#d97706"))
        for r in screen["screen_results"]
    ]
    top10 = sorted(combined, key=lambda t: t[1], reverse=True)[:10]
    y2 = np.arange(len(top10))
    ax2.barh(y2, [t[1] for t in top10], color=[t[2] for t in top10], edgecolor="#0f172a", linewidth=0.8, height=0.62)
    for i, t in enumerate(top10):
        ax2.text(t[1] + 1.0, i, f"{t[1]:+d}", va="center", ha="left", fontsize=9, fontweight="bold", color="#0f172a")
    ax2.set_yticks(y2)
    ax2.set_yticklabels([t[0] for t in top10], fontsize=9.2, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 56)
    ax2.set_xlabel("Stage 1 Net Clinical Concordance (#Concordant − #Discordant DEGs)", fontsize=9.5, fontweight="bold")
    ax2.set_title("B. Top 10 Candidates (Decoder-Independent Stage 1 Rank)", fontsize=10.8, fontweight="bold", pad=10)

    plt.tight_layout()
    plt.savefig(FIG_DIR / "fig4_dual_ko_buffering_and_stage1.png", bbox_inches="tight")
    plt.close()


def main() -> None:
    cohort, bench, screen = load_all()
    make_fig1(cohort)
    make_fig2(bench)
    make_fig3(bench, screen)
    make_fig4(bench, screen)
    print("[Saved] All 4 figures under figures/")


if __name__ == "__main__":
    main()
