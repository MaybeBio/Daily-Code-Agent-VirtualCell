"""Generate Fig 5: Replicate Consensus Validation (n=5, mean +/- SD + Welch t-test) for cart-vs-cellgemma."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import ttest_ind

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


def main() -> None:
    d = json.loads(Path("results/replicate_validation_n5.json").read_text())
    s = d["summary"]
    order = ["TET2", "PTPN2", "FOXO1"]
    labels = ["TET2 KO\n(Positive)", "PTPN2 KO\n(Novel Hit)", "FOXO1 KO\n(LoF Control)"]
    colors = ["#0d9488", "#2563eb", "#e11d48"]

    # Compute Welch p-values for Stemness and Therapeutic Score
    tet_stem = [r["delta_stemness"] for r in s["TET2"]["runs"]]
    fox_stem = [r["delta_stemness"] for r in s["FOXO1"]["runs"]]
    _, p_stem = ttest_ind(tet_stem, fox_stem, equal_var=False)

    tet_ther = [r["therapeutic_score"] for r in s["TET2"]["runs"]]
    fox_ther = [r["therapeutic_score"] for r in s["FOXO1"]["runs"]]
    _, p_ther = ttest_ind(tet_ther, fox_ther, equal_var=False)

    # Save enriched p-values back into JSON
    d["stat_tests"]["TET2_vs_FOXO1"]["p_stem_welch"] = round(float(p_stem), 5)
    d["stat_tests"]["TET2_vs_FOXO1"]["p_ther_welch"] = round(float(p_ther), 5)
    Path("results/replicate_validation_n5.json").write_text(
        json.dumps(d, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"[cart-vs-cellgemma] TET2 vs FOXO1: p_stem={p_stem:.5f}, p_ther={p_ther:.5f}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), dpi=220)
    x = np.arange(len(order))
    rng = np.random.default_rng(42)

    # Panel A: Stemness Delta (n=5)
    means = [s[g]["stem_mean"] for g in order]
    sds = [s[g]["stem_sd"] for g in order]
    ax1.bar(x, means, yerr=sds, capsize=6, color=colors, alpha=0.82, edgecolor="#0f172a", linewidth=1.0, width=0.52,
            error_kw=dict(ecolor="#0f172a", lw=1.4))
    for i, g in enumerate(order):
        pts = [r["delta_stemness"] for r in s[g]["runs"]]
        jitter = rng.uniform(-0.11, 0.11, size=len(pts))
        ax1.scatter(np.full(len(pts), i) + jitter, pts, color="#ffffff", edgecolor="#0f172a", s=46, linewidth=1.2, zorder=5)
    # Significance bracket TET2 vs FOXO1
    y_br = 0.185
    ax1.plot([0, 0, 2, 2], [y_br - 0.008, y_br, y_br, y_br - 0.008], color="#0f172a", lw=1.3)
    ax1.text(1.0, y_br + 0.005, f"Welch p = {p_stem:.3f} (*)", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color="#0f766e")
    ax1.axhline(0.0, color="#64748b", lw=1.0)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=9.8, fontweight="bold")
    ax1.set_ylim(-0.03, 0.22)
    ax1.set_ylabel("Predicted Δ Stemness / Memory (n=5)", fontsize=10, fontweight="bold")
    ax1.set_title("A. Replicate Stemness Reproducibility (temp=0.7)", fontsize=10.8, fontweight="bold", pad=10)

    # Panel B: Therapeutic Score (n=5)
    t_means = [s[g]["ther_mean"] for g in order]
    t_sds = [s[g]["ther_sd"] for g in order]
    ax2.bar(x, t_means, yerr=t_sds, capsize=6, color=colors, alpha=0.82, edgecolor="#0f172a", linewidth=1.0, width=0.52,
            error_kw=dict(ecolor="#0f172a", lw=1.4))
    for i, g in enumerate(order):
        pts = [r["therapeutic_score"] for r in s[g]["runs"]]
        jitter = rng.uniform(-0.11, 0.11, size=len(pts))
        ax2.scatter(np.full(len(pts), i) + jitter, pts, color="#ffffff", edgecolor="#0f172a", s=46, linewidth=1.2, zorder=5)
    y_br2 = 0.165
    ax2.plot([0, 0, 2, 2], [y_br2 - 0.008, y_br2, y_br2, y_br2 - 0.008], color="#0f172a", lw=1.3)
    ax2.text(1.0, y_br2 + 0.006, f"Welch p = {p_ther:.3f} (*)", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color="#0f766e")
    ax2.axhline(0.0, color="#64748b", lw=1.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=9.8, fontweight="bold")
    ax2.set_ylim(-0.18, 0.21)
    ax2.set_ylabel("Therapeutic Score (Δ Stem − Δ Exh, n=5)", fontsize=10, fontweight="bold")
    ax2.set_title("B. Therapeutic Score Variance (PTPN2 High Variance vs TET2)", fontsize=10.5, fontweight="bold", pad=10)

    plt.tight_layout()
    plt.savefig("figures/fig5_replicate_validation.png", bbox_inches="tight")
    plt.close()
    print("[Saved] figures/fig5_replicate_validation.png")


if __name__ == "__main__":
    main()
