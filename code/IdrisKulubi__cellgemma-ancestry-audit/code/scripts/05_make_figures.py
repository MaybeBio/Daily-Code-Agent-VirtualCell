"""Generate publication-quality figures for F001, F002, and F004 into docs/figures/.

Reads directly from the saved CSV/JSON tables in results/:
  - results/baseline_audit/{rank_overlap.csv, pathway_skew.csv} -> docs/figures/fig1_baseline_divergence.png
  - results/arms/prior_only_summary.json                        -> docs/figures/fig2_prior_only_bars.png
  - results/tables/arm_summary.csv + results/arms/dong_western_probe.csv
                                                                -> docs/figures/fig3_five_arm_rescue.png

Usage:
    python scripts/05_make_figures.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "docs" / "figures"

# Clean publication styling
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    }
)

PALETTE = {
    "A0": "#9AA5B1",
    "A": "#D95F02",
    "B0": "#66A61E",
    "B": "#E7298A",
    "C": "#1B9E77",
    "Western": "#386CB0",
    "myeloid": "#C0392B",
    "lymphoid": "#2C6EAA",
}


def make_fig1() -> Path:
    """Figure 1 (F001): Top-1,000 Source: Jaccard drift + preregistered Hallmark pathway skew."""
    ov = pd.read_csv(ROOT / "results" / "baseline_audit" / "rank_overlap.csv")
    pw = pd.read_csv(ROOT / "results" / "baseline_audit" / "pathway_skew.csv")
    ov = ov.sort_values("donor_jaccard_mean", ascending=True).reset_index(drop=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.05, 1.15]})

    # Panel A: Donor & consensus Top-1,000 Jaccard
    y = np.arange(len(ov))
    myeloid_innate = {"DC", "gdT", "CD14_Mono", "CD16_Mono"}
    colors = [PALETTE["myeloid"] if ct in myeloid_innate else PALETTE["lymphoid"] for ct in ov["cell_type"]]

    xerr = np.vstack(
        [
            ov["donor_jaccard_mean"] - ov["donor_jaccard_ci_low"],
            ov["donor_jaccard_ci_high"] - ov["donor_jaccard_mean"],
        ]
    )
    ax1.barh(y, ov["donor_jaccard_mean"], color=colors, alpha=0.82, height=0.62, label="Donor-level mean (95% CI)")
    ax1.errorbar(
        ov["donor_jaccard_mean"], y, xerr=xerr, fmt="none", ecolor="#222222", elinewidth=1.4, capsize=3
    )
    ax1.scatter(
        ov["consensus_jaccard"], y, color="#111111", marker="D", s=38, zorder=5, label="Cohort consensus"
    )
    for yi, row in ov.iterrows():
        ax1.text(
            row["consensus_jaccard"] + 0.015,
            yi,
            f"{row['donor_jaccard_mean']:.2f} / {row['consensus_jaccard']:.2f}",
            va="center",
            fontsize=8.5,
            color="#222222",
        )
    ax1.set_yticks(y)
    ax1.set_yticklabels(ov["cell_type"])
    ax1.set_xlim(0.0, 0.95)
    ax1.set_xlabel("Top-1,000 Source: Jaccard Similarity (Burkina Faso vs. OneK1K)")
    ax1.set_title("A. Baseline Source: Truncation Drift by Lineage", pad=22)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.00), ncol=2, frameon=False, fontsize=8.5)

    # Panel B: Preregistered MSigDB Hallmark pathway skew heatmap
    pre_order = [
        ("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "TNF-α via NF-κB"),
        ("HALLMARK_INTERFERON_GAMMA_RESPONSE", "IFN-γ Response"),
        ("HALLMARK_INTERFERON_ALPHA_RESPONSE", "IFN-α Response"),
        ("HALLMARK_OXIDATIVE_PHOSPHORYLATION", "Oxidative\nPhosphorylation"),
    ]
    ct_order = ov["cell_type"].tolist()[::-1]  # align top-to-bottom visually
    ct_order = ["CD14_Mono", "CD16_Mono", "DC", "B", "NK", "gdT", "CD8_T", "CD4_T"]
    sub = pw[pw["preregistered"] == True].pivot(
        index="cell_type", columns="pathway", values="diff_african_minus_western"
    )
    mat = sub.loc[ct_order, [p for p, _ in pre_order]].to_numpy()

    vmax = 0.55
    im = ax2.imshow(mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax2.set_xticks(range(len(pre_order)))
    ax2.set_xticklabels([lbl for _, lbl in pre_order], fontsize=9)
    ax2.set_yticks(range(len(ct_order)))
    ax2.set_yticklabels(ct_order)
    ax2.set_title("B. Preregistered Hallmark Skew (African − Western)")
    ax2.spines["top"].set_visible(True)
    ax2.spines["right"].set_visible(True)

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            txt_color = "white" if abs(val) > 0.28 else "#111111"
            ax2.text(j, i, f"{val:+.3f}", ha="center", va="center", fontsize=8.5, fontweight="bold", color=txt_color)

    cbar = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cbar.set_label("Δ Mean log1p-CP10K Activity", fontsize=9)

    fig.suptitle(
        "F001: Platform-Matched 10x Chromium 3' Baseline Audit (126 African vs. 981 Western Donors, 1.26M PBMCs)",
        fontsize=12.5,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    out = FIG_DIR / "fig1_baseline_divergence.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def make_fig2() -> Path:
    """Figure 2 (F002): Prior-only bars (A0 Western dong prior vs B0 fold-isolated African prior)."""
    s = json.loads((ROOT / "results" / "arms" / "prior_only_summary.json").read_text(encoding="utf-8"))
    by_ct = pd.DataFrame.from_dict(s["by_cell_type"], orient="index").reset_index().rename(columns={"index": "cell_type"})
    by_ct = by_ct.sort_values("B0_minus_A0", ascending=True).reset_index(drop=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 4.8), gridspec_kw={"width_ratios": [1.3, 1.0]})

    # Panel A: Per-cell-type B0 - A0 Pearson delta with 95% CI
    y = np.arange(len(by_ct))
    resolved = ~((by_ct["ci_low"] <= 0) & (by_ct["ci_high"] >= 0))
    colors = [PALETTE["C"] if r else "#9AA5B1" for r in resolved]
    xerr = np.vstack([by_ct["B0_minus_A0"] - by_ct["ci_low"], by_ct["ci_high"] - by_ct["B0_minus_A0"]])

    ax1.axvline(0.0, color="#333333", linestyle="--", linewidth=1.0)
    ax1.barh(y, by_ct["B0_minus_A0"], color=colors, alpha=0.88, height=0.62)
    ax1.errorbar(by_ct["B0_minus_A0"], y, xerr=xerr, fmt="none", ecolor="#111111", elinewidth=1.4, capsize=3)
    for yi, row in by_ct.iterrows():
        tag = "*" if (row["ci_low"] > 0 or row["ci_high"] < 0) else ""
        ax1.text(max(row["ci_high"], row["B0_minus_A0"]) + 0.008, yi, f"{row['B0_minus_A0']:+.3f}{tag}", va="center", fontsize=8.5)
    ax1.set_yticks(y)
    ax1.set_yticklabels([f"{ct} (n={n})" for ct, n in zip(by_ct["cell_type"], by_ct["n_runs"])])
    ax1.set_xlim(-0.10, 0.30)
    ax1.set_xlabel("Paired Gain in Pearson Δ (B0 African Prior − A0 Western Prior)")
    ax1.set_title("A. Prior Recalibration Gain by Cell Type (95% Bootstrap CI)")
    ax1.grid(axis="x", linestyle="--", alpha=0.35)

    # Panel B: Overall 302-run A0 vs B0 comparison on Pearson Δ and Precision@50
    ov = s["overall"]
    metrics_list = [("pearson_delta", "Pearson Δ"), ("precision_at_50", "Top-50 DEG\nPrecision@50")]
    x = np.arange(len(metrics_list))
    w = 0.34
    a0_vals = [ov[m]["A0"]["estimate"] for m, _ in metrics_list]
    b0_vals = [ov[m]["B0"]["estimate"] for m, _ in metrics_list]
    a0_err = np.vstack(
        [[ov[m]["A0"]["estimate"] - ov[m]["A0"]["ci_low"] for m, _ in metrics_list],
         [ov[m]["A0"]["ci_high"] - ov[m]["A0"]["estimate"] for m, _ in metrics_list]]
    )
    b0_err = np.vstack(
        [[ov[m]["B0"]["estimate"] - ov[m]["B0"]["ci_low"] for m, _ in metrics_list],
         [ov[m]["B0"]["ci_high"] - ov[m]["B0"]["estimate"] for m, _ in metrics_list]]
    )

    ax2.axhline(0.0, color="#333333", linewidth=0.9)
    ax2.bar(x - w / 2, a0_vals, width=w, color=PALETTE["A0"], label="A0: Western dong prior", yerr=a0_err, capsize=4)
    ax2.bar(x + w / 2, b0_vals, width=w, color=PALETTE["B0"], label="B0: African prior (fold-isolated)", yerr=b0_err, capsize=4)
    for xi, (a0v, b0v) in enumerate(zip(a0_vals, b0_vals)):
        a0_top = max(a0v + a0_err[1, xi], 0.0)
        b0_top = b0v + b0_err[1, xi]
        ax2.text(xi - w / 2, a0_top + 0.012, f"{a0v:+.3f}", ha="center", fontsize=8.5)
        ax2.text(xi + w / 2, b0_top + 0.012, f"{b0v:+.3f}", ha="center", fontsize=8.5, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels([lbl for _, lbl in metrics_list])
    ax2.set_ylim(-0.05, 0.27)
    ax2.set_ylabel("Score Across All 302 Runs")
    ax2.set_title("B. Overall Prior-Only Bars (p < 0.0001)")
    ax2.grid(axis="y", linestyle="--", alpha=0.35)
    ax2.legend(loc="upper left", frameon=True, fontsize=8.5)

    fig.suptitle(
        "F002: Zero-GPU Prior-Only Bars (A0 vs. B0) Across 302 Burkina Faso Runs (Donor-Grouped 5-Fold CV)",
        fontsize=12.5,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    out = FIG_DIR / "fig2_prior_only_bars.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def make_fig3() -> Path:
    """Figure 3 (F004): Five-arm rescue (NSR, Precision@50, Rank Stability) + Western Dong probe."""
    arm_df = pd.read_csv(ROOT / "results" / "tables" / "arm_summary.csv")
    dong_df = pd.read_csv(ROOT / "results" / "arms" / "dong_western_probe.csv")
    dong_a = dong_df[dong_df["arm"] == "A"].iloc[0]

    def get_row(arm: str, metric: str):
        r = arm_df[(arm_df["arm"] == arm) & (arm_df["metric"] == metric)].iloc[0]
        return float(r["estimate"]), float(r["ci_low"]), float(r["ci_high"])

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8))

    # Panel A: Normalised Signal Recovery (NSR)
    arms_a = ["A0", "A", "B0", "B", "C"]
    vals, lows, highs = zip(*(get_row(a, "normalised_signal_recovery") for a in arms_a))
    labels = ["A0\n(West\nprior)", "A\n(Stage 1 +\nWest)", "B0\n(Afri\nprior)", "B\n(Stage 1 +\nAfri prior)", "C\n(AfriDecoder\nretrained)", "Dong\n(Western\nprobe)"]
    vals_all = list(vals) + [float(dong_a["nsr"])]
    err_lo = [v - lo for v, lo in zip(vals, lows)] + [0.0]
    err_hi = [hi - v for v, hi in zip(vals, highs)] + [0.0]
    cols = [PALETTE[a] for a in arms_a] + [PALETTE["Western"]]
    x = np.arange(len(labels))

    axes[0].axhline(0.0, color="#222222", linewidth=1.0, linestyle="--")
    axes[0].bar(x, vals_all, color=cols, alpha=0.88, width=0.62)
    axes[0].errorbar(x[:5], vals, yerr=[err_lo[:5], err_hi[:5]], fmt="none", ecolor="#111111", capsize=3, elinewidth=1.3)
    for xi, v in enumerate(vals_all):
        if v < -0.5:
            y_pos = lows[xi] - 0.30
        else:
            y_pos = v + 0.14
        axes[0].text(xi, y_pos, f"{v:+.2f}", ha="center", va="center", fontsize=8.5, fontweight="bold")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, fontsize=8)
    axes[0].set_ylim(-4.8, 0.9)
    axes[0].set_ylabel("Normalised Signal Recovery (NSR)")
    axes[0].set_title("A. Magnitude Calibration Rescue (NSR)\nC − B = +2.44 (Holm p < 0.0001)")
    axes[0].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Top-50 DEG Precision@50
    vals_p, lows_p, highs_p = zip(*(get_row(a, "precision_at_50") for a in arms_a))
    vals_p_all = list(vals_p) + [float(dong_a["precision_at_50"])]
    err_p_lo = [v - lo for v, lo in zip(vals_p, lows_p)]
    err_p_hi = [hi - v for v, hi in zip(vals_p, highs_p)]

    axes[1].bar(x, vals_p_all, color=cols, alpha=0.88, width=0.62)
    axes[1].errorbar(x[:5], vals_p, yerr=[err_p_lo, err_p_hi], fmt="none", ecolor="#111111", capsize=3, elinewidth=1.3)
    for xi, v in enumerate(vals_p_all):
        axes[1].text(xi, v + (err_p_hi[xi] if xi < 5 else 0.0) + 0.02, f"{v:.3f}", ha="center", fontsize=8.5, fontweight="bold")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels, fontsize=8)
    axes[1].set_ylim(0.0, 0.72)
    axes[1].set_ylabel("Top-50 DEG Precision@50")
    axes[1].set_title("B. Top-50 DEG Recovery\nC − B = +0.145 (Holm p < 0.0001)")
    axes[1].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel C: 5-Seed Rank Stability (Stage 1 arms only + Western Dong)
    arms_s = ["A", "B", "C"]
    vals_s, lows_s, highs_s = zip(*(get_row(a, "rank_stability") for a in arms_s))
    labels_s = ["A\n(Stage 1 +\nWest)", "B\n(Stage 1 +\nAfri prior)", "C\n(AfriDecoder\nretrained)", "Dong\n(Western\nprobe)"]
    vals_s_all = list(vals_s) + [float(dong_a["rank_stability"])]
    err_s_lo = [v - lo for v, lo in zip(vals_s, lows_s)]
    err_s_hi = [hi - v for v, hi in zip(vals_s, highs_s)]
    cols_s = [PALETTE[a] for a in arms_s] + [PALETTE["Western"]]
    xs = np.arange(len(labels_s))

    axes[2].bar(xs, vals_s_all, color=cols_s, alpha=0.88, width=0.55)
    axes[2].errorbar(xs[:3], vals_s, yerr=[err_s_lo, err_s_hi], fmt="none", ecolor="#111111", capsize=3, elinewidth=1.3)
    for xi, v in enumerate(vals_s_all):
        axes[2].text(xi, v + (err_s_hi[xi] if xi < 3 else 0.0) + 0.025, f"{v:.3f}", ha="center", fontsize=8.5, fontweight="bold")
    axes[2].set_xticks(xs)
    axes[2].set_xticklabels(labels_s, fontsize=8.5)
    axes[2].set_ylim(0.0, 0.96)
    axes[2].set_ylabel("5-Seed Top-50 Rank Stability (Jaccard)")
    axes[2].set_title("C. Stochastic Sampling Stability\n4.5× Jump in Arm C (0.169 → 0.766)")
    axes[2].grid(axis="y", linestyle="--", alpha=0.35)

    fig.suptitle(
        "F004: Five-Arm Audit (n = 14 Paired African Runs: 5-Fold CD14_Mono + 3-Fold CD4_T) & Western Dong Probe",
        fontsize=12.5,
        fontweight="bold",
        y=1.03,
    )
    fig.tight_layout()
    out = FIG_DIR / "fig3_five_arm_rescue.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def main() -> int:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for fn in (make_fig1, make_fig2, make_fig3):
        p = fn()
        print(f"Wrote {p.relative_to(ROOT)} ({p.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
