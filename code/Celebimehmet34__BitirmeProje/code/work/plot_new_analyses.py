"""Generate publication-quality PDF figures for Statistical Significance (Friedman-Nemenyi CD)
and Representation Space Similarity (Centered Linear CKA), and print exact metrics for the report.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work"
FIG_DIR = WORK / "figures"
ASSETS_DIR = ROOT / "makale" / "assets"
FIG_DIR.mkdir(parents=True, exist_ok=True)
ASSETS_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(WORK))
import rep_similarity as rs
import stat_significance as ss

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

SHORT_NAMES = {
    "Raw Counts": "Raw",
    "Log1p + SVD (50D)": "Log1p+SVD",
    "HVG + PCA (50D)": "HVG+PCA",
    "Autoencoder (64D)": "Autoenc.",
    "scVI (30D)": "scVI",
    "scGPT": "scGPT",
    "Geneformer V2 104M": "GF-V2",
    "Geneformer V1 10M": "GF-V1",
    "scFoundation": "scFound.",
    "CellPLM": "CellPLM",
    "GenePT": "GenePT",
    "scBERT (mean detected)": "scBERT",
    "scBERT (best pooling)": "scBERT",
}

KIND_COLORS = {
    "foundation": "#d95f02",  # vivid orange
    "baseline": "#1f78b4",    # steel blue
    "harmony": "#6a3d9a",     # purple
}


def draw_cd_panel(ax, res: dict, panel_title: str):
    models = res["models"]
    k = res["k_models"]
    cd = res["nemenyi"]["cd"]
    cliques = res["nemenyi"]["cliques"]
    fr = res["friedman"]

    ax.set_xlim(-2.9, k + 3.9)
    n_left = (k + 1) // 2
    n_right = k - n_left
    max_side = max(n_left, n_right)
    y_axis = 0.0
    clique_gap = 0.24
    y_clique_top = -0.34
    y_label_top = y_clique_top - max(1, len(cliques)) * clique_gap - 0.34
    y_min = y_label_top - max_side * 0.42 - 0.15
    ax.set_ylim(y_min, 1.24)
    ax.axis("off")

    # Title with Friedman statistics
    p_str = f"{fr['p_value']:.4f}" if fr["p_value"] >= 0.0001 else "<0.0001"
    ax.text(
        (1 + k) / 2, 1.08,
        f"{panel_title}  (N={res['n_datasets']}, Friedman $\\chi^2$={fr['chi2']:.2f}, $p$={p_str} {fr['stars']})",
        ha="center", va="center", fontsize=10, fontweight="bold", color="#111827",
    )

    # Top CD bar
    y_cd = 0.46
    cd_end = min(k, 1.0 + cd)
    ax.plot([1.0, cd_end], [y_cd, y_cd], color="#1d4ed8", lw=2.0)
    ax.plot([1.0, 1.0], [y_cd - 0.07, y_cd + 0.07], color="#1d4ed8", lw=1.8)
    ax.plot([cd_end, cd_end], [y_cd - 0.07, y_cd + 0.07], color="#1d4ed8", lw=1.8)
    ax.text(
        (1.0 + cd_end) / 2, y_cd + 0.10,
        f"CD = {cd:.2f} ($\\alpha$=0.05)",
        ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#1d4ed8",
    )
    ax.text(k, y_cd + 0.07, "Better rank $\\leftarrow$", ha="right", va="bottom", fontsize=8, color="#4b5563")

    # Main rank axis (1 = best on left, k = worst on right)
    ax.plot([1.0, float(k)], [y_axis, y_axis], color="#111827", lw=1.4)
    for r in range(1, k + 1):
        ax.plot([r, r], [y_axis, y_axis + 0.10], color="#111827", lw=1.1)
        ax.text(r, y_axis + 0.14, str(r), ha="center", va="bottom", fontsize=8.5, color="#374151")

    # Left half callouts
    left_models = models[:n_left]
    for i, m in enumerate(left_models):
        rx = m["mean_rank"]
        ly = y_label_top - i * 0.42
        col = KIND_COLORS.get(m["kind"], "#374151")
        elbow_x = 0.65
        ax.plot([rx, rx, elbow_x], [y_axis, ly, ly], color="#9ca3af", lw=0.95, zorder=1)
        ax.scatter([rx], [y_axis], s=32, color=col, edgecolor="white", linewidth=0.7, zorder=4)
        ax.scatter([elbow_x - 0.08], [ly], s=22, color=col, zorder=4)
        ax.text(
            elbow_x - 0.18, ly,
            f"{m['name']} ({rx:.2f})",
            ha="right", va="center", fontsize=8.4,
            fontweight="bold" if i == 0 else "normal", color="#111827",
        )

    # Right half callouts (reversed so stems don't cross)
    right_models = list(reversed(models[n_left:]))
    for i, m in enumerate(right_models):
        rx = m["mean_rank"]
        ly = y_label_top - i * 0.42
        col = KIND_COLORS.get(m["kind"], "#374151")
        elbow_x = k + 0.35
        ax.plot([rx, rx, elbow_x], [y_axis, ly, ly], color="#9ca3af", lw=0.95, zorder=1)
        ax.scatter([rx], [y_axis], s=32, color=col, edgecolor="white", linewidth=0.7, zorder=4)
        ax.scatter([elbow_x + 0.08], [ly], s=22, color=col, zorder=4)
        ax.text(
            elbow_x + 0.18, ly,
            f"({rx:.2f}) {m['name']}",
            ha="left", va="center", fontsize=8.4, color="#111827",
        )

    # Clique bars
    for ci, (a, b) in enumerate(cliques):
        x1 = models[a]["mean_rank"] - 0.05
        x2 = models[b]["mean_rank"] + 0.05
        yc = y_clique_top - ci * clique_gap
        ax.plot([x1, x2], [yc, yc], color="#111827", lw=3.0, solid_capstyle="round", zorder=5)


def plot_friedman_cd():
    r_f1 = ss.compute_friedman_nemenyi("6xall", "macro_f1", "best", 0.05, use_cache=True)
    r_auc = ss.compute_friedman_nemenyi("6xall", "roc_auc", "best", 0.05, use_cache=True)
    r_scib = ss.compute_friedman_nemenyi("6xall", "overall_scib", "best", 0.05, use_cache=True)

    fig, axes = plt.subplots(3, 1, figsize=(10.2, 10.2), dpi=300)
    draw_cd_panel(axes[0], r_f1, "(a) Best Macro-F1 across All 6 Datasets (12 Models)")
    draw_cd_panel(axes[1], r_auc, "(b) Best Macro OvR ROC-AUC across All 6 Datasets (12 Models)")
    draw_cd_panel(axes[2], r_scib, "(c) Label-Free scIB Overall across 5 Multi-Batch Datasets (13 Models)")

    # Legend at bottom
    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=KIND_COLORS["foundation"], markersize=7, label="Foundation Model"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=KIND_COLORS["baseline"], markersize=7, label="Baseline / Neural"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=KIND_COLORS["harmony"], markersize=7, label="Harmony Batch-Corrected"),
        plt.Line2D([0], [0], color="#111827", lw=3.0, label="Statistically indistinguishable group (|Δ rank| < CD)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.005))
    fig.tight_layout(rect=[0, 0.05, 1, 1], h_pad=0.7)

    out_pdf = FIG_DIR / "friedman_cd_summary.pdf"
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    shutil.copy2(out_pdf, ASSETS_DIR / out_pdf.name)
    print(f"Saved: {out_pdf} and {ASSETS_DIR / out_pdf.name}")


def plot_cka_core3():
    datasets = [("kang", "(a) Kang PBMC (8 donors)"), ("lung", "(b) Human Lung (12 donors)"), ("pancreas", "(c) Human Pancreas (9 tech.)")]
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.7), dpi=300)

    im = None
    for ax, (key, title) in zip(axes, datasets):
        res = rs.compute_builtin_similarity(key, use_cache=True)
        order = res["cka"]["cluster_order"]
        raw_mat = np.asarray(res["cka"]["matrix"], dtype=float)
        mat = raw_mat[np.ix_(order, order)]
        labels = [SHORT_NAMES.get(res["methods"][i]["name"], res["methods"][i]["name"]) for i in order]
        kinds = [res["methods"][i]["kind"] for i in order]

        im = ax.imshow(mat, vmin=0.0, vmax=1.0, cmap="YlGnBu", aspect="equal")
        n = len(labels)
        ax.set_xticks(range(n))
        ax.set_yticks(range(n))
        ax.set_xticklabels(labels, rotation=48, ha="right", fontsize=7.6)
        ax.set_yticklabels(labels, fontsize=7.6)
        ax.set_title(title, fontsize=10, fontweight="bold", pad=8)

        # Color tick labels by model family (orange = FM, blue = baseline/generative)
        for tick, kind in zip(ax.get_xticklabels(), kinds):
            tick.set_color("#b45309" if kind == "foundation" else "#1d4ed8")
            if kind == "foundation":
                tick.set_fontweight("bold")
        for tick, kind in zip(ax.get_yticklabels(), kinds):
            tick.set_color("#b45309" if kind == "foundation" else "#1d4ed8")
            if kind == "foundation":
                tick.set_fontweight("bold")

        # Annotate cell values compactly (2 decimals)
        for i in range(n):
            for j in range(n):
                val = mat[i, j]
                txt = "1.0" if i == j else f"{val:.2f}".lstrip("0") if val < 1 else "1.0"
                ax.text(
                    j, i, txt, ha="center", va="center", fontsize=6.2,
                    color="white" if val >= 0.58 else "#111827",
                )

    fig.subplots_adjust(left=0.06, right=0.92, bottom=0.22, top=0.88, wspace=0.34)
    cbar_ax = fig.add_axes([0.935, 0.22, 0.015, 0.66])
    cbar = fig.colorbar(im, cax=cbar_ax)
    cbar.set_label("Centered Linear CKA", fontsize=9)
    fig.text(
        0.49, 0.02,
        "Axis label colours: bold orange = Foundation Models; blue = Classical / Neural Baselines (hierarchically clustered order).",
        ha="center", va="bottom", fontsize=8.3, color="#374151",
    )

    out_pdf = FIG_DIR / "cka_similarity_core3.pdf"
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    shutil.copy2(out_pdf, ASSETS_DIR / out_pdf.name)
    print(f"Saved: {out_pdf} and {ASSETS_DIR / out_pdf.name}")


def print_report_summary():
    print("\n================ EXACT METRICS FOR LATEX ================")
    for scope in ("6xall", "6x6", "3xall"):
        print(f"\n--- Friedman [{scope}] ---")
        for m in ("macro_f1", "roc_auc", "overall_scib"):
            r = ss.compute_friedman_nemenyi(scope, m, "best", 0.05, use_cache=True)
            fr, nem = r["friedman"], r["nemenyi"]
            print(f"  {m:12s} | N={r['n_datasets']} k={r['k_models']} | chi2={fr['chi2']:.2f} p={fr['p_value']:.4f} ({fr['stars']}) | FF={fr['iman_davenport_f']} pFF={fr['iman_davenport_p']:.4f} | CD={nem['cd']:.2f} | cliques={nem['cliques']}")
            print("    ranks:", ", ".join(f"{x['name']}={x['mean_rank']:.2f}" for x in r["models"]))

    print("\n--- McNemar (Holm-Bonferroni) ---")
    for ds in ss.ALL_6_KEYS:
        for clf in ("LogReg", "MLP"):
            try:
                r = ss.mcnemar_from_builtin(ds, clf, "holm", use_cache=True)
            except ValueError:
                continue
            s = r["summary"]
            m0, m1 = r["methods"][0], r["methods"][1]
            tp = next(p for p in r["pairs"] if {p["method_a"], p["method_b"]} == {m0, m1})
            print(f"  {ds:12s} {clf:6s} | sig(0.05)={s['n_sig_05']:2d}/{s['n_pairs']:2d} | sig(0.001)={s['n_sig_001']:2d} | #1={m0} ({s['best_macro_f1']}) vs #2={m1}: b={tp['b']} c={tp['c']} p_adj={tp['p_adj']:.4g} ({tp['stars']})")

    print("\n--- CKA & k-NN Similarity (Core 3) ---")
    for ds in ("kang", "lung", "pancreas"):
        r = rs.compute_builtin_similarity(ds, use_cache=True)
        print(f"  {ds:8s} | group_means={r['group_means']}")
        print("    top similar:", [(p["method_a"], p["method_b"], p["cka"], p["knn_jaccard"]) for p in r["most_similar"][:3]])
        print("    top comp   :", [(p["method_a"], p["method_b"], p["cka"], p["knn_jaccard"]) for p in r["top_complementary"][:3]])
        for syn in r["fusion_synergy"]:
            print(f"    fusion: {syn['fusion_name']} | mean_cka={syn['mean_pair_cka']} min_cka={syn['min_pair_cka']} | best_single={syn['best_single_f1']} fused={syn['fused_f1']} delta={syn['delta_f1']}")


if __name__ == "__main__":
    plot_friedman_cd()
    plot_cka_core3()
    print_report_summary()
