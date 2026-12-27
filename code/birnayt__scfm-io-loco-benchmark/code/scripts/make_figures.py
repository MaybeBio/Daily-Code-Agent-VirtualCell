#!/usr/bin/env python3
"""Generate publication-grade 300 DPI PNG + PDF figures for scfm-io-loco-benchmark."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.labelsize": 10,
    "axes.titlesize": 11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "figure.dpi": 300,
})

MODEL_LABELS = {
    "cxcl13_single_gene": "CXCL13 (1 gene)",
    "classical_pb_pca": "Classical PB HVG+PCA",
    "classical_pca": "Classical Cell PCA",
    "scgpt_human": "scGPT (whole-human)",
    "scgpt_cancer": "scGPT (pan-cancer)",
    "geneformer_v2_cancer": "Geneformer V2-104M-CL",
    "transcriptformer": "TranscriptFormer (Sapiens)*",
}

MODEL_ORDER = [
    "cxcl13_single_gene",
    "classical_pb_pca",
    "scgpt_human",
    "scgpt_cancer",
    "geneformer_v2_cancer",
    "transcriptformer",
]

PALETTE = {
    "cxcl13_single_gene": "#D62728",
    "classical_pb_pca": "#7F7F7F",
    "classical_pca": "#999999",
    "scgpt_human": "#1F77B4",
    "scgpt_cancer": "#17BECF",
    "geneformer_v2_cancer": "#2CA02C",
    "transcriptformer": "#9467BD",
}


def save_fig(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"[FIG] saved {stem}.png and {stem}.pdf", flush=True)


def fig1_loco_leaderboard(df: pd.DataFrame, out_dir: Path) -> None:
    """Main LOCO leaderboard: AllCells probes + Endpoint stratification."""
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.5), gridspec_kw={"width_ratios": [1.25, 1.0]})

    # Panel A: DL9 AllCells across probes
    ax = axes[0]
    sub = df[(df["pool"] == "DL9") & (df["compartment"] == "all")]
    cx_val = float(sub[sub["model"] == "cxcl13_single_gene"]["wN_auroc"].iloc[0])

    avail_models = [m for m in MODEL_ORDER if m in set(sub["model"]) and m != "cxcl13_single_gene"]
    probes = ["ZeroShot_Proto", "LP_Mean_L2", "ABMIL_Gated", "Anchor_Convex"]
    probe_labels = ["Zero-Shot Proto", "L2 Linear Probe", "Gated ABMIL", "Anchor (+CXCL13)"]
    probe_colors = ["#A6CEE3", "#1F78B4", "#6A3D9A", "#33A02C"]

    y_pos = np.arange(len(avail_models))
    h = 0.19
    ax.axvline(cx_val, color="#D62728", linestyle="--", linewidth=1.6, zorder=1, label=f"CXCL13 single-gene ({cx_val:.3f})")
    ax.axvline(0.5, color="#CCCCCC", linestyle=":", linewidth=1.0, zorder=0)

    for pi, (pr, plab, pcol) in enumerate(zip(probes, probe_labels, probe_colors)):
        vals, lo_err, hi_err = [], [], []
        for m in avail_models:
            if m == "classical_pb_pca" and pr == "LP_Mean_L2":
                r = sub[(sub["model"] == m)]
            else:
                r = sub[(sub["model"] == m) & (sub["probe"] == pr)]
            if r.empty:
                vals.append(np.nan); lo_err.append(0.0); hi_err.append(0.0)
            else:
                v = float(r["wN_auroc"].iloc[0])
                vals.append(v)
                lo_err.append(max(0.0, v - float(r["wN_lo"].iloc[0])))
                hi_err.append(max(0.0, float(r["wN_hi"].iloc[0]) - v))
        offset = (pi - 1.5) * h
        ok = np.isfinite(vals)
        if np.any(ok):
            ax.barh(
                y_pos[ok] + offset, np.array(vals)[ok], height=h * 0.9,
                color=pcol, alpha=0.88, label=plab, zorder=3,
            )
            ax.errorbar(
                np.array(vals)[ok], y_pos[ok] + offset,
                xerr=[np.array(lo_err)[ok], np.array(hi_err)[ok]],
                fmt="none", ecolor="#333333", elinewidth=0.9, capsize=2, zorder=4,
            )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([MODEL_LABELS.get(m, m) for m in avail_models])
    ax.invert_yaxis()
    ax.set_xlim(0.35, 0.90)
    ax.set_xlabel("Sample-Size-Weighted Donor LOCO AUROC (w=n, k=9, n=177; *k=8, n=145)")
    ax.set_title("A. Primary Donor-Level LOCO (AllCells)", fontweight="bold", loc="left", pad=38)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.12), ncol=3, fontsize=7.6, frameon=True, framealpha=0.95)

    # Panel B: Endpoint stratification (RECIST4 vs Path5_Mandard12 vs DL10_SmartSeq2)
    ax2 = axes[1]
    pools_b = ["DL9", "RECIST4", "Path5_Mandard12", "DL10_SmartSeq2"]
    pool_labels = []
    for p, nice in [
        ("DL9", "Primary k=9"),
        ("RECIST4", "RECIST k=4"),
        ("Path5_Mandard12", "Pathologic k=5"),
        ("DL10_SmartSeq2", "k=10 +SS2"),
    ]:
        n_d = int(df[(df["pool"] == p) & (df["compartment"] == "all") & (df["model"] == "cxcl13_single_gene")]["n_donors"].iloc[0])
        pool_labels.append(f"{nice}\n(n={n_d})")

    x_pos = np.arange(len(pools_b))
    models_b = [m for m in MODEL_ORDER if m in set(df["model"])]
    width = 0.78 / max(len(models_b), 1)
    for mi, m in enumerate(models_b):
        vals = []
        for p in pools_b:
            if m in ("cxcl13_single_gene", "classical_pb_pca"):
                r = df[(df["pool"] == p) & (df["compartment"] == "all") & (df["model"] == m)]
            else:
                r = df[(df["pool"] == p) & (df["compartment"] == "all") & (df["model"] == m) & (df["probe"] == "LP_Mean_L2")]
            vals.append(float(r["wN_auroc"].iloc[0]) if not r.empty else np.nan)
        off = (mi - (len(models_b) - 1) / 2.0) * width
        ax2.bar(x_pos + off, vals, width=width * 0.92, color=PALETTE.get(m, "#555555"), label=MODEL_LABELS.get(m, m), alpha=0.9)

    ax2.axhline(0.5, color="#CCCCCC", linestyle=":", linewidth=1.0)
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(pool_labels)
    ax2.set_ylim(0.32, 0.92)
    ax2.set_ylabel("Donor LOCO AUROC (w=n, LP_Mean_L2)")
    ax2.set_title("B. Endpoint and Platform Stratification", fontweight="bold", loc="left", pad=12)
    ax2.legend(loc="upper right", ncol=2, fontsize=7.4, frameon=True, framealpha=0.94)

    fig.tight_layout()
    save_fig(fig, out_dir, "fig1_loco_leaderboard")


def fig2_leakage_ablation(leak_df: pd.DataFrame, cx_dl9: float, out_dir: Path) -> None:
    """4-regime evaluation leakage ablation on identical scFM embeddings."""
    fig, ax = plt.subplots(figsize=(10.8, 5.3))
    regimes = [
        ("regime_A_cell_random_donor_wN", "Regime A1:\nCell-Random 80/20\n(Donor-Agg Leaked)"),
        ("regime_A_cell_random_cell_wN", "Regime A2:\nCell-Random 80/20\n(Cell-Level)"),
        ("regime_C_pooled_mixed_global_auroc", "Regime C:\nPooled Mixed-Cohort\n5-Fold Donor CV"),
        ("regime_B_intra_donor_cv_wN", "Regime B:\nIntra-Cohort\n5-Fold Donor CV"),
        ("regime_D_strict_loco_wN", "Regime D:\nStrict Inductive\nDonor LOCO (Truth)"),
    ]
    xs = np.arange(len(regimes))
    ax.axhline(cx_dl9, color="#D62728", linestyle="--", linewidth=1.7, label=f"CXCL13 single-gene LOCO ({cx_dl9:.3f})")
    ax.axhline(0.5, color="#CCCCCC", linestyle=":", linewidth=1.0)

    y_nudges = {
        "scgpt_human": 0.008,
        "scgpt_cancer": -0.004,
        "classical_pca": -0.004,
    }
    for _, row in leak_df.iterrows():
        m = row["model"]
        ys = [row.get(col, np.nan) for col, _ in regimes]
        ax.plot(
            xs, ys, marker="o", linewidth=2.2, markersize=7,
            color=PALETTE.get(m, "#333333"), label=MODEL_LABELS.get(m, m),
        )
        if np.isfinite(ys[0]) and np.isfinite(ys[-1]):
            infl = ys[0] - ys[-1]
            ax.annotate(
                f"{ys[-1]:.3f} (A1 inflation +{infl:.2f})",
                xy=(xs[-1], ys[-1]), xytext=(xs[-1] + 0.09, ys[-1] + y_nudges.get(m, 0.0)),
                fontsize=8.0, color=PALETTE.get(m, "#333333"), va="center", fontweight="medium",
            )

    ax.set_xticks(xs)
    ax.set_xticklabels([lab for _, lab in regimes])
    ax.set_xlim(-0.25, len(regimes) + 0.35)
    ax.set_ylim(0.42, 1.03)
    ax.set_ylabel("AUROC on Identical scFM Embeddings (DL9 Cohorts)")
    ax.set_title("Evaluation Leakage Ablation: Artificial AUROC Inflation vs Strict Inductive Donor LOCO", fontweight="bold")
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, ncol=2)
    fig.tight_layout()
    save_fig(fig, out_dir, "fig2_leakage_ablation")


def fig3_compartment_and_controls(df: pd.DataFrame, ctrl_df: pd.DataFrame, out_dir: Path) -> None:
    """Compartment breakdown (AllCells, ImmuneOnly, T/NK, Myeloid) + Matched control specificity."""
    fig, axes = plt.subplots(1, 2, figsize=(13.4, 5.2), gridspec_kw={"width_ratios": [1.3, 1.0]})

    ax = axes[0]
    comps = ["all", "imm", "tnk", "myel"]
    comp_labels = ["AllCells", "ImmuneOnly", "T/NK", "Myeloid"]
    sub = df[df["pool"] == "DL9"]
    models = [m for m in MODEL_ORDER if m in set(sub["model"])]
    x = np.arange(len(comps))
    w = 0.78 / max(len(models), 1)
    for mi, m in enumerate(models):
        vals = []
        for c in comps:
            if m in ("cxcl13_single_gene", "classical_pb_pca"):
                r = sub[(sub["model"] == m) & (sub["compartment"] == c)]
            else:
                r = sub[(sub["model"] == m) & (sub["compartment"] == c) & (sub["probe"] == "LP_Mean_L2")]
            vals.append(float(r["wN_auroc"].iloc[0]) if not r.empty else np.nan)
        off = (mi - (len(models) - 1) / 2.0) * w
        ax.bar(x + off, vals, width=w * 0.92, color=PALETTE.get(m, "#555555"), label=MODEL_LABELS.get(m, m), alpha=0.9)
    ax.axhline(0.5, color="#CCCCCC", linestyle=":", linewidth=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(comp_labels)
    ax.set_ylim(0.35, 0.88)
    ax.set_ylabel("Donor LOCO AUROC (w=n, k=9; *k=8)")
    ax.set_title("A. Compartment Stratification (DL9)", fontweight="bold", loc="left", pad=36)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=3, fontsize=7.5, frameon=True, framealpha=0.95)

    ax2 = axes[1]
    if not ctrl_df.empty:
        csub = ctrl_df[ctrl_df["compartment"] == "all"]
        ctrls = sorted(csub["control_cohort"].unique().tolist())
        cmodels = [m for m in MODEL_ORDER if m in set(csub["model"])]
        x2 = np.arange(len(ctrls))
        w2 = 0.78 / max(len(cmodels) + 1, 1)
        cx_vals = [float(csub[csub["control_cohort"] == c]["cxcl13_auroc"].iloc[0]) for c in ctrls]
        ax2.bar(x2 - (len(cmodels) / 2.0) * w2, cx_vals, width=w2 * 0.9, color=PALETTE["cxcl13_single_gene"], label="CXCL13 (1 gene)")
        for mi, m in enumerate(cmodels):
            vals = []
            for ci, c in enumerate(ctrls):
                r = csub[(csub["control_cohort"] == c) & (csub["model"] == m)]
                v = float(r["model_auroc"].iloc[0]) if not r.empty else np.nan
                vals.append(v)
                if not np.isfinite(v):
                    off_na = (mi + 1 - len(cmodels) / 2.0) * w2
                    ax2.text(x2[ci] + off_na, 0.04, "N/A", ha="center", va="bottom", fontsize=6.5, color="#666666", rotation=90)
            off = (mi + 1 - len(cmodels) / 2.0) * w2
            ax2.bar(x2 + off, vals, width=w2 * 0.9, color=PALETTE.get(m, "#555555"), label=MODEL_LABELS.get(m, m))
        ax2.axhline(0.5, color="#CCCCCC", linestyle=":", linewidth=1.0)
        ax2.set_xticks(x2)
        ax2.set_xticklabels(ctrls, rotation=12, ha="right")
        ax2.set_ylim(0.0, 1.02)
        ax2.set_ylabel("AUROC on Matched Non-IO / Seq Controls")
        ax2.set_title("B. Matched Control Specificity (Trained on DL9 IO)", fontweight="bold", loc="left", pad=12)
        ax2.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.95)

    fig.tight_layout()
    save_fig(fig, out_dir, "fig3_compartment_and_controls")


def fig4_efficiency_and_heatmap(df: pd.DataFrame, full_json: list, eff_df: pd.DataFrame, out_dir: Path) -> None:
    """Efficiency Pareto (Params/GPU-hr vs LOCO AUROC) + Per-cohort heatmap."""
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.3), gridspec_kw={"width_ratios": [1.0, 1.25]})

    # Panel A: Parameters (log) vs DL9 AllCells LOCO AUROC
    ax = axes[0]
    sub = df[(df["pool"] == "DL9") & (df["compartment"] == "all")]
    cx_val = float(sub[sub["model"] == "cxcl13_single_gene"]["wN_auroc"].iloc[0])
    pb_val = float(sub[sub["model"] == "classical_pb_pca"]["wN_auroc"].iloc[0])
    ax.scatter([1e-6], [cx_val], s=210, marker="*", color=PALETTE["cxcl13_single_gene"], zorder=5)
    ax.annotate(
        f"CXCL13 (1 gene, 0 GPU-h)\nAUROC = {cx_val:.3f}",
        xy=(1e-6, cx_val), xytext=(4e-6, cx_val + 0.024),
        fontsize=8.5, fontweight="bold", color="#D62728",
    )
    ax.scatter([1e-4], [pb_val], s=110, marker="s", color="#555555", zorder=5, edgecolors="#222222", linewidth=0.7)
    ax.annotate(
        f"Classical PB HVG+PCA\n(0M, 0 GPU-h, {pb_val:.3f})",
        xy=(1e-4, pb_val), xytext=(4e-4, pb_val + 0.018),
        fontsize=7.8, color="#333333",
    )

    label_offsets = {
        "classical_pca": (3e-4, 0.488),
        "scgpt_human": (0.06, 0.665),
        "scgpt_cancer": (0.05, 0.478),
        "geneformer_v2_cancer": (4.5, 0.635),
        "transcriptformer": (12.0, 0.488),
    }
    for _, er in eff_df.iterrows():
        m = er["model"]
        r = sub[(sub["model"] == m) & (sub["probe"] == "LP_Mean_L2")]
        if r.empty:
            continue
        auc = float(r["wN_auroc"].iloc[0])
        pm = float(er["params_M"]) if pd.notna(er["params_M"]) and float(er["params_M"]) > 0 else 1e-4
        gh = float(er["gpu_hours"]) if pd.notna(er["gpu_hours"]) else 0.0
        ax.scatter([pm], [auc], s=115, color=PALETTE.get(m, "#333333"), zorder=4, edgecolors="#222222", linewidth=0.8)
        tx, ty = label_offsets.get(m, (pm * 0.5, auc - 0.04))
        ax.annotate(
            f"{MODEL_LABELS.get(m, m)}\n({pm:.0f}M, {gh:.2f}h, {auc:.3f})",
            xy=(pm, auc), xytext=(tx, ty), fontsize=7.6, color="#222222",
            arrowprops={"arrowstyle": "->", "color": "#666666", "lw": 0.8},
        )
    ax.axhline(cx_val, color="#D62728", linestyle="--", linewidth=1.2, alpha=0.7)
    ax.axhline(0.5, color="#CCCCCC", linestyle=":", linewidth=1.0)
    ax.set_xscale("log")
    ax.set_xlim(4e-7, 3000)
    ax.set_ylim(0.45, 0.78)
    ax.set_xlabel("Model Parameters (Millions, Log Scale; 1e-6 = Single Gene)")
    ax.set_ylabel("Donor LOCO AUROC (DL9 AllCells, w=n)")
    ax.set_title("A. Compute and Parameter Scaling vs LOCO AUROC", fontweight="bold", loc="left")

    # Panel B: Per-Cohort Heatmap (DL10)
    ax2 = axes[1]
    cohs = [
        "GSE169246_IO", "GSE266919_IO", "GSE123813_BCC", "GSE235863",
        "GSE232240", "GSE236581", "GSE286827", "GSE246613", "GSE314906_IO", "GSE120575_Pre",
    ]
    heat_models = []
    mat_rows = []
    for m in MODEL_ORDER:
        target_probe = "SingleGene_LogCP10k" if m == "cxcl13_single_gene" else ("Inductive_HVG2000_PCA64_L2" if m == "classical_pb_pca" else "LP_Mean_L2")
        rec = [r for r in full_json if r["pool"] == "DL10_SmartSeq2" and r["compartment"] == "all" and r["model"] == m and r["probe"] == target_probe]
        if not rec:
            continue
        pc = rec[0]["per_cohort"]
        row_vals = [pc[c]["auroc"] if c in pc else np.nan for c in cohs]
        heat_models.append(MODEL_LABELS.get(m, m))
        mat_rows.append(row_vals)
    if mat_rows:
        M = np.array(mat_rows, dtype=float)
        cmap = plt.get_cmap("RdBu_r").copy()
        cmap.set_bad(color="#E8ECEF")
        im = ax2.imshow(M, cmap=cmap, vmin=0.25, vmax=0.95, aspect="auto")
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if np.isfinite(M[i, j]):
                    ax2.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=7.5, color="black" if 0.38 < M[i, j] < 0.82 else "white")
                else:
                    ax2.text(j, i, "N/A", ha="center", va="center", fontsize=7.2, color="#666666", style="italic")
        ax2.set_xticks(np.arange(len(cohs)))
        ax2.set_xticklabels([c.replace("_IO", "") for c in cohs], rotation=35, ha="right", fontsize=8)
        ax2.set_yticks(np.arange(len(heat_models)))
        ax2.set_yticklabels(heat_models, fontsize=8.5)
        cbar = fig.colorbar(im, ax=ax2, fraction=0.04, pad=0.03)
        cbar.set_label("Per-Cohort Donor AUROC")
        ax2.set_title("B. Per-Cohort Inductive LOCO AUROC Matrix (AllCells)", fontweight="bold", loc="left")

    fig.tight_layout()
    save_fig(fig, out_dir, "fig4_efficiency_and_heatmap")


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=root / "data")
    ap.add_argument("--out-dir", type=Path, default=root / "figures")
    args = ap.parse_args()

    df = pd.read_csv(args.data_dir / "study5_loco_leaderboard.csv")
    with open(args.data_dir / "study5_loco_full.json", encoding="utf-8") as f:
        full_json = json.load(f)
    leak_df = pd.read_csv(args.data_dir / "study5_leakage_ablation.csv")
    ctrl_df = pd.read_csv(args.data_dir / "study5_matched_controls.csv")
    eff_df = pd.read_csv(args.data_dir / "study5_efficiency.csv")

    cx_dl9 = float(df[(df["pool"] == "DL9") & (df["compartment"] == "all") & (df["model"] == "cxcl13_single_gene")]["wN_auroc"].iloc[0])

    fig1_loco_leaderboard(df, args.out_dir)
    fig2_leakage_ablation(leak_df, cx_dl9, args.out_dir)
    fig3_compartment_and_controls(df, ctrl_df, args.out_dir)
    fig4_efficiency_and_heatmap(df, full_json, eff_df, args.out_dir)
    print("[ALL FIGURES GENERATED]", flush=True)


if __name__ == "__main__":
    main()
