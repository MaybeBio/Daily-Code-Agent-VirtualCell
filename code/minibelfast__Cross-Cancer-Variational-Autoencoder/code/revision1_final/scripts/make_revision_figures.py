"""Generate all new main and supplementary figures from verified final result tables."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final")
OUT = BASE / "final_figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.7,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
})
METHODS = ["Uncorrected", "Harmony", "BBKNN", "Scanorama", "scVI-default",
           "scANVI", "scPoli", "Seurat-RPCA", "CC-VAE"]
COLORS = {
    "Uncorrected": "#A9A9A9", "Harmony": "#4C78A8", "BBKNN": "#F58518",
    "Scanorama": "#54A24B", "scVI-default": "#E45756", "scANVI": "#9467BD",
    "scPoli": "#8C564B", "Seurat-RPCA": "#E377C2", "CC-VAE": "#17202A",
    "CC-VAE-NB": "#76B7B2", "VAE-uncond": "#EDC948", "Cond-both": "#59A14F",
}


def require(path):
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight", dpi=300)
    fig.savefig(OUT / f"{name}.png", bbox_inches="tight", dpi=400)
    fig.savefig(OUT / f"{name}.svg", bbox_inches="tight")
    plt.close(fig)
    print("wrote", name, flush=True)


def method_barh(ax, df, metric, title="", xlabel=None):
    df = df.set_index("method")
    methods = [m for m in METHODS if m in df.index]
    y = np.arange(len(methods))
    vals = [df.loc[m, metric] for m in methods]
    bars = ax.barh(y, vals, color=[COLORS.get(m, "#777777") for m in methods], height=0.72)
    for bar, m in zip(bars, methods):
        if m == "scANVI":
            bar.set_hatch("///")
            bar.set_edgecolor("#4B367C")
    ax.set_yticks(y, [m + ("*" if m == "scANVI" else "") for m in methods])
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel(xlabel or metric)
    ax.set_title(title, fontsize=9, fontweight="bold")
    ax.grid(axis="x", color="#DDDDDD", linewidth=0.4, linestyle="--")
    ax.set_axisbelow(True)


def real_figures():
    data = {c: pd.read_csv(require(BASE / f"real50k/{c}/metrics.csv")) for c in ["validation", "discovery"]}
    fig, axes = plt.subplots(2, 3, figsize=(11, 8))
    metrics = [("ARI", "Adjusted Rand index"), ("iLISI", "Within-stratum iLISI"),
               ("Overall_score", "Overall score (0.6 bio + 0.4 batch)")]
    for row, cohort in enumerate(["validation", "discovery"]):
        for col, (metric, label) in enumerate(metrics):
            method_barh(axes[row, col], data[cohort], metric,
                        f"{'abcd'[row * 2 + col] if False else ''}{cohort}: {label}", label)
            axes[row, col].text(-0.22, 1.04, chr(97 + row * 3 + col), transform=axes[row, col].transAxes,
                                fontsize=12, fontweight="bold")
    fig.tight_layout()
    save(fig, "Figure3_real_benchmark")

    fig, axes = plt.subplots(4, 2, figsize=(11, 15))
    metrics = ["ARI", "NMI", "ASW_label", "cLISI", "GraphConn", "iLISI", "kBET", "ASW_batch"]
    for ax, metric in zip(axes.ravel(), metrics):
        for cohort, offset in [("validation", -0.18), ("discovery", 0.18)]:
            df = data[cohort].set_index("method")
            methods = [m for m in METHODS if m in df.index]
            y = np.arange(len(methods)) + offset
            vals = [df.loc[m, metric] for m in methods]
            ax.barh(y, vals, height=0.34, alpha=0.95 if cohort == "validation" else 0.55,
                    color=[COLORS.get(m, "#777777") for m in methods], label=cohort)
        ax.set_yticks(np.arange(len(methods)), methods)
        ax.invert_yaxis(); ax.set_xlim(0, 1); ax.set_xlabel(metric)
        ax.grid(axis="x", linestyle="--", linewidth=0.4, color="#DDDDDD")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False)
    fig.tight_layout(rect=[0, 0.03, 1, 1])
    save(fig, "FigureS10_real_metrics_full")


def ablation_figure():
    df = pd.read_csv(require(BASE / "simulations/ablation_metrics.csv"))
    order = ["Uncorrected", "Harmony", "BBKNN", "Scanorama", "scVI-default",
             "CC-VAE", "CC-VAE-NB", "VAE-uncond", "Cond-both"]
    metrics = ["ARI", "NMI", "ASW_label", "iLISI", "kBET", "F1"]
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    rng = np.random.default_rng(0)
    for ax, metric in zip(axes.ravel(), metrics):
        values = [df.loc[df["Method"] == m, metric].dropna().values for m in order]
        bp = ax.boxplot(values, patch_artist=True, widths=0.62, showfliers=False,
                        medianprops={"color": "#222222", "linewidth": 1.0})
        for patch, m in zip(bp["boxes"], order):
            patch.set_facecolor(COLORS.get(m, "#777777")); patch.set_alpha(0.65)
        for i, vals in enumerate(values, 1):
            x = i + rng.uniform(-0.12, 0.12, len(vals))
            ax.scatter(x, vals, s=7, color="#333333", alpha=0.55, zorder=3)
        ax.set_xticks(range(1, len(order) + 1), order, rotation=35, ha="right")
        ax.set_ylabel(metric)
        ax.grid(axis="y", linestyle="--", linewidth=0.4, color="#DDDDDD")
    fig.tight_layout()
    save(fig, "FigureS7_simulation_ablation")


def confounded_figure():
    df = pd.read_csv(require(BASE / "simulations/confounded_metrics.csv"))
    order = ["Uncorrected", "Harmony", "BBKNN", "Scanorama", "scVI-default",
             "CC-VAE", "CC-VAE-NB", "VAE-uncond", "Cond-both"]
    designs = ["confounded", "tech-dominant", "biology-dominant"]
    metrics = ["ARI", "iLISI", "ASW_organ_raw"]
    fig, axes = plt.subplots(3, 3, figsize=(14, 11))
    for r, design in enumerate(designs):
        for c, metric in enumerate(metrics):
            ax = axes[r, c]
            sub = df[df["Design"] == design]
            means = [sub.loc[sub["Method"] == m, metric].mean() for m in order]
            sds = [sub.loc[sub["Method"] == m, metric].std() for m in order]
            ax.bar(range(len(order)), means, yerr=sds, capsize=2,
                   color=[COLORS.get(m, "#777777") for m in order], alpha=0.8)
            ax.set_xticks(range(len(order)), order, rotation=35, ha="right")
            ax.set_ylabel(metric)
            ax.set_title(design, fontsize=9, fontweight="bold")
            ax.grid(axis="y", linestyle="--", linewidth=0.4, color="#DDDDDD")
    fig.tight_layout()
    save(fig, "FigureS8_confounding_stress_tests")


def stability_figure():
    sim = pd.read_csv(require(BASE / "simulations/latentdim_simulation.csv"))
    real = pd.read_csv(require(BASE / "stability/latentdim_real.csv"))
    seed = pd.read_csv(require(BASE / "stability/retrained_seed_stability.csv"))
    old = pd.read_csv(BASE.parent / "revision1/stability/stability_metrics.csv")
    old = old[old["embedding"] == "CC-VAE"]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.5))
    for df, label, ax in [(sim, "Simulation", axes[0, 0]), (real, "Real 30k", axes[0, 1])]:
        for metric in ["ARI"]:
            g = df.groupby("n_latent")[metric].agg(["mean", "std"])
            ax.errorbar(g.index, g["mean"], yerr=g["std"], marker="o", capsize=3)
        ax.set_xlabel("Latent dimensions"); ax.set_ylabel("ARI"); ax.set_title(label)
    g = real.groupby("n_latent")["iLISI"].agg(["mean", "std"])
    axes[0, 2].errorbar(g.index, g["mean"], yerr=g["std"], marker="o", capsize=3, color="#4C78A8")
    axes[0, 2].set_xlabel("Latent dimensions"); axes[0, 2].set_ylabel("iLISI"); axes[0, 2].set_title("Real 30k")
    sweep = old[old["analysis"] == "resolution_sweep"]
    axes[1, 0].plot(sweep["res"], sweep["NMI"], "o-", color="#4C78A8")
    axes[1, 0].set_xlabel("Leiden resolution"); axes[1, 0].set_ylabel("NMI vs curated labels")
    axes[1, 0].set_title("Fixed published embedding")
    ks = old[old["analysis"] == "k_sensitivity"]
    axes[1, 1].plot(ks["k"], ks["NMI"], "o-", color="#54A24B")
    axes[1, 1].set_xlabel("k in kNN graph"); axes[1, 1].set_ylabel("NMI vs curated labels")
    axes[1, 1].set_title("Neighborhood sensitivity")
    axes[1, 2].bar(range(len(seed)), seed["ARI_between_retrained_models"], color="#F58518")
    axes[1, 2].set_xticks(range(len(seed)), [f"{a} vs {b}" for a, b in zip(seed.seed_left, seed.seed_right)])
    axes[1, 2].set_ylim(0, 1); axes[1, 2].set_ylabel("ARI between retrained models")
    axes[1, 2].set_xlabel("Random seeds")
    fig.tight_layout()
    save(fig, "FigureS9_latent_and_cluster_stability")


def scalability_figure():
    df = pd.read_csv(require(BASE / "scalability/scalability_metrics.csv"))
    df = df[df["seconds"].notna()]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for method, sub in df.groupby("method"):
        sub = sub.sort_values("n")
        axes[0].plot(sub["n"], sub["seconds"], "o-", label=method,
                     color=COLORS.get(method, "#777777"))
        axes[1].plot(sub["n"], sub["peak_gb_including_input"], "o-", label=method,
                     color=COLORS.get(method, "#777777"))
    axes[0].set_ylabel("Wall time (s)"); axes[1].set_ylabel("Peak RSS including input (GB)")
    for ax in axes:
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("Cells")
        ax.grid(linestyle="--", linewidth=0.4, color="#DDDDDD")
    axes[0].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    save(fig, "FigureS11_scalability")


def spatial_figures():
    df = pd.read_csv(require(BASE / "spatial/spatial_metrics.csv"))
    fig = plt.figure(figsize=(11, 11))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 2.2], hspace=0.35)
    metrics = [("Overall_bio", "Biological conservation"),
               ("iLISI", "Within-stratum slide mixing"),
               ("cross_slide_balanced_accuracy", "Cross-slide transfer"),
               ("spatial_coherence", "Spatial domain coherence")]
    for i, (metric, title) in enumerate(metrics):
        ax = fig.add_subplot(gs[i // 2, i % 2])
        method_barh(ax, df, metric, title, metric)
        ax.text(-0.2, 1.08, chr(97 + i), transform=ax.transAxes, fontsize=12, fontweight="bold")
    ax = fig.add_subplot(gs[2, :])
    img = plt.imread(require(BASE / "spatial/figures/spatial_domains_CC-VAE.png"))
    ax.imshow(img); ax.axis("off"); ax.set_title("CC-VAE Leiden domains across eight slides", fontsize=10)
    ax.text(-0.02, 1.02, "e", transform=ax.transAxes, fontsize=12, fontweight="bold")
    save(fig, "Figure7_spatial_integration")

    fig, axes = plt.subplots(2, 4, figsize=(14, 8))
    metrics = ["ARI", "NMI", "ASW_label", "cLISI", "iLISI", "kBET", "ASW_batch", "Overall_score"]
    for ax, metric in zip(axes.ravel(), metrics):
        method_barh(ax, df, metric, metric, metric)
    fig.tight_layout()
    save(fig, "FigureS12_spatial_metrics_full")

    moran = pd.read_csv(require(BASE / "spatial/spatial_program_morans_i.csv"))
    heat = moran.pivot(index="slide", columns="program", values="Morans_I")
    q = moran.pivot(index="slide", columns="program", values="BH_q")
    annot = heat.round(2).astype(str)
    for slide in heat.index:
        for program in heat.columns:
            if q.loc[slide, program] < 0.05:
                annot.loc[slide, program] += "*"
    fig = plt.figure(figsize=(14, 14))
    gs = fig.add_gridspec(5, 4, height_ratios=[1.2, 1, 1, 1, 1], hspace=0.45)
    ax = fig.add_subplot(gs[0, :])
    sns.heatmap(heat, cmap="viridis", center=0, annot=annot, fmt="", ax=ax,
                cbar_kws={"label": "Moran's I"}, linewidths=0.4)
    ax.set_title("Spatial autocorrelation of expression programs (* BH q < 0.05)")
    adata = ad.read_h5ad(BASE / "spatial/spatial_adata.h5ad")
    coords = np.asarray(adata.obsm["spatial_raw"])
    programs = ["SPP1_TAM", "C1QC_TAM", "CAF_Remodeling", "T_Cell_Exhaustion"]
    slides = ["INT21", "NCBI642", "NCBI600", "TENX53"]
    for r, program in enumerate(programs, 1):
        for c, slide in enumerate(slides):
            ax = fig.add_subplot(gs[r, c])
            mask = (adata.obs["slide"].values == slide)
            values = adata.obs[program].values
            vmin, vmax = np.percentile(values, [2, 98])
            im = ax.scatter(coords[mask, 0], coords[mask, 1], c=values[mask], s=5,
                            cmap="viridis", vmin=vmin, vmax=vmax, rasterized=True)
            ax.set_title(f"{slide}: {program}", fontsize=8)
            ax.invert_yaxis(); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    save(fig, "FigureS13_spatial_programs")


def main():
    real_figures()
    ablation_figure()
    confounded_figure()
    stability_figure()
    scalability_figure()
    spatial_figures()


if __name__ == "__main__":
    main()
