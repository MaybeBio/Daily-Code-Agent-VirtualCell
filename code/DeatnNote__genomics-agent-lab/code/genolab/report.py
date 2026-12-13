"""Figures -> results/label_efficiency.png, results/reconstruction.png"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
INK, MUTED = "#1c1c1a", "#62625c"
COL = {"masked_model_embedding": "#2f6fdb", "pca_50": "#1f8a4c", "raw_genes": "#b7791f", "random_encoder": "#c2412d"}
LAB = {"masked_model_embedding": "Masked-gene model embedding", "pca_50": "PCA (50)", "raw_genes": "Raw genes",
       "random_encoder": "Untrained encoder"}


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED)


def main():
    d = json.loads((RES / "model_study.json").read_text())
    fig, ax = plt.subplots(figsize=(6, 4))
    for k, v in d["label_efficiency"].items():
        fr = sorted(v, key=float)
        ax.errorbar([float(f) * 100 for f in fr], [v[f]["macro_f1_mean"] for f in fr], yerr=[v[f]["macro_f1_sd"] for f in fr],
                    marker="o", ms=4, capsize=3, color=COL[k], label=LAB[k])
    ax.set_xscale("log"); ax.set_xticks([1, 5, 20, 100], ["1%", "5%", "20%", "100%"])
    ax.set_xlabel("Training cells with labels"); ax.set_ylabel("Cell-type macro-F1 (held-out cells)")
    ax.set_title("Linear probe on each representation, PBMC3k (10 label draws)", loc="left", fontsize=10, color=INK)
    ax.legend(frameon=False, fontsize=8.5, loc="lower right"); style(ax)
    fig.tight_layout(); fig.savefig(RES / "label_efficiency.png", dpi=150); plt.close(fig)

    r = d["reconstruction_3_splits"]
    names = ["gene_mean", "knn_15", "pca_50", "masked_model"]
    lab = {"gene_mean": "Gene mean", "knn_15": "15 nearest cells", "pca_50": "PCA (50)", "masked_model": "Masked-gene model"}
    fig, ax = plt.subplots(figsize=(6, 2.8))
    vals = [r[n]["mse_masked"]["mean"] for n in names]
    ax.barh([lab[n] for n in names], vals, xerr=[r[n]["mse_masked"]["sd"] for n in names],
            color=[MUTED, MUTED, "#1f8a4c", "#2f6fdb"])
    for i, v in enumerate(vals):
        ax.text(v + 0.0012, i, f"{v:.4f}", va="center", fontsize=8.5, color=INK)
    ax.set_xlim(0, max(vals) * 1.2); ax.set_xlabel("Error on hidden genes (MSE, held-out cells, 3 splits)")
    ax.set_title("Predicting 30% hidden genes", loc="left", fontsize=10, color=INK); style(ax)
    fig.tight_layout(); fig.savefig(RES / "reconstruction.png", dpi=150); plt.close(fig)
    print("figures written")


if __name__ == "__main__":
    main()
