"""Generate compact publication figures from the released fold-level table."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

REPORTS = Path(__file__).resolve().parents[1] / "reports"
df = pd.read_csv(REPORTS / "fold_metrics.csv")
order = df.groupby("Model")["Accuracy"].mean().sort_values(ascending=False).index
colors = {"PCA": "#888888", "scVI": "#64a6c7", "scGPT": "#3976A8",
          "Geneformer": "#c87564", "UCE": "#73a879"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

with PdfPages(REPORTS / "benchmark_figures.pdf") as pdf:
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.5))
    for ax, metric in zip(axes.flat, ["Accuracy", "Balanced_accuracy", "Macro_F1", "Weighted_F1"]):
        for i, model in enumerate(order):
            part = df[df.Model == model]
            vals = part[metric].to_numpy() * 100
            ax.barh(i, vals.mean(), xerr=vals.std(ddof=1), color=colors[part.Method.iloc[0]],
                    capsize=2, alpha=.85)
            ax.scatter(vals, np.full(3, i), s=14, c="black", zorder=3)
        ax.set_yticks(range(len(order)), order, fontsize=9)
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.set_xlabel("Score (%)")
        ax.set_title(metric.replace("_", " "))
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(11, 6.5))
    wide = df.pivot(index="Model", columns="Test_donor", values="Macro_F1").loc[order] * 100
    y = np.arange(len(order))
    for j, (donor, color) in enumerate(zip(wide.columns, ["#3976A8", "#70A875", "#CA7564"])):
        ax.barh(y + (j - 1) * .24, wide[donor], height=.22, color=color, label=f"Donor {donor}")
    ax.set_yticks(y, order)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Macro F1 (%)")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(.5, -0.11), ncol=3)
    fig.tight_layout()
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)

    hosted = df[df.Method.isin(["scGPT", "Geneformer", "UCE"])]
    runtime = hosted.pivot_table(index="Method", columns="Configuration", values="Runtime_seconds")
    fig, ax = plt.subplots(figsize=(9, 5.8))
    runtime.plot.bar(ax=ax, color=["#3976A8", "#CA7564"], width=.55)
    ax.set_ylabel("Mean runtime per fold (seconds)")
    ax.set_xlabel("")
    ax.tick_params(axis="x", rotation=0)
    ax.legend(frameon=False, title="Configuration")
    for container in ax.containers:
        ax.bar_label(container, fmt="%.1f", padding=3)
    ax.set_ylim(0, 340)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)
