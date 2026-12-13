from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

OUT = Path("results/05_Final_Benchmark")
OUT.mkdir(exist_ok=True)

pca = pd.read_csv(
    "results/01_PCA_Baseline/01_PCA_fold_metrics.csv"
)

scvi = pd.read_csv(
    "results/02_scVI_Benchmark/02_scVI_fold_metrics.csv"
)

foundation = pd.read_csv(
    "results/04_Foundation_Benchmark/04_Fold_metrics.csv"
)

for df in [pca, scvi]:
    df["Configuration"] = "50D"
    df["Dimensions"] = 50

df = pd.concat(
    [pca, scvi, foundation],
    ignore_index=True
)

assert len(df) == 24

df["Method"] = df["Method"].replace({
    "scgpt": "scGPT",
    "geneformer": "Geneformer",
    "uce": "UCE"
})

df["Model"] = (
    df["Method"] + " (" +
    df["Dimensions"].astype(str) + "D)"
)

metrics = [
    "Accuracy",
    "Balanced_accuracy",
    "Macro_F1",
    "Weighted_F1"
]

summary = df.groupby("Model")[
    metrics + ["Runtime_seconds"]
].agg(["mean", "std"])

summary.to_csv(OUT / "05_Benchmark_summary.csv")

df.to_csv(
    OUT / "05_All_fold_metrics.csv",
    index=False
)

order = (
    df.groupby("Model")["Accuracy"]
    .mean()
    .sort_values(ascending=False)
    .index.tolist()
)

colors = {
    "PCA": "#808080",
    "scVI": "#4393C3",
    "scGPT": "#2166AC",
    "Geneformer": "#D6604D",
    "UCE": "#5AAE61"
}

plt.rcParams.update({
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False
})

with PdfPages(OUT / "05_Final_Benchmark.pdf") as pdf:

    # Figure 1: Classification performance
    fig, axes = plt.subplots(
        2, 2, figsize=(13, 10)
    )

    for ax, metric in zip(axes.ravel(), metrics):

        for i, model in enumerate(order):

            sub = df[df["Model"] == model]
            values = sub[metric] * 100

            color = colors[sub["Method"].iloc[0]]

            ax.barh(
                i, values.mean(),
                xerr=values.std(),
                color=color,
                alpha=0.8,
                capsize=3
            )

            ax.scatter(
                values,
                np.full(len(values), i),
                color="black", s=14, zorder=3
            )

        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(order)
        ax.invert_yaxis()
        ax.set_xlabel("Score (%)")
        ax.set_title(metric.replace("_", " "))
        ax.set_xlim(0, 100)

    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)

    # Figure 2: Donor-level performance
    fig, ax = plt.subplots(figsize=(11, 6))

    pivot = df.pivot(
        index="Model",
        columns="Test_donor",
        values="Macro_F1"
    ).loc[order]

    pivot.plot.bar(
        ax=ax,
        color=["#377EB8", "#4DAF4A", "#E41A1C"]
    )

    ax.set_ylabel("Macro F1")
    ax.set_xlabel("")
    ax.set_ylim(0, 1)
    ax.set_title("Held-out donor performance")
    ax.legend(title="Test donor")

    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)

    # Figure 3: Hosted embedding classification runtime
    hosted = df[df["Method"].isin(
        ["scGPT", "Geneformer", "UCE"]
    )]

    runtime = hosted.pivot_table(
        index="Method",
        columns="Configuration",
        values="Runtime_seconds",
        aggfunc="mean"
    )

    fig, ax = plt.subplots(figsize=(9, 6))

    runtime.plot.bar(
        ax=ax,
        color=["#4393C3", "#D6604D"]
    )

    ax.set_ylabel("Runtime per fold (seconds)")
    ax.set_xlabel("")
    ax.set_title("Downstream classification runtime")
    ax.tick_params(axis="x", rotation=0)

    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)

print(summary.round(4).to_string())
print("\n===== COMPLETED =====")
