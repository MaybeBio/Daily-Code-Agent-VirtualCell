"""Plot cell-type distributions for benchmark datasets (for Section 3.2 / Page 8 of arge.tex)."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

DEFAULT_DATASETS = [
    ("data/kang_benchmark_2000.h5ad", "Kang PBMC\n(n = 2,000; 7 classes)", "cell_type"),
    ("data/pancreas_benchmark_2000.h5ad", "Human Pancreas\n(n = 2,000; 10 classes)", "cell_type"),
    ("data/lung_benchmark_2000.h5ad", "Human Lung\n(n = 2,000; 9 classes)", "cell_type"),
]


def plot_distributions(datasets: list[tuple[str, str, str]], out_base: Path):
    n = len(datasets)
    ncols = 3 if n >= 3 else n
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.5 * ncols, 4.4 * nrows))
    axes_flat = np.atleast_1d(axes).ravel()

    palette = ["#2563eb", "#059669", "#7c3aed", "#d97706", "#0891b2", "#dc2626"]
    for idx, (ax, (path_str, title, label_key)) in enumerate(zip(axes_flat, datasets)):
        p = ROOT / path_str if not Path(path_str).is_absolute() else Path(path_str)
        adata = ad.read_h5ad(p)
        counts = adata.obs[label_key].astype(str).value_counts().sort_values(ascending=True)
        pcts = (counts / counts.sum()) * 100.0
        y = np.arange(len(counts))
        color = palette[idx % len(palette)]

        bars = ax.barh(y, counts.values, color=color, alpha=0.86, edgecolor="#1e293b", linewidth=0.5)
        for bar, cnt, pct in zip(bars, counts.values, pcts.values):
            ax.text(
                cnt + counts.max() * 0.02,
                bar.get_y() + bar.get_height() / 2,
                f"{cnt:,} ({pct:.1f}%)",
                va="center",
                fontsize=7.8,
                color="#0f172a",
            )
        ax.set_yticks(y)
        ax.set_yticklabels(counts.index, fontsize=8.2)
        ax.set_xlabel("Number of Cells", fontsize=9.5)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_xlim(0, counts.max() * 1.38)
        ax.grid(True, axis="x", linestyle=":", alpha=0.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    for ax in axes_flat[n:]:
        ax.axis("off")

    fig.suptitle("Cell-Type Class Distributions Across Benchmark Datasets", fontsize=13.0, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out_base.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_base}.{ext}", dpi=300)
    plt.close(fig)
    print(f"Saved: {out_base}.png and {out_base}.pdf", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default=str(ROOT / "work" / "figures" / "dataset_cell_distributions"))
    parser.add_argument("--extra", action="append", default=[], help="Extra dataset as PATH|TITLE|LABEL_KEY")
    args = parser.parse_args()

    ds = list(DEFAULT_DATASETS)
    for item in args.extra:
        parts = item.split("|")
        ds.append((parts[0], parts[1].replace("\\n", "\n"), parts[2] if len(parts) > 2 else "cell_type"))
    plot_distributions(ds, Path(args.out))


if __name__ == "__main__":
    main()
