#!/usr/bin/env python3
"""Render the figures in docs/images/ from results the notebooks saved.

Run notebooks 01 and 03 first; they write to notebooks/results/. Then:

    .venv/bin/python scripts/make_figures.py

Each figure is skipped, with a note, if its input is missing. Use --out to write somewhere
else and --dpi to change the resolution.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "notebooks" / "results"
UP, DOWN, INK, MUTED, GREY = "#C2452D", "#2B6CB0", "#1B2330", "#5F6B7A", "#F5F6F8"

plt.rcParams.update({
    "font.family": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "savefig.facecolor": "white",
})


def consensus(result: dict, n: int) -> list[dict]:
    """The n strongest consensus genes in each direction, ordered for a horizontal bar chart."""
    rows = []
    for direction in ("up", "down"):
        rows += [g for g in result["top_genes"] if g["direction"] == direction][:n]
    return sorted(rows, key=lambda g: g["mean_lfc"])


def bars(ax, result: dict, title: str, subtitle: str, n: int = 12) -> None:
    rows = consensus(result, n)
    ax.barh([g["gene"] for g in rows], [g["mean_lfc"] for g in rows],
            xerr=[g["sd_lfc"] or 0 for g in rows],
            color=[UP if g["direction"] == "up" else DOWN for g in rows],
            error_kw={"ecolor": MUTED, "lw": 0.9}, height=0.78)
    ax.axvline(0, color=INK, lw=0.8)
    ax.margins(y=0.01)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("predicted log-fold change vs control")
    ax.set_title(title, loc="left", pad=22)
    ax.text(0, 1.015, subtitle, transform=ax.transAxes, color=MUTED, fontsize=10)


def top_genes(out: Path, dpi: int) -> None:
    drug = sorted(RESULTS.glob("Panobinostat-*.json"))
    knockdown = sorted(RESULTS.glob("knockdown-MYC_*.json"))
    if not drug or not knockdown:
        print("skipped top genes: run notebooks/01_quickstart.ipynb first")
        return
    panels = [(json.loads(drug[0].read_text()), "Panobinostat 0.5 µM", "A549 lung cancer cells"),
              (json.loads(knockdown[0].read_text()), "MYC knockdown (CRISPRi)", "K562 leukemia cells")]
    fig, axes = plt.subplots(1, 2, figsize=(12, 7))
    for ax, (result, title, cells) in zip(axes, panels):
        n = result["n_replicates"]
        bars(ax, result, title, f"{cells}; mean of {n} model samples, bars show their SD")
    fig.tight_layout(w_pad=3)
    save(fig, out / "fig-top-genes.png", dpi)
    for (result, title, cells), name in zip(panels, ("fig-top-genes-drug.png", "fig-top-genes-knockdown.png")):
        fig, ax = plt.subplots(figsize=(6.5, 7))
        bars(ax, result, title, f"{cells}; mean of {result['n_replicates']} model samples")
        fig.tight_layout()
        save(fig, out / name, dpi)


def drug_screen(out: Path, dpi: int) -> None:
    folder = RESULTS / "drug_screen"
    if not (folder / "summary.csv").exists():
        print("skipped drug screen: run notebooks/03_virtual_drug_screen.ipynb first")
        return
    import pandas as pd

    from cellgemma_kit.screen import load_vectors

    summary = pd.read_csv(folder / "summary.csv")
    ids, genes, residual = load_vectors(folder, field="mean_residual")
    label = dict(zip(summary["id"], summary["label"]))
    labels = [str(label.get(i, i)).split()[0] for i in ids]

    top = np.argsort(-residual.std(axis=0))[:40]
    top = top[np.argsort(residual[:, top].mean(axis=0))]
    limit = float(np.abs(residual[:, top]).max())
    cmap = LinearSegmentedColormap.from_list("down_up", [DOWN, GREY, UP])
    fig, ax = plt.subplots(figsize=(13, 0.5 * len(labels) + 2.4))
    image = ax.imshow(residual[:, top], cmap=cmap, vmin=-limit, vmax=limit, aspect="auto")
    ax.set_yticks(range(len(labels)), labels)
    ax.set_xticks(range(len(top)), [genes[i] for i in top], rotation=90, fontsize=9)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    fig.colorbar(image, ax=ax, label="drug-specific change (mean residual)", pad=0.015)
    ax.set_title("Virtual drug screen in A549 cells: the 40 genes that differ most between drugs", loc="left")
    fig.tight_layout()
    save(fig, out / "fig-drug-screen-heatmap.png", dpi)

    corr = np.corrcoef(residual)
    cmap = LinearSegmentedColormap.from_list("light_dark", [GREY, "#9DB8DE", DOWN, INK])
    fig, ax = plt.subplots(figsize=(7, 6))
    image = ax.imshow(corr, cmap=cmap, vmin=min(0.0, float(corr.min())), vmax=1)
    ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right")
    ax.set_yticks(range(len(labels)), labels)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    for i in range(len(labels)):
        for j in range(len(labels)):
            ax.text(j, i, f"{corr[i, j]:.2f}", ha="center", va="center", fontsize=9,
                    color="white" if corr[i, j] > 0.6 else INK)
    fig.colorbar(image, ax=ax, label="Pearson r of residual signatures")
    ax.set_title("Which drugs are predicted to act alike?", loc="left")
    fig.tight_layout()
    save(fig, out / "fig-drug-similarity.png", dpi)


def save(fig, path: Path, dpi: int) -> None:
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    print("wrote", path.relative_to(ROOT) if path.is_relative_to(ROOT) else path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / "docs" / "images")
    parser.add_argument("--dpi", type=int, default=200)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    top_genes(args.out, args.dpi)
    drug_screen(args.out, args.dpi)


if __name__ == "__main__":
    main()
