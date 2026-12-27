"""Generate publication-quality PDF/PNG/SVG comparison figures for LoRA LOGO Fine-Tuning."""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work"
FT_DIR = WORK / "finetuning"
FIG_DIR = WORK / "figures" / "finetuning"
ASSETS_DIR = ROOT / "makale" / "assets"
FIG_DIR.mkdir(parents=True, exist_ok=True)
ASSETS_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

MODEL_ORDER = ["geneformer_v1", "geneformer_v2", "cellplm"]
SHORT = {"geneformer_v1": "GF V1\n(10M)", "geneformer_v2": "GF V2\n(104M)", "cellplm": "CellPLM\n(85M)"}
TISSUES = [("kang", "(a) Kang PBMC (8 donors)"), ("lung", "(b) Human Lung (12 donors)"), ("pancreas", "(c) Human Pancreas (9 tech.)")]


def generate_figures():
    summary_path = FT_DIR / "finetuning_summary.json"
    if not summary_path.exists():
        raise FileNotFoundError(f"Missing {summary_path}")
    data = json.loads(summary_path.read_text(encoding="utf-8"))
    ds_map = data["datasets"]

    # Figure 1: 3-tissue Zero-Shot vs LoRA Fine-Tuned Macro-F1 with reference baselines
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3), dpi=300, sharey=False)
    for ax, (ds_key, title) in zip(axes, TISSUES):
        if ds_key not in ds_map:
            ax.axis("off")
            continue
        ds = ds_map[ds_key]
        m_keys = [k for k in MODEL_ORDER if k in ds["models"]]
        zs_vals = [ds["models"][k]["zero_shot"]["best_macro_f1"] for k in m_keys]
        ft_vals = [ds["models"][k]["finetuned"]["macro_f1"] for k in m_keys]
        stars = [(ds["models"][k]["comparison"].get("mcnemar_vs_best_zs") or {}).get("stars", "") for k in m_keys]

        x = np.arange(len(m_keys))
        w = 0.34
        b1 = ax.bar(x - w / 2, zs_vals, w, label="Zero-Shot (best probe)", color="#257de0", edgecolor="white", linewidth=0.6)
        b2 = ax.bar(x + w / 2, ft_vals, w, label="LoRA Fine-Tuned", color="#00a888", edgecolor="white", linewidth=0.6)

        refs = ds.get("tissue_refs") or {}
        ref_parts = []
        if refs.get("best_classic"):
            val = refs["best_classic"]["macro_f1"]
            ax.axhline(val, color="#d95f02", linestyle="--", lw=1.35, zorder=2)
            ref_parts.append(f"Classical: {val:.3f}")
        if refs.get("best_zs_fm"):
            val = refs["best_zs_fm"]["macro_f1"]
            ax.axhline(val, color="#6a3d9a", linestyle=":", lw=1.45, zorder=2)
            ref_parts.append(f"Best ZS FM: {val:.3f}")

        for rect, val in zip(b1, zs_vals):
            ax.text(rect.get_x() + rect.get_width() / 2, val + 0.011, f"{val:.3f}", ha="center", va="bottom", fontsize=7.4, color="#1e3a8a")
        for rect, val, st in zip(b2, ft_vals, stars):
            lbl = f"{val:.3f}\n{st}" if st and st != "ns" else f"{val:.3f}"
            ax.text(rect.get_x() + rect.get_width() / 2, val + 0.011, lbl, ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#065f46")

        lo = max(0.0, min(zs_vals + ft_vals) - 0.12)
        ax.set_ylim(lo, 1.09)
        ax.set_xticks(x)
        ax.set_xticklabels([SHORT[k] for k in m_keys], fontsize=8.5)
        sub = f"\n({' | '.join(ref_parts)})" if ref_parts else ""
        ax.set_title(title + sub, fontsize=9.5, fontweight="bold", pad=8)
        if ds_key == "kang":
            ax.set_ylabel("LOGO Macro-F1", fontsize=9)
        ax.grid(axis="y", alpha=0.28, linestyle="-")
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    handles = [
        plt.Rectangle((0, 0), 1, 1, fc="#257de0", label="Zero-Shot (best probe)"),
        plt.Rectangle((0, 0), 1, 1, fc="#00a888", label="LoRA Fine-Tuned (r=8, α=16)"),
        plt.Line2D([0], [0], color="#d95f02", ls="--", lw=1.5, label="Best Classical Baseline"),
        plt.Line2D([0], [0], color="#6a3d9a", ls=":", lw=1.5, label="Best Zero-Shot FM"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=[0, 0.07, 1, 1], w_pad=1.6)

    for ext in ("pdf", "png", "svg"):
        p = FIG_DIR / f"finetuning_vs_zeroshot_core3.{ext}"
        fig.savefig(p, bbox_inches="tight")
    shutil.copy2(FIG_DIR / "finetuning_vs_zeroshot_core3.pdf", ASSETS_DIR / "finetuning_vs_zeroshot_core3.pdf")
    plt.close(fig)
    print(f"Saved: {ASSETS_DIR / 'finetuning_vs_zeroshot_core3.pdf'}")

    # Figure 2: scIB Before (ZS) vs After (FT) Representation Quality across 3 tissues
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0), dpi=300, sharey=True)
    for ax, (ds_key, title) in zip(axes, TISSUES):
        if ds_key not in ds_map:
            ax.axis("off")
            continue
        ds = ds_map[ds_key]
        m_keys = [k for k in MODEL_ORDER if k in ds["models"]]
        zs_bio = [ds["models"][k]["zero_shot"]["scib"]["avg_bio"] for k in m_keys]
        ft_bio = [ds["models"][k]["finetuned"]["scib"]["avg_bio"] for k in m_keys]
        zs_ov = [ds["models"][k]["zero_shot"]["scib"]["overall_scib"] for k in m_keys]
        ft_ov = [ds["models"][k]["finetuned"]["scib"]["overall_scib"] for k in m_keys]

        x = np.arange(len(m_keys))
        w = 0.2
        ax.bar(x - 1.5 * w, zs_bio, w, label="ZS AvgBIO", color="#93c5fd")
        ax.bar(x - 0.5 * w, ft_bio, w, label="FT AvgBIO", color="#1d4ed8")
        ax.bar(x + 0.5 * w, zs_ov, w, label="ZS Overall", color="#6ee7b7")
        ax.bar(x + 1.5 * w, ft_ov, w, label="FT Overall", color="#047857")

        ax.set_ylim(0.0, 1.02)
        ax.set_xticks(x)
        ax.set_xticklabels([SHORT[k] for k in m_keys], fontsize=8.5)
        ax.set_title(title, fontsize=10, fontweight="bold", pad=8)
        if ds_key == "kang":
            ax.set_ylabel("scIB Score (OOF Embeddings)", fontsize=9)
        ax.grid(axis="y", alpha=0.28)
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    h2 = [
        plt.Rectangle((0, 0), 1, 1, fc="#93c5fd", label="Zero-Shot AvgBIO"),
        plt.Rectangle((0, 0), 1, 1, fc="#1d4ed8", label="Fine-Tuned AvgBIO"),
        plt.Rectangle((0, 0), 1, 1, fc="#6ee7b7", label="Zero-Shot scIB Overall"),
        plt.Rectangle((0, 0), 1, 1, fc="#047857", label="Fine-Tuned scIB Overall"),
    ]
    fig.legend(handles=h2, loc="lower center", ncol=4, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=[0, 0.08, 1, 1], w_pad=1.4)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(FIG_DIR / f"finetuning_scib_core3.{ext}", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {FIG_DIR / 'finetuning_scib_core3.pdf'}")


if __name__ == "__main__":
    generate_figures()
