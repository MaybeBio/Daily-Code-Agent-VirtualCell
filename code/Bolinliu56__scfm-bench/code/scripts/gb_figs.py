#!/usr/bin/env python3
"""Figures for the Genome Biology manuscript (static PDFs, 300 dpi raster fallback).

Fig2 forest: Δ accuracy of each representation against the 2,000-HVG PCA baseline, by dataset.
Fig3 ablation: accuracy vs the fraction of the model vocabulary it is allowed to see.
Fig4 scale: accuracy vs model size on the livestock datasets.
"""
import csv
import glob
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

ROOT = "/Users/liubolin/Desktop/scfm_bench"
OUT = os.path.join(ROOT, "figures_gb")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})

rows = list(csv.DictReader(open(os.path.join(ROOT, "results_gb", "ledger.csv"))))
num = lambda v: float(v) if v not in ("", None) else None

SP_COLOR = {"human": "#1f77b4", "mouse": "#17becf", "pig": "#d62728", "cattle": "#ff7f0e", "chicken": "#2ca02c"}
SP_MARK = {"human": "o", "mouse": "s", "pig": "D", "cattle": "^", "chicken": "v"}

# ---------------------------------------------------------------- Fig 1 forest (two protocols)
data = [r for r in rows if num(r["d_uce_pca"]) is not None]
data.sort(key=lambda r: (list(SP_COLOR).index(r["species"]), num(r["d_uce_pca"])))
ext = {}
for f in glob.glob(os.path.join(ROOT, "results_gb", "ext_*.json")):
    if f.endswith("_ci.json"):
        continue
    ext[os.path.basename(f)[4:-5]] = json.load(open(f))

fig, axes = plt.subplots(1, 2, figsize=(7.2, 0.9 + 0.21 * max(len(data), len(ext))),
                         gridspec_kw={"width_ratios": [1.15, 1]})
ax = axes[0]
ys = np.arange(len(data))
for y, r in zip(ys, data):
    d = num(r["d_uce_pca"]); lo = num(r["ci_lo"]); hi = num(r["ci_hi"])
    c = SP_COLOR[r["species"]]
    if lo is not None:
        ax.plot([lo, hi], [y, y], color=c, lw=1.2, solid_capstyle="round", alpha=0.85)
    ax.plot([d], [y], marker=SP_MARK[r["species"]], color=c, ms=4.2, mec="white", mew=0.4, zorder=3)
ax.axvline(0, color="black", lw=0.8, ls=(0, (3, 2)))
ax.set_yticks(ys)
ax.set_yticklabels([f"{r['tissue']} ({r['species'][:3]})" for r in data], fontsize=6.2)
ax.set_xlabel("Δ accuracy, UCE − PCA", fontsize=7)
ax.tick_params(axis="x", labelsize=6.5)
ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(6))
ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_title("A  PCA-derived labels\n(the field convention)", fontsize=7.5, loc="left")

ax = axes[1]
cur = sorted(ext.items(), key=lambda kv: kv[1]["blocks"]["uce"]["knn"] - kv[1]["blocks"]["pca50_hvg"]["knn"])
ys = np.arange(len(cur))
for y, (tag, d) in zip(ys, cur):
    b = d["blocks"]
    dd = b["uce"]["knn"] - b["pca50_hvg"]["knn"]
    sp = "human" if tag.startswith("ts_") else "mouse"
    c = SP_COLOR[sp]
    ax.plot([dd], [y], marker=SP_MARK[sp], color=c, ms=4.2, mec="white", mew=0.4, zorder=3)
ax.axvline(0, color="black", lw=0.8, ls=(0, (3, 2)))
ax.set_yticks(ys)
ax.set_yticklabels([tag.replace("ts_", "").replace("tms_", "") + (" (hu)" if tag.startswith("ts_") else " (mo)") for tag, _ in cur],
                   fontsize=6.2)
ax.set_xlabel("Δ accuracy, UCE − PCA (curated labels, donor-held-out)", fontsize=7)
ax.tick_params(axis="x", labelsize=6.5)
ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(6))
ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_title("B  Curated annotations\n(donors held out)", fontsize=7.5, loc="left")

handles = [plt.Line2D([], [], marker=SP_MARK[s], color=SP_COLOR[s], ls="", ms=4.2, label=s.capitalize())
           for s in SP_COLOR if any(r["species"] == s for r in data)]
fig.legend(handles=handles, fontsize=6, frameon=False, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(os.path.join(OUT, "Fig1_forest.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "Fig1_forest.png"), dpi=300, bbox_inches="tight")
plt.close(fig)

# ------------------------------------------------------------- Fig 3 ablation
def load_ab(prefix):
    pts = []
    for f in sorted(glob.glob(os.path.join(ROOT, "results_gb", f"{prefix}_f*.json"))):
        d = json.load(open(f))
        frac = int(os.path.basename(f).split("_f")[-1][:-5])
        frac = frac / 100 if frac >= 10 else frac / 1000
        blk = {x["method"]: x["knn"] for x in d["blocks"]["labels_hvg"]}
        pts.append((frac, blk["pca50_hvg"], blk["random50_hvg"], blk["uce"]))
    return sorted(pts)

fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.5), sharey=False)
for ax, (prefix, name) in zip(axes, [("ab_ts_spleen", "Human spleen"), ("ab_ts_fat", "Human fat")]):
    pts = load_ab(prefix)
    if not pts:
        continue
    x = [p[0] * 100 for p in pts]
    ax.plot(x, [p[1] for p in pts], "o-", color="#444444", ms=3.5, lw=1.1, label="PCA (all genes)")
    ax.plot(x, [p[2] for p in pts], "s--", color="#9e9e9e", ms=3.2, lw=1.0, label="Random projection")
    ax.plot(x, [p[3] for p in pts], "D-", color="#d62728", ms=4.0, lw=1.4, label="UCE")
    ax.set_xscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{int(v)}%" for v in x], fontsize=6.5)
    ax.set_xlabel("Model vocabulary retained", fontsize=7)
    ax.set_ylim(0.70, 1.0)
    ax.set_title(name, fontsize=8)
    ax.tick_params(labelsize=6.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
axes[0].set_ylabel("kNN accuracy (15-NN, 3-fold)", fontsize=7)
axes[0].legend(fontsize=6, frameon=False, loc="lower left")
fig.suptitle("Accuracy collapses when the model's visible vocabulary shrinks", fontsize=8, y=1.0)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "Fig3_ablation.pdf"))
fig.savefig(os.path.join(OUT, "Fig3_ablation.png"), dpi=300)
plt.close(fig)

# ---------------------------------------------------------------- Fig 4 scale
pig = [r for r in rows if r["species"] == "pig" and num(r["gf_316m"]) is not None and num(r["uce"]) is not None]
if pig:
    sizes = [(10, num(r["gf_10m"]), "GF 10M") for r in pig]
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    marks = ["o", "s", "D", "^", "v", "P", "X"]
    for i, r in enumerate(pig):
        pts = [(10, num(r["gf_10m"])), (104, num(r["gf_104m"])), (316, num(r["gf_316m"])),
               (650, num(r["uce"])), (2000, num(r["pca"]))]
        pts = [(a, b) for a, b in pts if b is not None]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], marker=marks[i % len(marks)],
                color=plt.cm.tab10(i / 10), lw=0.9, ms=3.4, alpha=0.85, label=r["tissue"])
    ax.axhline(np.mean([num(r["pca"]) for r in pig]), color="black", ls=(0, (4, 3)), lw=0.9,
               label="mean PCA baseline")
    ax.set_xscale("log")
    ax.set_xlabel("Model size (millions of parameters)", fontsize=7)
    ax.set_ylabel("kNN accuracy", fontsize=7)
    ax.tick_params(labelsize=6.5)
    ax.legend(fontsize=5.4, frameon=False, ncol=2, loc="lower right")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "Fig4_scale.pdf"))
    fig.savefig(os.path.join(OUT, "Fig4_scale.png"), dpi=300)
    plt.close(fig)

print("wrote:", sorted(os.listdir(OUT)))


# ------------------------------------------------ Fig 2 curated-label forest (with CIs)
curs = []
for f in glob.glob(os.path.join(ROOT, "results_gb", "ext_*_ci.json")):
    curs.append(json.load(open(f)))
curs.sort(key=lambda d: d["delta"])
fig, ax = plt.subplots(figsize=(3.3, 0.8 + 0.24 * len(curs)))
for i, d in enumerate(curs):
    sp = "human" if d["tag"].startswith("ts_") else "mouse"
    c = SP_COLOR[sp]
    ax.plot([d["lo"], d["hi"]], [i, i], color=c, lw=1.2, alpha=0.85, solid_capstyle="round")
    ax.plot([d["delta"]], [i], marker=SP_MARK[sp], color=c, ms=4.2, mec="white", mew=0.4, zorder=3)
ax.axvline(0, color="black", lw=0.8, ls=(0, (3, 2)))
ax.set_yticks(range(len(curs)))
NICE = {"tms_muscle2": "limb muscle", "tms_marrow": "bone marrow", "tms_all": "whole organism"}
ax.set_yticklabels([NICE.get(d["tag"], d["tag"].replace("ts_", "").replace("tms_", "")) +
                    (" (hu)" if d["tag"].startswith("ts_") else " (mo)") for d in curs], fontsize=6.2)
ax.set_xlabel("Δ accuracy, UCE − PCA (curated labels, donors held out)", fontsize=7)
ax.tick_params(axis="x", labelsize=6.5)
ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "Fig2_curated.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT, "Fig2_curated.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
