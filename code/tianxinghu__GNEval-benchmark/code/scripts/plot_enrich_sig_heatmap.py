#!/usr/bin/env python
"""Heatmap of the fraction of regulators with significant DE enrichment (method x dataset)."""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import method_labels as M                                      # noqa: E402
MIN_REG = 10
METHODS = ["GenePT", "gene2vec", "UCE_ESM",
           "scGPT", "scFoundation", "Geneformer", "CSCORE"]
CONTEXTUAL_EXTRA = {"scGPT": ["scGPT_ctx+cos", "scGPT_attn+raw"],
                    "Geneformer": ["Geneformer_ctx+cos", "Geneformer_attn+raw"],
                    "scFoundation": ["scFoundation_ctx+cos", "scFoundation_attn+raw"],
                    "GeneCompass": ["GeneCompass_ctx+cos", "GeneCompass_attn+raw"],
                    "RegFormer": ["RegFormer_ctx+cos"],
                    "scPRINT": ["scPRINT_ctx+cos", "scPRINT_attn+raw"]}
NO_STATIC = {"scPRINT"}
EMB_ORDER_COEXP = ["GenePT", "gene2vec", "UCE_ESM",
                   "scGPT", "scFoundation", "Geneformer", "GeneCompass",
                   "RegFormer", "scPRINT"]
METHODS_COEXP = [m for e in EMB_ORDER_COEXP
                 for m in ((() if e in NO_STATIC else (f"{e}+cos",))
                           + tuple(CONTEXTUAL_EXTRA.get(e, [])))] \
                + ["CSCORE_cos+cos", "CSCORE+raw", "CSCORE_stat+raw", "CSCORE_p+raw"]
ARM, PREFIX = "glasso", ""
DS_SHORT = {
    "Schmidt2022_CRISPRa_Perturbseq": "Schmidt2022",
    "TianKampmann2019_day7neuron": "TianK2019_d7n",
    "TianKampmann2019_iPSC": "TianK2019_iPSC",
    "replogle_k562_essential": "replogle_k562",
    "replogle_rpe1_essential": "replogle_rpe1",
    "Li2025_neuron_iAssembloid": "Li2025",
    "WholeBrain_ExcitatoryNeuron": "WholeBrain_Exc",
    "Drager2021_neuron": "Drager2021",
    "Leng2021_neuron": "Leng2021",
    "Tian2020_CRISPRa": "Tian2020a",
}
A4 = False
DISPLAY = {"CSCORE": "CS-CORE", "CSCORE+raw": "CS-CORE (raw)", "CSCORE_stat+raw": "CS-CORE (stat)",
           "CSCORE_p+raw": "CS-CORE (p)"}
EXCLUDE_DATASETS = set()  # replogle re-included 2026-07-16 (base + gauss complete)
CMAP = "Blues"


def main():
    global METHODS, ARM, PREFIX, A4
    A4 = "--a4" in sys.argv
    topk = "--topk" in sys.argv
    if topk:
        PREFIX = "topk_"
    if "--coexp" in sys.argv:
        METHODS, ARM = METHODS_COEXP, "cosine"
        PREFIX += "cos_"
    d = pd.read_csv(os.path.join(HERE, "results", "topk" if topk else "", "supported_regulators_summary.csv"))
    d = d[(d["reg_tested"] >= MIN_REG) & (d["de_test"] == "sceptre")].copy()
    d = d[~d["dataset"].isin(EXCLUDE_DATASETS)]
    d["enrich_sig_rate"] = pd.to_numeric(d["enrich_sig_rate"], errors="coerce")
    d = d.dropna(subset=["enrich_sig_rate"])
    agg = d.groupby(["dataset", "method"])["enrich_sig_rate"].mean().reset_index()
    nreg = d.groupby(["dataset", "method"])["reg_tested"].max().reset_index()

    order = (agg.groupby("dataset")["enrich_sig_rate"]
               .mean().sort_values(ascending=False).index.tolist())

    raw = np.full((len(METHODS), len(order)), np.nan)
    nr = np.full((len(METHODS), len(order)), np.nan)
    for j, ds in enumerate(order):
        for i, m in enumerate(METHODS):
            v = agg[(agg.dataset == ds) & (agg.method == m)]["enrich_sig_rate"]
            n = nreg[(nreg.dataset == ds) & (nreg.method == m)]["reg_tested"]
            if len(v):
                raw[i, j] = v.values[0]
                nr[i, j] = n.values[0]
    vmax = np.nanmax(raw)

    fig, ax = plt.subplots(figsize=(7.48, 1.5 + 0.26 * len(METHODS)) if A4
                           else (1.4 + 1.05 * len(order), 4.2))
    im = ax.imshow(raw, cmap=CMAP, vmin=0, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([DS_SHORT.get(o, o) for o in order] if A4 else order,
                       rotation=40, ha="right", fontsize=7.5 if A4 else 9)
    ax.set_yticks(range(len(METHODS)))
    ax.set_yticklabels([DISPLAY.get(m, M.reading(m)) for m in METHODS], fontsize=7.5 if A4 else 10)
    for i in range(len(METHODS)):
        for j in range(len(order)):
            if np.isfinite(raw[i, j]):
                col = "black" if raw[i, j] < 0.6 * vmax else "white"
                ax.text(j, i, f"{raw[i, j]:.3f}\n($n$={int(nr[i, j])})", ha="center",
                        va="center", color=col, linespacing=1.05,
                        fontsize=(min(7, 0.92 * 0.72 * 7.48 * 72 / max(len(order),1)
                                      / (0.6 * 9)) if A4 else 7))
    for j in range(len(order)):
        col = raw[:, j]
        if np.isfinite(col).any():
            bi = int(np.nanargmax(col))
            ax.add_patch(plt.Rectangle((j - 0.5, bi - 0.5), 1, 1, fill=False,
                                       edgecolor="#d1495b", lw=2))
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label("significant-overlap fraction (absolute)", fontsize=8)
    ax.set_title(f"Percentage of significant overlap — sceptre DE  , {ARM}  "
                 "(per-regulator Fisher, reg_tested ≥ 10, averaged over densities)\n"
                 "text = fraction of significant regulators and $n$ = regulators tested; "
                 "box = best method", fontsize=9.5)
    out = os.path.join(HERE, "paper", "figures", "a4" if A4 else "", f"{PREFIX}enrich_sig_rate_heatmap.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"datasets ({len(order)}): {order}")
    print(f"saved -> {out}")


if __name__ == "__main__":
    main()
