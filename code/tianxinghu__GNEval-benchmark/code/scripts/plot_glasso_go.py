#!/usr/bin/env python
"""Heatmap of a glasso-arm GO validation metric (method x dataset)."""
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
DISPLAY = {"CSCORE": "CS-CORE", "CSCORE+raw": "CS-CORE (raw)", "CSCORE_stat+raw": "CS-CORE (stat)",
           "CSCORE_p+raw": "CS-CORE (p)",
           "CSCORE_cos+cos": "CS-CORE (cosine)"}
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
EXCLUDE_DATASETS = set()  # replogle re-included 2026-07-16 (base + gauss complete)

CONFIGS = {
    "go_auroc":               dict(label="GO AUROC",               prefix="go_auroc",    mode="absolute", vmin=0.5, fmt="%.3f"),
    "go_auroc_p":             dict(label="GO AUROC significance ($-\\log_{10}p$)", prefix="go_auroc_p", mode="absolute", vmin=0.0, fmt="%.1f", transform="neglog10"),
    "go_auprc":               dict(label="GO AUPRC",               prefix="go_auprc",    mode="absolute", vmin=0.0, fmt="%.4f"),
    "go_precision_all_edges": dict(label="GO precision (all edges)", prefix="go_precision", mode="absolute", vmin=0.0, fmt="%.4f"),
    # Jaccard > 0.3 (stricter GO reference) — same layout, distinct filenames.
    "go03_auroc":               dict(label="GO AUROC (Jaccard $>0.3$)",               prefix="go03_auroc",    mode="absolute", vmin=0.5, fmt="%.3f"),
    "go03_auroc_p":             dict(label="GO AUROC significance ($-\\log_{10}p$, Jaccard $>0.3$)", prefix="go03_auroc_p", mode="absolute", vmin=0.0, fmt="%.1f", transform="neglog10"),
    "go03_auprc":               dict(label="GO AUPRC (Jaccard $>0.3$)",               prefix="go03_auprc",    mode="absolute", vmin=0.0, fmt="%.4f"),
    "go03_precision_all_edges": dict(label="GO precision (all edges, Jaccard $>0.3$)", prefix="go03_precision", mode="absolute", vmin=0.0, fmt="%.4f"),
    "go_fisher_p_all_edges":   dict(label="GO Fisher enrichment ($-\\log_{10}p$)", prefix="go_fisher",   mode="absolute", vmin=0.0, fmt="%.1f", transform="neglog10"),
    "go03_fisher_p_all_edges": dict(label="GO Fisher enrichment ($-\\log_{10}p$, Jaccard $>0.3$)", prefix="go03_fisher", mode="absolute", vmin=0.0, fmt="%.1f", transform="neglog10"),
    "go_or":   dict(label="GO Fisher odds ratio (all edges)", prefix="go_or",   mode="absolute", vmin=1.0, fmt="%.2f", source="perk",
                    perk_file="go_evaluation_per_k.csv", check="go_fisher_p_all_edges"),
    "go03_or": dict(label="GO Fisher odds ratio (all edges, Jaccard $>0.3$)", prefix="go03_or", mode="absolute", vmin=1.0, fmt="%.2f", source="perk",
                    perk_file="go_evaluation_go03_per_k.csv", check="go03_fisher_p_all_edges"),
}


def heatmap(d, col, cfg):
    agg = d.groupby(["dataset", "method"])[col].mean().reset_index()
    order = agg.groupby("dataset")[col].mean().sort_values(ascending=False).index.tolist()
    raw = np.full((len(METHODS), len(order)), np.nan)
    for j, ds in enumerate(order):
        for i, m in enumerate(METHODS):
            v = agg[(agg.dataset == ds) & (agg.method == m)][col]
            if len(v):
                raw[i, j] = v.values[0]

    if cfg["mode"] == "norm":
        colmax = np.nanmax(np.where(raw > 0, raw, np.nan), axis=0)
        colmax[~np.isfinite(colmax) | (colmax == 0)] = 1.0
        disp = raw / colmax; vmin, vmax = 0.0, 1.0
        cbar_lbl = "within-dataset normalised (value / column max)"
    else:
        disp = raw; vmin, vmax = cfg["vmin"], np.nanmax(raw)
        cbar_lbl = f"{cfg['label']} (absolute)"

    if A4:
        fig, ax = plt.subplots(figsize=(7.48, 1.35 + 0.20 * len(METHODS)))
    else:
        fig, ax = plt.subplots(figsize=(1.5 + 1.05 * len(order), 4.2))
    im = ax.imshow(disp, cmap="Blues", vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(order)))
    labels = [DS_SHORT.get(o, o) for o in order] if A4 else order
    ax.set_xticklabels(labels, rotation=40, ha="right",
                       fontsize=7.5 if A4 else 8.5)
    ax.set_yticks(range(len(METHODS)))
    ax.set_yticklabels([DISPLAY.get(m, M.reading(m)) for m in METHODS], fontsize=10)
    rel = (disp - vmin) / (vmax - vmin) if vmax > vmin else disp
    cell_fs = 7.5
    if A4:
        ncol = max(len(order), 1)
        col_pt = 0.72 * 7.48 * 72 / ncol          # axes span ~72% of the figure width
        chars = max(len(cfg["fmt"] % 0.8888), 1)  # widest value the format can print
        cell_fs = min(7.5, 0.92 * col_pt / (0.6 * chars))
    for i in range(len(METHODS)):
        for j in range(len(order)):
            if np.isfinite(raw[i, j]):
                ax.text(j, i, cfg["fmt"] % raw[i, j], ha="center", va="center",
                        fontsize=cell_fs, color="black" if rel[i, j] < 0.6 else "white")
    for j in range(len(order)):
        c = raw[:, j]
        if np.isfinite(c).any():
            ax.add_patch(plt.Rectangle((j - 0.5, int(np.nanargmax(c)) - 0.5), 1, 1,
                                       fill=False, edgecolor="#d1495b", lw=2))
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02); cbar.set_label(cbar_lbl, fontsize=8)
    ax.set_title(f"{cfg['label']} — {ARM} (averaged over densities)\n"
                 "text = raw value; box = best method", fontsize=11)
    figdir = os.path.join(HERE, "paper", "figures", "a4" if A4 else "")
    os.makedirs(figdir, exist_ok=True)
    out = os.path.join(figdir, f"{PREFIX}{cfg['prefix']}_heatmap.png")
    fig.savefig(out, dpi=200 if A4 else 150, bbox_inches="tight"); print("saved ->", out)


ARM = "glasso"
PREFIX = ""
A4 = False


def main():
    global METHODS, ARM, PREFIX, A4
    argv = [a for a in sys.argv[1:] if not a.startswith("-")]
    A4 = "--a4" in sys.argv
    topk = "--topk" in sys.argv
    if topk:
        PREFIX = "topk_"
    if "--coexp" in sys.argv:
        METHODS, ARM = METHODS_COEXP, "cosine"
        PREFIX += "cos_"
    metric = argv[0]
    cfg = CONFIGS[metric]
    d = pd.read_csv(os.path.join(HERE, "results", "topk" if topk else "",
                                 "supported_regulators_summary.csv"))
    d = d[d["de_test"] == "sceptre"].copy()    # GO is DE-independent -> dedupe
    d = d[~d["dataset"].isin(EXCLUDE_DATASETS)]
    col = metric
    if cfg.get("source") == "perk":
        sys.path.insert(0, os.path.join(HERE, "scripts"))
        import plot_go_boxplots as B
        d = d[d["method"].isin(METHODS)]
        col = "odds_ratio"
        d[col] = B.collect_perk(dict(col=cfg["perk_file"], check=cfg["check"]), d)
    elif cfg.get("transform") == "neglog10":
        # p-value -> -log10(p); clip at double-precision floor so p=0 -> 300.
        col = metric + "_nlog"
        p = pd.to_numeric(d[metric], errors="coerce").clip(lower=1e-300)
        d[col] = -np.log10(p)
    d = d.dropna(subset=[col])
    print(f"{metric}: {d['dataset'].nunique()} datasets")
    heatmap(d, col, cfg)


if __name__ == "__main__":
    main()
