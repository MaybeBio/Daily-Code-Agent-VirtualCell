"""Appendix figures (vector PDF) -> paper/figures/app_*.pdf.

Run from the repository root:  python paper/scripts/make_appendix_figures.py [name ...]
Every number is read from results/report/*.csv, results/{chipseq,multiome}/*.csv or
results/eval/<run>/L<l>_token_tier1_all.parquet; nothing is hard-coded.
"""
import json
import os
import sys

sys.path.insert(0, "paper/scripts")
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from figstyle import *  # noqa: F401,F403

R = "results/report/"
OUT = "paper/figures/"
os.makedirs(OUT, exist_ok=True)

# line styles: family colour; top-10 solid, top-1 dashed
STY = {
    "diffmeans": dict(color=COL["diffmeans"], ls="-", marker="o", lw=1.7, zorder=5),
    "pca:combo10": dict(color=COL["pca"], ls="-", marker="s"),
    "ica:combo10": dict(color=COL["ica"], ls="-", marker="^"),
    "sae:combo10": dict(color=COL["sae"], ls="-", marker="D"),
    "pca:top1": dict(color=COL["pca"], ls="--", marker="s", mfc="white"),
    "ica:top1": dict(color=COL["ica"], ls="--", marker="^", mfc="white"),
    "sae:top1": dict(color=COL["sae"], ls="--", marker="D", mfc="white"),
    "probe": dict(color=COL["probe"], ls="-", marker="v"),
    "random": dict(color=COL["random"], ls=":", marker="x"),
}
ORDER = ["diffmeans", "pca:combo10", "ica:combo10", "sae:combo10", "pca:top1", "ica:top1", "sae:top1", "probe", "random"]
MODELS = ["scGPT", "Geneformer", "TranscriptFormer", "UCE"]
KEY = {"scGPT": "scgpt", "Geneformer": "geneformer", "TranscriptFormer": "transcriptformer", "UCE": "uce"}
SHORT = {"diffmeans": "Diff-of-means", "pca:combo10": "PCA top-10", "ica:combo10": "ICA top-10", "sae:combo10": "SAE top-10",
         "pca:top1": "PCA top-1", "ica:top1": "ICA top-1", "sae:top1": "SAE top-1", "probe": "Logistic probe",
         "random": "Random", "sae:clamp1": "SAE clamp-1", "sae:clamp10": "SAE clamp-10", "sae:clamp50": "SAE clamp-50",
         "sae:top1pos": "SAE top-1 (fires in act.)"}


def handles(methods):
    return [Line2D([], [], label=SHORT[m], **{k: v for k, v in STY[m].items() if k != "zorder"}) for m in methods]


def lines_by_layer(ax, df, ycol, methods=ORDER, mcol="method", sdcol=None):
    layers = sorted(df.layer.unique())
    for m in methods:
        d = df[df[mcol] == m].set_index("layer").reindex(layers)
        if d[ycol].notna().sum() == 0:
            continue
        ax.plot(range(len(layers)), d[ycol].values, **STY[m])
        if sdcol is not None and sdcol in d and d[sdcol].notna().any():
            ax.fill_between(range(len(layers)), (d[ycol] - d[sdcol]).values, (d[ycol] + d[sdcol]).values,
                            color=STY[m]["color"], alpha=0.13, lw=0)
    ax.set_xticks(range(len(layers)))
    ax.set_xticklabels(layers)
    ax.set_xlim(-0.25, len(layers) - 0.75)


# ---------------------------------------------------------------- 1. scGPT by layer
def fig_scgpt_by_layer():
    d = pd.read_csv(R + "tcell_scgpt_tier1_by_layer.csv")
    fig, axs = plt.subplots(2, 2, figsize=(TEXTWIDTH, 4.3), sharey=True)
    for ax, (col, ttl), L in zip(axs.ravel(), [("composite", "Composite"), ("E", "Effectiveness E"), ("S", "Specificity S"),
                                       ("V", "Validity V")], "ABCD"):
        lines_by_layer(ax, d, col, sdcol=col + "_sd")
        ax.set_title(ttl)
        ax.set_xlabel("Steered layer (scGPT)")
        ax.set_ylim(-0.03, 1.03)
        panel(ax, L)
    for ax in axs[:, 0]:
        ax.set_ylabel("Score (two-fold held-out donors)")
    fig.legend(handles=handles(ORDER), loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.005))
    fig.subplots_adjust(bottom=0.17, wspace=0.08, hspace=0.42, left=0.085, right=0.995, top=0.95)
    save(fig, OUT + "app_scgpt_by_layer.pdf")


# ---------------------------------------------------------------- 2. dose response
def dose(run, layer):
    d = pd.read_parquet(f"results/eval/{run}/L{layer}_token_tier1_all.parquet", columns=["name", "method", "alpha", "split", "ed_reduction"])
    d["method"] = d["name"].map(_label)
    # mean over the two held-out donors, then over SAE seeds / random draws
    g = d.groupby(["method", "name", "alpha"]).ed_reduction.mean().reset_index()
    return g.groupby(["method", "alpha"]).ed_reduction.agg(["mean", "min", "max"]).reset_index()


def fig_dose_response():
    specs = [("tcell_scgpt", 5, "scGPT, layer 5"), ("tcell_scgpt", 9, "scGPT, layer 9"), ("tcell_scgpt", 11, "scGPT, layer 11"),
             ("tcell_geneformer", 5, "Geneformer, layer 5"), ("tcell_transcriptformer", 7, "TranscriptFormer, layer 7"),
             ("tcell_uce", 22, "UCE, layer 22")]
    meth = ["diffmeans", "pca:combo10", "ica:combo10", "sae:combo10", "sae:top1", "probe", "random"]
    fig, axs = plt.subplots(2, 3, figsize=(TEXTWIDTH, 3.55), sharey=True)
    for ax, (run, layer, ttl), L in zip(axs.ravel(), specs, "ABCDEF"):
        g = dose(run, layer)
        for m in meth:
            x = g[g.method == m].sort_values("alpha")
            ax.plot(x.alpha, x["mean"].clip(lower=-0.6), **{**STY[m], "ms": 2.8})
            if m in ("sae:combo10", "sae:top1", "random"):
                ax.fill_between(x.alpha, x["min"].clip(lower=-0.6), x["max"].clip(lower=-0.6), color=STY[m]["color"], alpha=0.13, lw=0)
        ax.axhline(0, color=MUTED, lw=0.6)
        ax.set_xscale("log", base=2)
        ticks = [0.25, 0.5, 1, 2, 4, 8, 16]
        ax.set_xticks(ticks)
        ax.set_xticklabels(["¼", "½", "1", "2", "4", "8", "16"])
        ax.set_xlim(0.2, 20)
        ax.set_ylim(-0.6, 1.0)
        ax.set_title(ttl)
        panel(ax, L)
    for ax in axs[1]:
        ax.set_xlabel(r"Steering strength $\alpha$ (natural-gap units)")
    for ax in axs[:, 0]:
        ax.set_ylabel("Energy-distance reduction")
    fig.legend(handles=handles(meth), loc="lower center", ncol=7, bbox_to_anchor=(0.5, -0.01), columnspacing=0.8, handlelength=1.4)
    fig.subplots_adjust(bottom=0.185, wspace=0.1, hspace=0.42, left=0.085, right=0.995, top=0.94)
    save(fig, OUT + "app_dose_response.pdf")


# ---------------------------------------------------------------- 3. SAE interventions
ISTY = {
    "diffmeans": dict(color=COL["diffmeans"], ls="-", marker="o", lw=1.7, zorder=5, label="Diff-of-means, additive"),
    "diffmeans:pclamp": dict(color=COL["diffmeans"], ls="--", marker="o", mfc="white", label="Diff-of-means, projection clamp"),
    "pca:pclamp10": dict(color=COL["pca"], ls="--", marker="s", mfc="white", label="PCA top-10, projection clamp"),
    "sae:combo10": dict(color=COL["sae"], ls="-", marker="D", label="SAE top-10, additive"),
    "sae:clamp1": dict(color="#f2c45a", ls=":", marker="v", label="SAE clamp-1"),
    "sae:clamp10": dict(color="#b87a00", ls="-.", marker="P", label="SAE clamp-10"),
    "sae:clamp50": dict(color="#6e4a00", ls=(0, (5, 1.5)), marker="*", ms=5, label="SAE clamp-50"),
    "random:pclamp": dict(color=COL["random"], ls=":", marker="x", label="Random, projection clamp"),
}


def fig_sae_interventions():
    src = {
        "scGPT": ("tcell_scgpt_tier1_by_layer.csv", "tcell_scgpt_tier3_by_layer.csv", None),
        "Geneformer": ("tcell_geneformer_tier1_by_layer.csv", "tcell_geneformer_tier3_3way_by_layer.csv", "tcell_geneformer_tier4_3way_by_layer.csv"),
        "TranscriptFormer": ("tcell_transcriptformer_native_tier1_by_layer.csv", "tcell_transcriptformer_native_tier3_3way_by_layer.csv",
                             "tcell_transcriptformer_native_tier4_3way_by_layer.csv"),
        "UCE": ("tcell_uce_tier1_by_layer.csv", "tcell_uce_tier3_3way_by_layer.csv", "tcell_uce_tier4_3way_by_layer.csv"),
    }
    fig, axs = plt.subplots(2, 2, figsize=(TEXTWIDTH, 4.4), sharey=True)
    for ax, mod, L in zip(axs.ravel(), MODELS, "ABCD"):
        t1f, t3f, t4f = src[mod]
        t1 = pd.read_csv(R + t1f)
        t3 = pd.read_csv(R + t3f).rename(columns={"m": "method"})
        if t4f is None:
            t4 = pd.read_csv(R + "tier4_projection_clamp_all_models.csv")
            t4 = t4[t4.run == "tcell_scgpt"]
        else:
            t4 = pd.read_csv(R + t4f)
        t4 = t4.rename(columns={"m": "method"})
        layers = sorted(l for l in t1.layer.unique() if not (mod == "TranscriptFormer" and l == 11))
        rows = {"diffmeans": t1, "sae:combo10": t1, "sae:clamp1": t3, "sae:clamp10": t3, "sae:clamp50": t3,
                "diffmeans:pclamp": t4, "pca:pclamp10": t4, "random:pclamp": t4}
        for m in ["random:pclamp", "pca:pclamp10", "sae:clamp1", "sae:clamp50", "sae:clamp10", "sae:combo10", "diffmeans:pclamp", "diffmeans"]:
            d = rows[m][rows[m].method == m].set_index("layer").reindex(layers)
            ax.plot(range(len(layers)), d.composite.values, **ISTY[m])
        ax.set_xticks(range(len(layers)))
        ax.set_xticklabels(layers)
        ax.set_xlim(-0.25, len(layers) - 0.75)
        ax.set_ylim(-0.03, 0.9)
        ax.set_title(mod)
        ax.set_xlabel("Steered layer")
        panel(ax, L)
    for ax in axs[:, 0]:
        ax.set_ylabel("Composite, hmean(E, S, V)")
    order = ["diffmeans", "diffmeans:pclamp", "pca:pclamp10", "random:pclamp", "sae:combo10", "sae:clamp1", "sae:clamp10", "sae:clamp50"]
    fig.legend(handles=[Line2D([], [], **{k: v for k, v in ISTY[m].items() if k != "zorder"}) for m in order], loc="lower center", ncol=4,
               bbox_to_anchor=(0.5, -0.005))
    fig.subplots_adjust(bottom=0.17, wspace=0.08, hspace=0.42, left=0.085, right=0.995, top=0.95)
    save(fig, OUT + "app_sae_interventions.pdf")


# ---------------------------------------------------------------- 4. other models by layer
def fig_models_by_layer():
    es = {"Geneformer": "tcell_geneformer_tier1_by_layer_ES_only.csv", "TranscriptFormer": "tcell_transcriptformer_tier1_by_layer.csv",
          "UCE": "tcell_uce_tier1_by_layer_ES_only.csv"}
    esv = {"Geneformer": "tcell_geneformer_tier1_by_layer.csv", "TranscriptFormer": "tcell_transcriptformer_native_tier1_by_layer.csv",
           "UCE": "tcell_uce_tier1_by_layer.csv"}
    fig, axs = plt.subplots(2, 3, figsize=(TEXTWIDTH, 3.7), sharey=True)
    letters = iter("ABCDEF")
    for r, (src, lab) in enumerate([(es, "Composite, hmean(E, S)"), (esv, "Composite, hmean(E, S, V)")]):
        for c, mod in enumerate(["Geneformer", "TranscriptFormer", "UCE"]):
            ax = axs[r, c]
            d = pd.read_csv(R + src[mod])
            if mod == "TranscriptFormer":
                d = d[d.layer != 11]
            lines_by_layer(ax, d, "composite", sdcol="composite_sd")
            ax.set_ylim(-0.03, 1.03)
            ax.set_title(mod + (", E/S only" if r == 0 else ", native readout"))
            if r == 1:
                ax.set_xlabel("Steered layer")
            if c == 0:
                ax.set_ylabel(lab)
            panel(ax, next(letters))
    fig.legend(handles=handles(ORDER), loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(bottom=0.2, wspace=0.1, hspace=0.36, left=0.085, right=0.995, top=0.94)
    save(fig, OUT + "app_models_by_layer.pdf")


# ---------------------------------------------------------------- 5. SAE architectures
def fig_sae_architectures():
    d = pd.read_csv(R + "sae_architectures_all_models.csv")
    archs = ["TopK", "BatchTopK", "L1", "JumpReLU", "Gated"]
    inter = [("top-1 (additive)", "Top-1, additive", "D", "#f2c45a"), ("top-10 (additive)", "Top-10, additive", "D", COL["sae"]),
             ("clamp-10", "Clamp-10", "P", "#b87a00"), ("clamp-50", "Clamp-50", "*", "#6e4a00")]
    pl = {"scGPT": [7, 9], "Geneformer": [5, 8], "TranscriptFormer": [3, 7], "UCE": [16, 22]}
    fig, axs = plt.subplots(2, 4, figsize=(TEXTWIDTH, 3.75), sharey=True)
    AB = {"scGPT": "scGPT", "Geneformer": "GF", "TranscriptFormer": "TF", "UCE": "UCE"}
    for c, mod in enumerate(MODELS):
        for r, layer in enumerate(pl[mod]):
            ax = axs[r, c]
            x = d[(d.model == mod) & (d.layer == layer)]
            ref = x[(x.architecture == "reference") & (x.intervention == "diff-of-means")].composite
            if len(ref):
                ax.axhline(ref.iloc[0], color=COL["diffmeans"], lw=1.3, zorder=1)
            for j, (iv, lab, mk, colr) in enumerate(inter):
                y = x[x.intervention == iv].set_index("architecture").reindex(archs)
                xs = np.arange(len(archs)) + (j - 1.5) * 0.17
                ax.errorbar(xs, y.composite, yerr=y.composite_sd, fmt=mk, color=colr, ms=5 if mk == "*" else 3.3, elinewidth=0.6, capsize=0,
                            mec="white", mew=0.3, zorder=3)
            ax.set_xticks(range(len(archs)))
            ax.set_xticklabels(archs if r == 1 else [], rotation=45, ha="right", rotation_mode="anchor")
            ax.set_xlim(-0.5, len(archs) - 0.5)
            ax.set_ylim(-0.03, 0.85)
            ax.grid(axis="x", visible=False)
            for k in range(1, len(archs)):
                ax.axvline(k - 0.5, color=GRID, lw=0.45)
            ax.set_title(f"{AB[mod]}, layer {layer}")
            if c == 0:
                ax.set_ylabel("Composite, hmean(E, S, V)")
            panel(ax, "ABCDEFGH"[r * 4 + c])
    hs = [Line2D([], [], color=COL["diffmeans"], lw=1.3, label="Diff-of-means (reference)")] + [
        Line2D([], [], color=colr, marker=mk, ls="", ms=5 if mk == "*" else 3.5, label="SAE " + lab.lower()) for _, lab, mk, colr in inter]
    fig.legend(handles=hs, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(bottom=0.2, wspace=0.1, hspace=0.3, left=0.085, right=0.995, top=0.94)
    save(fig, OUT + "app_sae_architectures.pdf")


# ---------------------------------------------------------------- 6. atlas scale
def fig_atlas():
    d = pd.read_csv(R + "tcell_scgpt_atlas_vs_indist.csv")
    num = json.load(open(R + "tcell_scgpt_atlas_numbers.json"))
    scales = ["in-distribution", "atlas-244k", "atlas-1M", "atlas-full"]
    xl = ["In-dist.", "244k", "1M", "Full"]
    WS = {"sae": dict(color="#f2c45a", marker="D", label="SAE, 2,048 latents"), "sae_w8192": dict(color="#b87a00", marker="P", label="SAE, 8,192 latents"),
          "sae_x16384": dict(color="#6e4a00", marker="*", ms=5, label="SAE, 16,384 latents")}
    fig, axs = plt.subplots(2, 3, figsize=(TEXTWIDTH, 3.75))
    # A, B: top-10 combinations by scale
    for ax, layer, L in zip(axs[0, :2], [7, 9], "AB"):
        x = d[d.layer == layer]
        ref = x[(x.method == "diffmeans")].composite.iloc[0]
        ax.axhline(ref, color=COL["diffmeans"], lw=1.3)
        for m in ["pca:combo10", "ica:combo10", "sae:combo10"]:
            y = x[x.method == m].set_index("dictionary_source").reindex(scales)
            ax.plot(range(4), y.composite, **STY[m])
            if m.startswith("sae"):
                ax.fill_between(range(4), y.composite - y.composite_sd, y.composite + y.composite_sd, color=COL["sae"], alpha=0.15, lw=0)
        ax.set_title(f"Top-10 combinations, layer {layer}")
        panel(ax, L)
    # C: SAE width (top-10) both layers
    ax = axs[0, 2]
    for layer, ls in [(7, "-"), (9, "--")]:
        x = d[d.layer == layer]
        for fam_, st in WS.items():
            y = x[x.method == fam_ + ":combo10"].set_index("dictionary_source").reindex(scales)
            ax.plot(range(4), y.composite, ls=ls, **{k: v for k, v in st.items() if k != "label"}, mfc=st["color"] if ls == "-" else "white")
        ax.axhline(x[x.method == "diffmeans"].composite.iloc[0], color=COL["diffmeans"], lw=1.3, ls=ls)
    ax.set_title("SAE width, top-10")
    panel(ax, "C")
    for ax in axs[0]:
        ax.set_xticks(range(4))
        ax.set_xticklabels(xl)
        ax.set_ylim(0, 0.75)
        ax.set_xlim(-0.25, 3.25)
        ax.set_xlabel("Dictionary training data")
    axs[0, 0].set_ylabel("Composite, hmean(E, S, V)")
    # D: top-1 at layers 7 (solid) / 9 (dashed)
    ax = axs[1, 0]
    for layer, ls in [(7, "-"), (9, "--")]:
        x = d[d.layer == layer]
        for m in ["pca:top1", "ica:top1", "sae:top1"]:
            y = x[x.method == m].set_index("dictionary_source").reindex(scales)
            ax.plot(range(4), y.composite, color=STY[m]["color"], marker=STY[m]["marker"], ls=ls, mfc=STY[m]["color"] if ls == "-" else "white")
        ax.axhline(x[x.method == "diffmeans"].composite.iloc[0], color=COL["diffmeans"], lw=1.3, ls=ls)
    ax.set_xticks(range(4))
    ax.set_xticklabels(xl)
    ax.set_ylim(0, 0.75)
    ax.set_xlim(-0.25, 3.25)
    ax.set_xlabel("Dictionary training data")
    ax.set_ylabel("Composite, hmean(E, S, V)")
    ax.set_title("Single features (top-1)")
    panel(ax, "D")
    # E: FVU on T-cell tokens
    ax = axs[1, 1]
    fam2 = {"sae2048": "sae", "sae_w8192": "sae_w8192", "sae_x16384": "sae_x16384"}
    for layer, ls in [(7, "-"), (9, "--")]:
        f = num["fvu"][str(layer)]
        ind = np.mean([f["indist_val_fvu_own_split"][f"sae_s{s}"] for s in range(5)])
        for k, w in fam2.items():
            ys = [ind if k == "sae2048" else np.nan] + [f[s]["by_family"].get(k, {}).get("tcell", np.nan) for s in scales[1:]]
            st = WS[w]
            ax.plot(range(4), ys, ls=ls, **{kk: v for kk, v in st.items() if kk != "label"}, mfc=st["color"] if ls == "-" else "white")
        ys = [f["indist_val_fvu_own_split"]["pca"]] + [f[s]["by_family"]["pca"]["tcell"] for s in scales[1:]]
        ax.plot(range(4), ys, ls=ls, color=COL["pca"], marker="s", mfc=COL["pca"] if ls == "-" else "white")
    ax.set_xticks(range(4))
    ax.set_xticklabels(xl)
    ax.set_xlim(-0.25, 3.25)
    ax.set_ylim(0, 0.22)
    ax.set_xlabel("Dictionary training data")
    ax.set_ylabel("FVU on T-cell tokens")
    ax.set_title("Reconstruction")
    panel(ax, "E")
    # F: other models, in-dist -> atlas-244k
    ax = axs[1, 2]
    a = pd.read_csv(R + "all_models_extra_atlas.csv")
    a = a[a.tier == 1]
    sc = d[(d.layer == 7)]
    xs = 0
    ticks = []
    for mod in MODELS:
        for j, m in enumerate(["pca:combo10", "ica:combo10", "sae:combo10"]):
            if mod == "scGPT":
                y0 = sc[(sc.method == m) & (sc.dictionary_source == "in-distribution")].composite.iloc[0]
                y1 = sc[(sc.method == m) & (sc.dictionary_source == "atlas-244k")].composite.iloc[0]
                ref = sc[sc.method == "diffmeans"].composite.iloc[0]
            else:
                row = a[(a.model == KEY[mod]) & (a.method == m)].iloc[0]
                y0, y1 = row.composite_indist, row.composite_atlas
                ref = a[(a.model == KEY[mod]) & (a.method == "diffmeans")].composite_indist.iloc[0]
            xx = xs + (j - 1) * 0.24
            ax.plot([xx, xx], [y0, y1], color=STY[m]["color"], lw=1.0)
            ax.plot([xx], [y0], marker=STY[m]["marker"], color=STY[m]["color"], ms=3.5)
            ax.plot([xx], [y1], marker=STY[m]["marker"], color=STY[m]["color"], mfc="white", ms=3.5)
        ax.plot([xs - 0.42, xs + 0.42], [ref, ref], color=COL["diffmeans"], lw=1.3)
        ticks.append(xs)
        xs += 1
    ax.set_xticks(ticks)
    ax.set_xticklabels(["scGPT\nL7", "GF\nL5", "TF\nL7", "UCE\nL22"])
    ax.set_ylim(0, 0.75)
    ax.set_xlim(-0.55, 3.55)
    ax.grid(axis="x", visible=False)
    ax.set_ylabel("Composite, hmean(E, S, V)")
    ax.set_title("Other models (244k)")
    panel(ax, "F")
    hs = [Line2D([], [], color=COL["diffmeans"], lw=1.3, label="Diff-of-means (reference)"),
          Line2D([], [], color=COL["pca"], marker="s", label="PCA"), Line2D([], [], color=COL["ica"], marker="^", label="ICA"),
          Line2D([], [], color=COL["sae"], marker="D", label="SAE (2,048; mean of 5 seeds)"),
          Line2D([], [], **WS["sae_w8192"]), Line2D([], [], **WS["sae_x16384"]),
          Line2D([], [], color=MUTED, ls="-", marker="o", label="C–E: layer 7;  F: in-distribution"),
          Line2D([], [], color=MUTED, ls="--", marker="o", mfc="white", label="C–E: layer 9;  F: atlas-244k")]
    fig.legend(handles=hs, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(bottom=0.2, wspace=0.42, hspace=0.62, left=0.085, right=0.995, top=0.94)
    save(fig, OUT + "app_atlas_scale.pdf")


# ---------------------------------------------------------------- 7. transfer + 106-donor replication
def fig_transfer_replication():
    AB = {"scGPT": "scGPT", "Geneformer": "GF", "TranscriptFormer": "TF", "UCE": "UCE"}
    fig = plt.figure(figsize=(TEXTWIDTH, 4.9))
    gs1 = fig.add_gridspec(1, 4, wspace=0.12, left=0.17, right=0.995, top=0.955, bottom=0.67)
    gs2 = fig.add_gridspec(1, 4, wspace=0.12, left=0.17, right=0.995, top=0.47, bottom=0.115)
    # top row: transfer (E zero-shot and oracle) per model
    tr = pd.read_csv(R + "all_models_extra_transfer.csv")
    tr = tr[tr.tier.isin([1, 3])]
    sub = [("tcell_indep", "blood", "Sz 16 h"), ("tcell_soskic", "16h", "So 16 h"), ("tcell_soskic", "40h", "So 40 h"),
           ("tcell_soskic", "5d", "So 5 d")]
    sz = pd.read_csv(R + "transfer_szabo.csv")
    sz = sz[(sz.layer == 9) & (sz.subset == "blood")]
    sk = scgpt_soskic_transfer()
    tmeth = {"scGPT": ["diffmeans", "sae:combo10"], "Geneformer": ["diffmeans", "sae:clamp10"], "TranscriptFormer": ["diffmeans", "sae:combo10"],
             "UCE": ["diffmeans", "sae:combo10"]}
    TC = {"diffmeans": COL["diffmeans"], "sae:combo10": COL["sae"], "sae:clamp10": "#b87a00"}
    tl = {"scGPT": "scGPT, L9", "Geneformer": "GF, L5", "TranscriptFormer": "TF, L7", "UCE": "UCE, L22"}
    axs = [fig.add_subplot(gs1[0, i]) for i in range(4)]
    for ax, mod, L in zip(axs, MODELS, "ABCD"):
        for j, m in enumerate(tmeth[mod]):
            z, o = [], []
            for ds, ss, _ in sub:
                if mod == "scGPT" and ds == "tcell_indep":
                    row = sz[sz.method == m]
                    z.append(row.E.iloc[0]); o.append(row.E_oracle.iloc[0])
                elif mod == "scGPT":
                    row = sk[(sk.subset == ss) & (sk.method == m)]
                    z.append(row.E_zero.iloc[0]); o.append(row.E_oracle.iloc[0])
                else:
                    row = tr[(tr.model == KEY[mod]) & (tr.dataset == ds) & (tr.subset == ss) & (tr.method == m)]
                    z.append(row.E_zero.iloc[0]); o.append(row.E_oracle.iloc[0])
            xs = np.arange(4) + (j - 0.5) * 0.36
            ax.bar(xs, np.clip(o, 0, None), width=0.32, color="white", edgecolor=TC[m], lw=0.8, zorder=2)
            ax.bar(xs, z, width=0.32, color=TC[m], edgecolor=TC[m], lw=0.8, zorder=3)
        ax.set_xticks(range(4))
        ax.set_xticklabels([s_[2] for s_ in sub], rotation=40, ha="right", rotation_mode="anchor")
        ax.set_ylim(0, 1.0)
        ax.set_title(tl[mod])
        ax.grid(axis="x", visible=False)
        if mod != "scGPT":
            ax.tick_params(labelleft=False)
        panel(ax, L)
    axs[0].set_ylabel("Effectiveness E on\nindependent data")
    hs = [Patch(fc=COL["diffmeans"], ec=COL["diffmeans"], label="Diff-of-means, zero-shot"), Patch(fc=COL["sae"], ec=COL["sae"], label="SAE top-10, zero-shot"),
          Patch(fc="#b87a00", ec="#b87a00", label="SAE clamp-10, zero-shot (GF)"), Patch(fc="white", ec=MUTED, label="Strength re-tuned on target (oracle)")]
    fig.legend(handles=hs, loc="center", ncol=4, bbox_to_anchor=(0.58, 0.555), columnspacing=0.9, handlelength=1.2)
    # bottom row: 106-donor replication with donor-bootstrap CI
    meth = ["diffmeans", "pca:combo10", "ica:combo10", "sae:combo10", "pca:top1", "ica:top1", "sae:top1", "probe", "random"]
    lay = {"scGPT": [7, 9], "Geneformer": [5, 8], "TranscriptFormer": [3, 7], "UCE": [16, 22]}
    ex = pd.read_csv(R + "all_models_extra_soskic.csv")
    s3 = pd.read_csv(R + "soskic5d_scgpt_tier3_by_layer.csv")
    axs2 = [fig.add_subplot(gs2[0, i]) for i in range(4)]
    for ax, mod, L in zip(axs2, MODELS, "EFGH"):
        b = pd.read_csv(R + f"soskic5d_{KEY[mod]}_tier1_bootstrap_bydonor.csv")
        for j, layer in enumerate(lay[mod]):
            x = b[b.layer == layer].set_index("method").reindex(meth)
            ys = np.arange(len(meth)) + (j - 0.5) * 0.36
            lo = (x.composite - x.composite_lo).clip(lower=0).fillna(0)
            hi = (x.composite_hi - x.composite).clip(lower=0).fillna(0)
            cols = [STY[m]["color"] for m in meth]
            ax.barh(ys, x.composite, height=0.32, color=cols if j == 1 else "white", edgecolor=cols, lw=0.7, zorder=2)
            ax.errorbar(x.composite, ys, xerr=[lo, hi], fmt="none", ecolor=INK, elinewidth=0.7, capsize=1.2, zorder=4)
            # SAE clamp-10 (tier 3): point estimate, mean of 5 seeds; no donor bootstrap shown
            if mod == "scGPT":
                c10 = s3[(s3.layer == layer) & (s3.method == "sae:clamp10")].composite.iloc[0]
            else:
                c10 = ex[(ex.model == KEY[mod]) & (ex.layer == layer) & (ex.method == "sae:clamp10")].composite.iloc[0]
            ax.barh([len(meth) + (j - 0.5) * 0.36], [c10], height=0.32, color="#b87a00" if j == 1 else "white", edgecolor="#b87a00", lw=0.7, zorder=2)
        ax.set_yticks(range(len(meth) + 1))
        ax.set_yticklabels([SHORT[m] for m in meth] + ["SAE clamp-10"] if mod == "scGPT" else [])
        ax.set_ylim(len(meth) + 0.6, -0.6)
        ax.set_xlim(0, 0.85)
        ax.set_xticks([0, 0.25, 0.5, 0.75])
        ax.grid(axis="y", visible=False)
        ax.set_title(f"{AB[mod]}, L{lay[mod][0]} / L{lay[mod][1]}")
        ax.set_xlabel("Composite (106 donors)")
        panel(ax, L)
    hs = [Patch(fc="white", ec=MUTED, label="First layer listed"), Patch(fc=MUTED, ec=MUTED, label="Second layer listed"),
          Line2D([], [], color=INK, lw=0.7, label="95% donor-bootstrap interval (tier 1 rows)")]
    fig.legend(handles=hs, loc="lower center", ncol=3, bbox_to_anchor=(0.58, 0.0))
    save(fig, OUT + "app_transfer_replication.pdf")


# ---------------------------------------------------------------- 8. PBMC per cell type
def fig_pbmc_celltype():
    meth = ["diffmeans", "pca:combo10", "ica:combo10", "sae:combo10", "pca:top1", "ica:top1", "sae:top1", "probe", "random"]
    ct = ["B cells", "CD14+ Monocytes", "CD4 T cells", "CD8 T cells", "Dendritic cells", "FCGR3A+ Monocytes", "NK cells"]
    ctl = ["B", "CD14 mono", "CD4 T", "CD8 T", "DC", "FCGR3A mono", "NK"]
    s = pd.read_csv(R + "pbmc_scgpt_per_celltype.csv").groupby(["method", "cell_type"]).E.mean().unstack()
    g = pd.read_csv(R + "geneformer_extra_pbmc_per_celltype.csv")
    g = g[(g.layer == 8) & (g.tier == 1)].groupby(["method", "cell_type"]).E.mean().unstack()
    t = pd.read_csv(R + "transcriptformer_extra_pbmc_per_celltype.csv")
    t = t[t.layer == 7].groupby(["method", "cell_type"]).E.mean().unstack()
    u = pd.read_csv(R + "uce_extra_pbmc_per_celltype.csv")
    u = u[u.layer == 22].groupby(["method", "cell_type"]).E.mean().unstack()
    mats = [("scGPT, layer 11", s), ("Geneformer, layer 8", g), ("TranscriptFormer, layer 7", t), ("UCE, layer 22", u)]
    fig, axs = plt.subplots(2, 2, figsize=(TEXTWIDTH, 4.75))
    for ax, (ttl, m), L in zip(axs.ravel(), mats, "ABCD"):
        M = m.reindex(index=meth, columns=ct)
        im = ax.imshow(np.ma.masked_invalid(M.values), cmap=DIV, vmin=-1, vmax=1, aspect="auto")
        ax.set_facecolor("#dcdcdc")
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                v = M.values[i, j]
                ax.text(j, i, "n/a" if np.isnan(v) else f"{v:.2f}", ha="center", va="center", fontsize=5.3,
                        color=MUTED if np.isnan(v) else INK)
        ax.set_xticks(range(len(ct)))
        ax.set_xticklabels(ctl, rotation=40, ha="right", rotation_mode="anchor")
        ax.set_yticks(range(len(meth)))
        ax.set_yticklabels([SHORT[x] for x in meth] if L in "AC" else [])
        ax.grid(False)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(ttl)
        panel(ax, L, dx=-0.3 if L in "AC" else -0.02)
    fig.subplots_adjust(left=0.16, right=0.9, top=0.95, bottom=0.12, wspace=0.06, hspace=0.42)
    cax = fig.add_axes([0.915, 0.3, 0.014, 0.4])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Per-cell-type effectiveness E\n(energy-distance reduction)")
    cb.outline.set_visible(False)
    save(fig, OUT + "app_pbmc_celltype.pdf")


# ---------------------------------------------------------------- 9. annotation analyses
def fig_annotation():
    AC = {"PCA": COL["pca"], "ICA": COL["ica"], "SAE": COL["sae"], "Random": COL["random"], "Random (cov.)": "#c4c4c4"}
    XT = ["scGPT", "GF", "TF", "UCE"]
    fig, axs = plt.subplots(2, 3, figsize=(TEXTWIDTH, 3.9))

    def bars(ax, table, ylabel, ylim, title, letter, errs=None):
        n = len(table.columns)
        w = 0.8 / n
        for j, c in enumerate(table.columns):
            xs = np.arange(len(table)) + (j - (n - 1) / 2) * w
            ax.bar(xs, table[c].values, width=w * 0.92, color=AC[c], zorder=3)
            if errs is not None and c in errs[0]:
                ax.vlines(xs, errs[0][c].values, errs[1][c].values, color=INK, lw=0.7, zorder=4)
        ax.set_xticks(range(len(table)))
        ax.set_xticklabels(XT)
        ax.set_ylabel(ylabel)
        ax.set_ylim(*ylim)
        ax.set_title(title)
        ax.grid(axis="x", visible=False)
        panel(ax, letter, dx=-0.14)

    # A: ChIP link fraction (mean over layers; whiskers = range over layers)
    c = pd.read_csv("results/chipseq/cross_model_summary.csv")
    mp = {"pca": "PCA", "ica": "ICA", "sae": "SAE"}
    A, lo, hi = {}, {}, {}
    for k, v in mp.items():
        g = c[c.method == k].groupby("model").frac_chip_link
        A[v], lo[v], hi[v] = g.mean(), g.min(), g.max()
    r = c.drop_duplicates(["model", "layer"])
    for name, col in [("Random", "random_frac_chip_link_iso256"), ("Random (cov.)", "random_frac_chip_link_cov256")]:
        g = r.groupby("model")[col]
        A[name], lo[name], hi[name] = g.mean(), g.min(), g.max()
    A, lo, hi = (pd.DataFrame(x).reindex(MODELS) for x in (A, lo, hi))
    bars(axs[0, 0], A, "Fraction with ≥1 ChIP-seq link", (0, 1.08), "ChIP-seq target sets", "A", errs=(lo, hi))
    # B, C: Katko multiome
    m = pd.read_csv("results/multiome/cross_model_summary.csv")
    mm = {"PCA": "PCA", "ICA": "ICA", "SAE": "SAE", "random": "Random", "random_cov": "Random (cov.)"}
    m = m[m.method.isin(mm)].assign(g=lambda x: x.method.map(mm))
    B = m.groupby(["model", "g"]).c2_motif_frac_maxT_q05.mean().unstack().reindex(MODELS)[list(AC)]
    bars(axs[0, 1], B, "Fraction with ≥1 motif link", (0, 1.08), "Katko multiome: links", "B")
    C = m.groupby(["model", "g"]).c2_motif_maxrho_median.mean().unstack().reindex(MODELS)[list(AC)]
    bars(axs[0, 2], C, r"Median max $|\rho|$ with motifs", (0, 0.26), "Katko multiome: effect size", "C")
    # D, E: 10x PBMC multiome
    p = pd.read_csv("results/multiome/pbmc10x_cross_model_summary.csv")
    p = p[p.model.isin(MODELS)]
    pm = {"pca": "PCA", "ica": "ICA", "sae": "SAE", "random256_iso": "Random", "random256_cellcov": "Random (cov.)"}
    p = p[p.method.isin(pm)].assign(g=lambda x: x.method.map(pm))
    D = p.groupby(["model", "g"]).tf_frac_maxT_p05.mean().unstack().reindex(MODELS)[list(AC)]
    bars(axs[1, 0], D, "Fraction with ≥1 TF-motif link", (0, 1.08), "10x PBMC multiome: links", "D")
    E = p.groupby(["model", "g"]).tf_maxrho_median.mean().unstack().reindex(MODELS)[list(AC)]
    bars(axs[1, 1], E, r"Median max $|\rho|$, within cell type", (0, 0.13), "10x PBMC multiome: effect size", "E")
    # F: gene-set enrichment pass rate, pretrained vs untrained network (SAE seed 0)
    k = pd.read_csv(R + "all_models_extra_controls.csv")
    ax = axs[1, 2]
    pre = k[(k.control == "random-init check (pretrained)") & (k.method == "sae_s0")].set_index("model").frac_enriched.copy()
    rnd = k[(k.control == "random-init check (random init)") & (k.method == "sae_s0")].set_index("model").frac_enriched.copy()
    # scGPT (layer 7) is not in that table: same computation as scripts/18_extra_tables.py, from the fitted dictionaries
    for run, ser in (("tcell_scgpt", pre), ("tcell_scgpt_rand", rnd)):
        ft = pd.read_parquet(f"results/dicts/{run}/L7_token/sae_s0.features.parquet")
        ft = ft[ft["alive"]]
        ser.loc["scgpt"] = float((ft["n_sets_sig"] > 0).mean())
    order = [KEY[x] for x in MODELS]
    xs = np.arange(4)
    ax.bar(xs - 0.2, pre.reindex(order).values, width=0.37, color=COL["sae"], zorder=3)
    ax.bar(xs + 0.2, rnd.reindex(order).values, width=0.37, color="white", edgecolor=COL["sae"], lw=0.9, hatch="////", zorder=3)
    ax.set_xticks(xs)
    ax.set_xticklabels(XT)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Fraction of SAE features enriched")
    ax.set_title("Gene-set enrichment")
    ax.grid(axis="x", visible=False)
    panel(ax, "F", dx=-0.14)
    hs = [Patch(fc=v, label=k_) for k_, v in AC.items()] + [Patch(fc=COL["sae"], label="F: pretrained network"),
                                                            Patch(fc="white", ec=COL["sae"], hatch="////", label="F: untrained network")]
    fig.legend(handles=hs, loc="lower center", ncol=7, bbox_to_anchor=(0.5, -0.01), columnspacing=0.9, handlelength=1.1)
    fig.subplots_adjust(bottom=0.14, wspace=0.5, hspace=0.5, left=0.085, right=0.995, top=0.94)
    save(fig, OUT + "app_annotation.pdf")
    print("panel F pretrained:", pre.round(3).to_dict(), "untrained:", rnd.round(3).to_dict())


# ---------------------------------------------------------------- 10. program-linked features
def fig_program_features():
    files = {"scGPT": "tcell_scgpt_program_features_summary.csv", "Geneformer": "tcell_geneformer_program_features_summary.csv",
             "TranscriptFormer": "tcell_transcriptformer_native_program_features_summary.csv", "UCE": "tcell_uce_program_features_summary.csv"}
    PS = {"pca": dict(color=COL["pca"], marker="s", label="PCA"), "ica": dict(color=COL["ica"], marker="^", label="ICA"),
          "sae": dict(color=COL["sae"], marker="D", label="SAE (seed 0)")}
    rows = [("frac_on_z_gt2", "Programs with\non-target z > 2", (0, 1.0)), ("mean_on_z", "Mean on-target z", (-3, 12)),
            ("median_rank", "Median rank of the\ntargeted program", (23, 0))]
    fig, axs = plt.subplots(3, 4, figsize=(TEXTWIDTH, 4.6), sharey="row")
    for c, mod in enumerate(MODELS):
        d = pd.read_csv(R + files[mod])
        layers = sorted(d.layer.unique())
        for r, (col, lab, yl) in enumerate(rows):
            ax = axs[r, c]
            for k, st in PS.items():
                y = d[d.method == k].set_index("layer").reindex(layers)[col]
                ax.plot(range(len(layers)), y.values, **st)
            if col == "mean_on_z":
                ax.axhline(0, color=MUTED, lw=0.6)
            ax.set_xticks(range(len(layers)))
            ax.set_xticklabels(layers)
            ax.set_xlim(-0.3, len(layers) - 0.7)
            ax.set_ylim(*yl)
            if r == 0:
                ax.set_title(mod)
            if r == 2:
                ax.set_xlabel("Steered layer")
            if c == 0:
                ax.set_ylabel(lab)
            panel(ax, "ABCDEFGHIJKL"[r * 4 + c])
    fig.legend(handles=[Line2D([], [], **st) for st in PS.values()], loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(bottom=0.135, wspace=0.12, hspace=0.34, left=0.105, right=0.995, top=0.95)
    save(fig, OUT + "app_program_features.pdf")


def _label(n):
    if ":" not in n:
        return n
    a, k = n.split(":", 1)
    return "random" if a.startswith("random") else f"{a.split('_s')[0]}:{k}"


def scgpt_soskic_transfer():
    """Zero-shot / oracle E of Cano-Gamez scGPT layer-9 directions on each Soskic timepoint
    (same logic as transfer() in scripts/18_extra_tables.py)."""
    out = []
    for sub in ("16h", "40h", "5d"):
        f = f"results/eval/tcell_soskic_scgpt/L9_token_{sub}_tier1_all.parquet"
        d = pd.read_parquet(f).reset_index(drop=True)
        d["method"] = d["name"].map(_label)
        z = pd.read_parquet(f.replace("_all", "_selected"))
        z["method"] = z["name"].map(_label)
        zero = z.groupby("method")[["E", "V", "alpha"]].mean().add_suffix("_zero")
        b = d.loc[d.groupby("name")["ed_reduction"].idxmax()]
        orc = b.groupby("method")[["ed_reduction", "alpha"]].mean()
        orc.columns = ["E_oracle", "alpha_oracle"]
        out.append(zero.join(orc).reset_index().assign(subset=sub))
    return pd.concat(out, ignore_index=True)


FIGS = {"scgpt_by_layer": fig_scgpt_by_layer, "dose_response": fig_dose_response, "sae_interventions": fig_sae_interventions,
        "models_by_layer": fig_models_by_layer, "sae_architectures": fig_sae_architectures, "atlas_scale": fig_atlas,
        "transfer_replication": fig_transfer_replication, "pbmc_celltype": fig_pbmc_celltype, "annotation": fig_annotation,
        "program_features": fig_program_features}

if __name__ == "__main__":
    for name in (sys.argv[1:] or FIGS):
        FIGS[name]()
        print("wrote", OUT + "app_" + name + ".pdf")
