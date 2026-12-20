"""Multiome aim, stage E (light CPU): figures + a text digest of the numbers used in docs/multiome_annotation.md.
Reads the tables written by 07_multiome_link.py. Figures -> results/multiome/figs/ (PNG + PDF).
"""
import argparse
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

p = argparse.ArgumentParser()
p.add_argument("--layer", type=int, default=7)
p.add_argument("--root", default="results")
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--out_tag", default=None, help="output dir = results/multiome/<out_tag>_L<layer>; default: "
               "L<layer> for --run tcell_scgpt (original scGPT paths), <run>_L<layer> for any other run")
a = p.parse_args()
tag = a.out_tag if a.out_tag is not None else ("" if a.run == "tcell_scgpt" else a.run)
pre = f"{tag}_" if tag else ""
src = f"{a.root}/multiome/{pre}L{a.layer}"
MODEL = {"tcell_scgpt": "scGPT", "tcell_geneformer": "Geneformer", "tcell_transcriptformer": "TranscriptFormer",
         "tcell_uce": "UCE"}.get(a.run, a.run)
TRAIN = "Soskic 2022" if a.run.startswith("soskic") else "Cano-Gamez"  # dataset the dictionaries were fit on (figure text only)
figs = f"{a.root}/multiome/figs"
os.makedirs(figs, exist_ok=True)

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
FAM = {"unsupervised linear": "#257de0", "SAE": "#f47230", "supervised": "#00b894", "random control": "#8a8a8a"}
FAMILY = {"pca": "unsupervised linear", "ica": "unsupervised linear", "diffmeans": "supervised", "probe": "supervised",
          "random": "random control", "random_cov": "random control", **{f"sae_s{i}": "SAE" for i in range(5)}}
LABEL = {"pca": "PCA", "ica": "ICA", "diffmeans": "diff-means", "probe": "probe", "random": "random",
         "random_cov": "random (cov)", **{f"sae_s{i}": f"SAE s{i}" for i in range(5)}}
ORDER = ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["diffmeans", "probe", "random", "random_cov"]
DIV = LinearSegmentedColormap.from_list("div", ["#0f4a96", "#257de0", "#efefef", "#ec4647", "#9c1f20"])
plt.rcParams.update({"font.size": 8, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 9, "axes.titleweight": "bold", "pdf.fonttype": 42, "figure.dpi": 150})


def save(fig, name):
    fig.savefig(f"{figs}/{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{figs}/{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print("fig", f"{figs}/{name}.png")


ms = pd.read_csv(f"{src}/method_summary.csv").set_index("dict")
tl = pd.read_csv(f"{src}/top_feature_links.csv")
tt = pd.read_csv(f"{src}/top_feature_timecourse.csv")
ttf = pd.read_csv(f"{src}/top_feature_top_tfs.csv")
meta = json.load(open(f"{src}/link_meta.json"))
order = [d for d in ORDER if d in ms.index]
N = meta["n_nuclei"]
L = a.layer

# ------------------------------------------------------------------ Fig 1: heatmap top feature x focus regulons / motifs
COLS = ["NFKB1", "RELA", "REL", "NFKB", "NFATC1", "NFATC2", "JUN", "FOS", "JUNB", "AP1", "BATF", "IRF4", "MYC", "STAT5A",
        "STAT5B", "EGR1", "EGR2", "EGR3", "NR4A1", "FOXO1", "KLF2", "TCF7", "LEF1"]
for kind, val, title in (("tf", "rho_within_signed", "CollecTRI regulon accessibility (ATAC gene activity)"),
                         ("tf", "rho_within_rna_score_signed", "reference: the same regulon scores from paired snRNA expression"),
                         ("motif", "rho_within_signed", "chromVAR-style motif deviation z (JASPAR 2024)")):
    d = tl[(tl.kind == kind) & (tl["rank"] == 0)].copy()
    if d.empty:
        continue
    if kind == "motif":
        d["key"] = d["name"].str.split("|").str[0]
        # display only: one JASPAR matrix per TF name (the one with the larger mean |rho| over rows); all are in the csv
        best = d.assign(a=d[val].abs()).groupby(["key", "name"])["a"].mean().reset_index().sort_values("a").groupby("key").tail(1)
        d = d[d["name"].isin(best["name"])].copy()
        d["col"] = d["name"].str.replace("|", "\n", regex=False)
        firstpos = lambda k: min([COLS.index(x) for x in k.split("::") if x in COLS] or [99])
        cols = sorted(d["col"].unique(), key=lambda c: (firstpos(c.split("\n")[0]), c))
    else:
        d["col"] = d["name"]
        cols = [c for c in COLS if c in set(d["col"])]
    rows = [r for r in order if r in set(d["dict"])]
    M = d.pivot_table(index="dict", columns="col", values=val).reindex(index=rows, columns=cols)
    Q = d.pivot_table(index="dict", columns="col", values="q").reindex(index=rows, columns=cols)
    vmax = max(0.1, float(np.nanmax(np.abs(M.values))))
    fig, ax = plt.subplots(figsize=(0.42 * len(cols) + 2.2, 0.36 * len(rows) + (2.0 if kind == "motif" else 1.5)))
    im = ax.imshow(M.values, cmap=DIV, vmin=-vmax, vmax=vmax, aspect="auto")
    for i in range(len(rows)):
        for j in range(len(cols)):
            v = M.values[i, j]
            if np.isfinite(v):
                sig = val == "rho_within_signed" and Q.values[i, j] < 0.05
                ax.text(j, i, f"{v:.2f}".replace("0.", ".") + ("*" if sig else ""), ha="center", va="center", fontsize=5.5,
                        color="white" if abs(v) > 0.6 * vmax else INK)
    ax.set_xticks(range(len(cols)), cols, rotation=90, fontsize=6 if kind == "motif" else 7)
    info = tt[tt["rank"] == 0].set_index("dict")
    ax.set_yticks(range(len(rows)), [f"{LABEL[r]}  f{int(info.loc[r, 'feature'])} ({'+' if info.loc[r, 'sign'] > 0 else '−'})" for r in rows])
    ax.set_xticks(np.arange(-.5, len(cols)), minor=True)
    ax.set_yticks(np.arange(-.5, len(rows)), minor=True)
    ax.grid(which="minor", color="white", lw=1.5)
    ax.tick_params(which="both", length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cb.set_label("within-stratum Spearman ρ\n(feature oriented towards 'activated')", fontsize=7)
    cb.outline.set_visible(False)
    ax.set_title(f"Top activation feature per dictionary ({MODEL} L{L}) vs {title}\n"
                 f"Katko multiome, n = {N:,} nuclei, strata = timepoint × donor"
                 + ("; * BH q < 0.05" if val == "rho_within_signed" else "") +
                 f"; (+/−) = sign of the feature on {TRAIN}"
                 + ("; one JASPAR matrix shown per TF name" if kind == "motif" else ""), fontsize=7.5, loc="left", fontweight="normal")
    save(fig, f"{pre}L{L}_heatmap_top_features_{kind}" + ("_rnaref" if "rna" in val else ""))

# ------------------------------------------------------------------ Fig 2: per-method summary (C2)
kinds = [k for k in ("tf", "motif") if f"{k}_frac_sig" in ms.columns]
for k in kinds:
    fig, axes = plt.subplots(1, 4, figsize=(15, 2.9))
    x = np.arange(len(order))
    col = [FAM[FAMILY[d]] for d in order]
    lab = [LABEL[d] for d in order]
    nm = "TF regulon" if k == "tf" else "motif"
    panels = [
        (f"{k}_frac_sig", f"Features with ≥1 {nm} link\n(BH q < 0.05, within strata)", "fraction of alive features"),
        (f"{k}_frac_maxT_q05", "… surviving per-feature max-T permutation\n(BH q < 0.05 over features)", "fraction of alive features"),
        (f"{k}_maxrho_median", "Strongest link per feature: max |ρ within|\n(median, IQR; tick = permutation null 95%)", "max |ρ within|"),
        (f"{k}_frac_scores_linked_median", f"Share of all {nm}s linked per feature\n(median, linked features; lower = more specific)", f"fraction of {int(ms[f'{k}_n_tested'].iloc[0])} {nm}s"),
    ]
    for ax, (c, title, yl) in zip(axes, panels):
        v = ms.loc[order, c].values
        ax.bar(x, v, width=0.62, color=col, edgecolor="white", linewidth=1)
        if c.endswith("maxrho_median"):
            lo, hi = ms.loc[order, f"{k}_maxrho_q25"].values, ms.loc[order, f"{k}_maxrho_q75"].values
            ax.vlines(x, lo, hi, color=INK, lw=1)
            ax.scatter(x, ms.loc[order, f"{k}_null95_max_abs_rho"].values, marker="_", s=120, color=INK, zorder=3, lw=1.5)
        for xi, vi, d in zip(x, v, order):
            if np.isfinite(vi):
                ax.text(xi, vi, f"{vi:.2f}", ha="center", va="bottom", fontsize=6, color=INK)
        ax.set_xticks(x, lab, rotation=60, ha="right")
        ax.set_title(title, fontsize=7.5, loc="left", fontweight="normal")
        ax.set_ylabel(yl)
        ax.set_ylim(bottom=0)
        ax.yaxis.grid(True, color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    axes[0].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in FAM.values()], labels=list(FAM), frameon=False,
                   fontsize=6.5, loc="lower left", bbox_to_anchor=(0, 1.22), ncol=4)
    fig.suptitle(f"Chromatin ({nm}) links of {MODEL} L{L} dictionary features — Katko multiome, n = {N:,} nuclei; "
                 f"alive features per dictionary: " + ", ".join(f"{LABEL[d]} {int(ms.loc[d, 'n_alive_katko'])}" for d in order),
                 fontsize=7, x=0.01, ha="left", y=1.16)
    fig.subplots_adjust(wspace=0.36)
    save(fig, f"{pre}L{L}_method_summary_{k}")

# ------------------------------------------------------------------ Fig 3: time course of the top feature (C3)
hours = [0, 2.5, 5, 15]
tps = ["0h", "2.5h", "5h", "15h"]
t0 = tt[(tt["rank"] == 0) & (~tt["dead_in_katko"].astype(bool))].set_index("dict")
panels = [("PCA", ["pca"]), ("ICA", ["ica"]), ("SAE (5 seeds)", [f"sae_s{i}" for i in range(5)]), ("diff-means", ["diffmeans"]),
          ("probe", ["probe"]), ("random", ["random"]), ("random (cov)", ["random_cov"])]
panels = [(n, [d for d in ds if d in t0.index]) for n, ds in panels]
panels = [(n, ds) for n, ds in panels if ds]
fig, axes = plt.subplots(1, len(panels), figsize=(2.1 * len(panels), 2.6), sharey=False)
donors = sorted({c.split("_")[-1] for c in tt.columns if c.startswith("z_0h_")})
for ax, (n, ds) in zip(np.atleast_1d(axes), panels):
    c = FAM[FAMILY[ds[0]]]
    for d in ds:
        r = t0.loc[d]
        if len(ds) == 1:
            for dn in donors:
                ax.plot(hours, [r[f"z_{t}_{dn}"] for t in tps], color=c, lw=0.8, alpha=0.45)
        ax.plot(hours, [r[f"z_{t}"] for t in tps], color=c, lw=2, marker="o", ms=4, mec="white", mew=0.8)
    ax.axhline(0, color=AXIS, lw=0.8)
    aus = [t0.loc[d, "auroc_15h"] for d in ds]
    au = f"{aus[0]:.2f}" if len(aus) == 1 else f"{min(aus):.2f}–{max(aus):.2f}"
    ax.set_title(f"{n}\nAUROC 15h vs 0h: {au}", fontsize=7, loc="left", fontweight="normal")
    ax.set_xticks(hours, ["0", "2.5", "5", "15"])
    ax.set_xlabel("hours anti-CD3/CD28")
    ax.yaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
np.atleast_1d(axes)[0].set_ylabel("mean activity, sign-adjusted\n(z vs 0 h nuclei)")
fig.suptitle(f"Top {TRAIN} activation feature of each dictionary ({MODEL} L{L}) over the Katko time course — thick: all nuclei "
             f"(n = {N:,}); thin: the 4 donors; positive = towards 'activated' as defined on {TRAIN} day 5",
             fontsize=7, x=0.01, ha="left", y=1.04)
fig.subplots_adjust(wspace=0.38)
save(fig, f"{pre}L{L}_timecourse_top_features")

# ------------------------------------------------------------------ digest
pd.set_option("display.width", 250, "display.max_columns", 60, "display.max_colwidth", 200)
print("\n=== C2 per-method summary")
for k in kinds:
    c = [f"{k}_frac_sig", f"{k}_frac_sig_adj", f"{k}_frac_sig_r10", f"{k}_frac_maxT_p05", f"{k}_frac_maxT_q05", f"{k}_maxrho_q25",
         f"{k}_maxrho_median", f"{k}_maxrho_q75", f"{k}_maxrho_median_adj", f"{k}_null95_max_abs_rho", f"{k}_n_linked_median",
         f"{k}_frac_scores_linked_median", f"{k}_n_linked_median_adj", f"{k}_n_linked_r10_median", f"{k}_n_tested"]
    print(ms.loc[order, ["K", "n_alive_katko"] + c].round(3).to_string())
print("\n=== C4 program-profile agreement")
print(ms.loc[order, [c for c in ms.columns if c.startswith("prof_")]].round(3).T.to_string())
print("\n=== C3 top-feature transfer")
c = ["feature", "sign", "auroc_train_cg", "auroc_2.5h", "auroc_5h", "auroc_15h", "auroc_15h_donor_min", "auroc_15h_donor_max",
     "z_2.5h", "z_5h", "z_15h", "monotonic_up", "monotonic_down", "monotonic_up_all_donors", "cg_top_genes_mean_ga_pct", "cg_top_genes_n_in_ga"]
print(tt[tt["rank"] == 0].set_index("dict").loc[order, c].round(3).to_string())
print("\n all top-10 features: mean AUROC 15h and fraction > 0.5 per dict")
g = tt[~tt["dead_in_katko"].astype(bool)].groupby("dict")
print(pd.DataFrame(dict(n=g.size(), auroc15_median=g["auroc_15h"].median(), frac_gt_half=g["auroc_15h"].apply(lambda s: (s > .5).mean()),
                        frac_gt_07=g["auroc_15h"].apply(lambda s: (s > .7).mean()), ga_pct_mean=g["cg_top_genes_mean_ga_pct"].mean())).loc[order].round(3).to_string())
print("\n=== C1 top feature: strongest regulon / motif links (sign-adjusted rho_within)")
print(ttf[ttf["rank"] == 0].set_index(["dict", "kind"])[["feature", "sign", "top_pos", "top_neg", "n_sig", "n_sig_adj", "n_tested", "p_maxT"]].to_string())
print("\n=== C1 focus TFs, top feature (rank 0)")
for k in tl.kind.unique():
    d = tl[(tl.kind == k) & (tl["rank"] == 0)]
    print(k, "rho_within_signed")
    print(d.pivot_table(index="name", columns="dict", values="rho_within_signed").reindex(columns=order).round(3).to_string())
    print(k, "rank among all scores of this kind (1 = most positive), of", int(d.n_kind.iloc[0]))
    print(d.pivot_table(index="name", columns="dict", values="rank_among_kind").reindex(columns=order).to_string())
    exp = d.assign(ok=np.where(d.group == "activation", d.rho_within_signed > 0, d.rho_within_signed < 0),
                   oksig=np.where(d.group == "activation", d.rho_within_signed > 0, d.rho_within_signed < 0) & (d.q < 0.05))
    print(k, "fraction of focus scores with the expected sign (activation TF +, resting TF -) / expected sign and q<0.05")
    print(exp.groupby(["dict", "group"])[["ok", "oksig"]].mean().unstack().reindex(order).round(2).to_string())
    # over all top-10 features
    d = tl[tl.kind == k]
    exp = d.assign(ok=np.where(d.group == "activation", d.rho_within_signed > 0, d.rho_within_signed < 0))
    print(k, "same, all selected top features (up to 10 per dictionary)")
    print(exp.groupby(["dict", "group"])["ok"].mean().unstack().reindex(order).round(2).to_string())
