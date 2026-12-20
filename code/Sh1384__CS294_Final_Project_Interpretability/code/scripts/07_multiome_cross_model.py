"""Multiome aim, cross-model comparison (light CPU). Reads the per-model outputs of 07_multiome_{extract,link,checks}.py
and writes
  results/multiome/cross_model_summary.csv      one row per model x dictionary (C1-C4 summary numbers)
  results/multiome/figs/cross_model_summary.{png,pdf}
The scGPT rows come from the existing results/multiome/L7/ outputs (nothing there is modified).
"""
import argparse
import json
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--root", default="results")
a = p.parse_args()
base = f"{a.root}/multiome"
RUNS = [("scGPT", "tcell_scgpt", 7, "L7"), ("Geneformer", "tcell_geneformer", 8, "tcell_geneformer_L8"),
        ("TranscriptFormer", "tcell_transcriptformer", 7, "tcell_transcriptformer_L7"), ("UCE", "tcell_uce", 16, "tcell_uce_L16")]
ORDER = ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["diffmeans", "probe", "random", "random_cov"]
METHOD = {"pca": "PCA", "ica": "ICA", "diffmeans": "diff-means", "probe": "probe", "random": "random",
          "random_cov": "random_cov", **{f"sae_s{i}": "SAE" for i in range(5)}}
AP1 = re.compile(r"FOS|JUN|BATF|BACH|NFE2|MAF[^A-Z]?|BNC2|ATF3", re.I)  # same AP-1-site family as 07_multiome_checks.py
AP1_CORE = re.compile(r"BATF|FOS|JUN", re.I)

rows = []
for model, run, L, d in RUNS:
    src = f"{base}/{d}"
    if not os.path.exists(f"{src}/method_summary.csv"):
        print("MISSING", src)
        continue
    ms = pd.read_csv(f"{src}/method_summary.csv").set_index("dict")
    tt = pd.read_csv(f"{src}/top_feature_timecourse.csv")
    tt = tt[tt["rank"] == 0].set_index("dict")
    dv = pd.read_csv(f"{src}/check_annotation_diversity.csv").set_index("dict")
    bt = pd.read_csv(f"{src}/check_by_timepoint.csv")
    bt = bt[bt.score.str.startswith("motif BATF")].set_index("dict")
    em = json.load(open(f"{src}/extract_meta.json"))
    lm = json.load(open(f"{src}/link_meta.json"))
    cov = em.get("vocab_coverage") or {}
    if not cov and run == "tcell_scgpt" and os.path.exists(f"{base}/encode_check.json"):  # scGPT: from 07_multiome_encode_check.py
        cov = json.load(open(f"{base}/encode_check.json")).get("scgpt_vocab_coverage", {})
    for name in ORDER:
        if name not in ms.index:
            continue
        m, t = ms.loc[name], tt.loc[name]
        r = dict(model=model, run=run, layer=L, dict=name, method=METHOD[name], n_nuclei=lm["n_nuclei"], n_strata=lm["n_strata"],
                 n_perm=lm["n_perm"], max_len=em["max_len"], median_gene_tokens=em["median_tokens"],
                 vocab_frac_genes=cov.get("frac_genes", np.nan), vocab_frac_counts=cov.get("frac_counts", np.nan),
                 K=int(m["K"]), n_alive=int(m["n_alive_katko"]),
                 top_feature=int(t["feature"]), top_sign=int(t["sign"]), top_dead_in_katko=bool(t["dead_in_katko"]))
        # ---- C1: sign-adjusted motif / regulon links of the top activation feature
        if not r["top_dead_in_katko"]:
            lk = pd.read_parquet(f"{src}/links/{name}.parquet", columns=["feature", "kind", "name", "rho_within", "q"])
            lk = lk[lk.feature == r["top_feature"]]
            for kind, tag in (("motif", "motif"), ("tf", "regulon")):
                k = lk[lk.kind.astype(str) == kind].copy()
                k["name"] = k["name"].astype(str)
                k["s"] = k["rho_within"] * r["top_sign"]
                k = k.sort_values("s", ascending=False).reset_index(drop=True)
                r[f"c1_top_{tag}"] = k.name[0]
                r[f"c1_top_{tag}_rho"] = float(k.s[0])
                r[f"c1_top3_{tag}"] = "; ".join(f"{n} ({v:+.3f})" for n, v in zip(k.name[:3], k.s[:3]))
                r[f"c1_bottom_{tag}"] = f"{k.name.iloc[-1]} ({k.s.iloc[-1]:+.3f})"
                b = k.loc[k.s.abs().idxmax()]
                r[f"c1_strongest_abs_{tag}"] = f"{b['name']} ({b['s']:+.3f})"
                if kind == "motif":
                    base_name = k.name.str.split("|").str[0]
                    isap, iscore = base_name.str.contains(AP1), base_name.str.contains(AP1_CORE)
                    r["c1_top_motif_is_AP1site"] = bool(isap[0])
                    r["c1_top_motif_is_BATF_FOS_JUN"] = bool(iscore[0])
                    r["c1_best_rank_AP1site_motif"] = int(np.where(isap)[0][0]) + 1
                    r["c1_strongest_abs_motif_is_AP1site"] = bool(AP1.search(b["name"].split("|")[0]))
                    x = k[k.name == "BATF|MA1634.2"].iloc[0]
                    r["c1_rho_AP1_BATF_MA1634.2"] = float(x.s)
                    r["c1_q_AP1_BATF_MA1634.2"] = float(x.q)
                    r["c1_rank_AP1_BATF_MA1634.2"] = int(k.index[k.name == "BATF|MA1634.2"][0]) + 1
                    r["c1_n_motifs"] = len(k)
                else:
                    for tf in ("AP1", "NFATC2", "STAT5A", "TCF7"):
                        x = k[k.name == tf]
                        r[f"c1_rho_regulon_{tf}"] = float(x.s.iloc[0]) if len(x) else np.nan
            if name in bt.index:
                for tp in ("0h", "2.5h", "5h", "15h"):
                    r[f"c1_AP1_rho_within_donor_{tp}"] = float(bt.loc[name, f"rho_{tp}"])
        # ---- C2
        for k in ("motif", "tf"):
            for c in ("frac_sig", "frac_maxT_q05", "frac_sig_r10", "maxrho_q25", "maxrho_median", "maxrho_q75",
                      "n_linked_median", "frac_scores_linked_median", "null95_max_abs_rho", "n_tested"):
                r[f"c2_{k}_{c}"] = float(m[f"{k}_{c}"])
        r["c2_frac_best_motif_AP1site"] = float(dv.loc[name, "frac_best_motif_AP1site"])
        r["c2_n_distinct_best_motifs"] = int(dv.loc[name, "n_distinct_best_motifs"])
        r["c2_absrho_AP1_selected_top10_median"] = float(dv.loc[name, "absrho_AP1_selected_top_median"])
        r["c2_absrho_AP1_other_median"] = float(dv.loc[name, "absrho_AP1_other_median"])
        # ---- C3
        if not r["top_dead_in_katko"]:
            for c in ("auroc_2.5h", "auroc_5h", "auroc_15h", "auroc_15h_donor_min", "auroc_15h_donor_max", "z_15h"):
                r[f"c3_{c}"] = float(t[c])
            r["c3_auroc_train_cano_gamez"] = float(t["auroc_train_cg"])
        # ---- C4
        r["c4_prof_cgRNA_vs_ATAC_within_median"] = float(m["prof_cgRNA_vs_ATAC_within_median"])
        r["c4_prof_null_within_median"] = float(m["prof_null_within_median"])
        r["c4_prof_cgRNA_vs_ATAC_pooled_median"] = float(m["prof_cgRNA_vs_ATAC_pooled_median"])
        r["c4_prof_within_frac_pos"] = float(m["prof_within_frac_pos"])
        r["c4_prof_within_wilcoxon_p"] = float(m["prof_within_wilcoxon_p"])
        r["c4_prof_within_n"] = int(m["prof_within_n"])
        r["c4_prof_cgRNA_vs_katkoRNA_within_median"] = float(m["prof_cgRNA_vs_katkoRNA_within_median"])
        r["c4_prof_katkoRNA_vs_ATAC_within_median"] = float(m["prof_katkoRNA_vs_ATAC_within_median"])
        rows.append(r)
df = pd.DataFrame(rows)
df.to_csv(f"{base}/cross_model_summary.csv", index=False)
print("wrote", f"{base}/cross_model_summary.csv", df.shape)

# ------------------------------------------------------------------ figure
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
FAM = {"unsupervised linear": "#257de0", "SAE": "#f47230", "supervised": "#00b894", "random control": "#5f5f5f"}
FAMILY = {"PCA": "unsupervised linear", "ICA": "unsupervised linear", "SAE": "SAE", "diff-means": "supervised",
          "probe": "supervised", "random": "random control", "random_cov": "random control"}
XLAB = {"PCA": "PCA", "ICA": "ICA", "SAE": "SAE\n(5 seeds)", "diff-means": "diff-\nmeans", "probe": "probe",
        "random": "random", "random_cov": "random\n(cov)"}
MORDER = ["PCA", "ICA", "SAE", "diff-means", "probe", "random", "random_cov"]
plt.rcParams.update({"font.size": 8, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "hatch.linewidth": 0.6})
models = [m for m, *_ in RUNS if m in set(df.model)]
fig, axes = plt.subplots(2, len(models), figsize=(3.3 * len(models), 5.6), sharey="row", squeeze=False)
for i, (k, nm) in enumerate((("motif", "TF-motif deviation (793 JASPAR motifs)"), ("tf", "CollecTRI regulon accessibility (390 TFs)"))):
    for j, model in enumerate(models):
        ax = axes[i, j]
        d = df[df.model == model]
        for x, meth in enumerate(MORDER):
            g = d[d.method == meth]
            if g.empty:
                continue
            ctl = FAMILY[meth] == "random control"
            v = float(g[f"c2_{k}_maxrho_median"].mean())
            ax.bar(x, v, width=0.66, color=FAM[FAMILY[meth]], edgecolor="white", linewidth=1,
                   hatch="////" if ctl else None, zorder=2)
            if len(g) > 1:  # SAE: the five seeds as points
                ax.scatter(np.full(len(g), x) + np.linspace(-0.18, 0.18, len(g)), g[f"c2_{k}_maxrho_median"], s=9,
                           color="white", edgecolor=INK, linewidth=0.6, zorder=4)
                top = float(g[f"c2_{k}_maxrho_median"].max())
            elif int(g["n_alive"].iloc[0]) > 1:  # IQR over the features of the dictionary
                lo, hi = float(g[f"c2_{k}_maxrho_q25"].iloc[0]), float(g[f"c2_{k}_maxrho_q75"].iloc[0])
                ax.vlines(x, lo, hi, color=INK, lw=1, zorder=3)
                top = hi
            else:
                top = v
            ax.text(x, top + 0.008, f"{v:.2f}", ha="center", va="bottom", fontsize=6.5, color=INK)
        null = float(d[f"c2_{k}_null95_max_abs_rho"].max())
        ax.axhline(null, color=INK, lw=0.9, ls=(0, (4, 2)), zorder=1)
        ax.set_xticks(range(len(MORDER)), [XLAB[m] for m in MORDER], fontsize=6.5)
        ax.tick_params(axis="x", length=0)
        ax.yaxis.grid(True, color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.set_ylim(bottom=0)
        if i == 0:
            lay = int(d["layer"].iloc[0])
            ax.set_title(f"{model} L{lay}", fontsize=9, fontweight="bold", loc="left")
        if j == 0:
            ax.set_ylabel(f"{nm}\nmedian over features of max |ρ within|", fontsize=7.5)
for ax in axes.ravel():
    ax.margins(y=0.12)
h = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="white", hatch="////" if f == "random control" else None) for f, c in FAM.items()]
fig.legend(h, [f if f != "random control" else "random control (hatched)" for f in FAM], frameon=False, fontsize=7.5, ncol=4,
           loc="upper left", bbox_to_anchor=(0.01, 0.918))
n = int(df["n_nuclei"].iloc[0])
fig.suptitle("Strongest within-stratum chromatin link per dictionary feature, by method and model", x=0.012, ha="left",
             fontsize=10.5, fontweight="bold", y=0.995)
fig.text(0.012, 0.928, f"Katko CD4 T multiome, the same n = {n:,} nuclei for every model, 16 timepoint × donor strata. Bar = median over alive "
         "features; whisker = IQR; points = SAE seeds (bar = their mean); diff-means / probe are single directions;\n"
         f"dashed line = 95th percentile of the within-stratum permutation null ({df['c2_motif_null95_max_abs_rho'].max():.3f}).",
         fontsize=7, color=INK2, ha="left", va="bottom")
fig.subplots_adjust(wspace=0.08, hspace=0.3, top=0.82, left=0.07, right=0.995, bottom=0.08)
os.makedirs(f"{base}/figs", exist_ok=True)
fig.savefig(f"{base}/figs/cross_model_summary.png", dpi=300)
fig.savefig(f"{base}/figs/cross_model_summary.pdf")
print("fig", f"{base}/figs/cross_model_summary.png")

# ------------------------------------------------------------------ digest
pd.set_option("display.width", 320, "display.max_columns", 60, "display.max_colwidth", 70, "display.max_rows", 200)
c1 = ["model", "dict", "top_feature", "top_sign", "c1_top_motif", "c1_top_motif_rho", "c1_top_motif_is_AP1site", "c1_best_rank_AP1site_motif",
      "c1_rho_AP1_BATF_MA1634.2", "c1_rank_AP1_BATF_MA1634.2", "c1_strongest_abs_motif", "c1_top_regulon", "c1_top_regulon_rho"]
print("\n=== C1"); print(df[[c for c in c1 if c in df]].round(3).to_string())
print(df[["model", "dict"] + [c for c in df if c.startswith("c1_AP1_rho_within_donor") or c.startswith("c1_rho_regulon") or c in ("c1_bottom_motif", "c1_top3_regulon")]].round(3).to_string())
c2 = ["model", "dict", "n_alive", "c2_motif_frac_sig", "c2_motif_frac_maxT_q05", "c2_motif_maxrho_median", "c2_motif_maxrho_q25", "c2_motif_maxrho_q75",
      "c2_motif_frac_scores_linked_median", "c2_tf_frac_sig", "c2_tf_frac_maxT_q05", "c2_tf_maxrho_median", "c2_tf_frac_scores_linked_median",
      "c2_motif_null95_max_abs_rho", "c2_frac_best_motif_AP1site", "c2_n_distinct_best_motifs", "c2_absrho_AP1_selected_top10_median", "c2_absrho_AP1_other_median"]
print("\n=== C2"); print(df[c2].round(3).to_string())
c3 = ["model", "dict", "c3_auroc_train_cano_gamez", "c3_auroc_2.5h", "c3_auroc_5h", "c3_auroc_15h", "c3_auroc_15h_donor_min", "c3_auroc_15h_donor_max", "c3_z_15h"]
print("\n=== C3"); print(df[[c for c in c3 if c in df]].round(3).to_string())
print("\n=== C4"); print(df[["model", "dict"] + [c for c in df if c.startswith("c4_")]].round(3).to_string())
print("\n=== per model x method (SAE = mean over seeds)")
agg = df.groupby(["model", "method"], sort=False)[[c for c in df.columns if c.startswith(("c2_", "c3_auroc_15h", "c4_prof_cgRNA_vs_ATAC_within", "c1_rho_AP1", "c1_top_motif_is"))]].mean(numeric_only=True)
print(agg[["c2_motif_frac_sig", "c2_motif_frac_maxT_q05", "c2_motif_maxrho_median", "c2_tf_maxrho_median", "c2_motif_frac_scores_linked_median",
           "c2_tf_frac_scores_linked_median", "c2_frac_best_motif_AP1site", "c1_rho_AP1_BATF_MA1634.2", "c3_auroc_15h",
           "c4_prof_cgRNA_vs_ATAC_within_median"]].round(3).to_string())
