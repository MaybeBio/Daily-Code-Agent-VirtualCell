"""Cross-model summaries (light CPU) of the ChIP-seq analyses (13_chipseq_*.py) and of the 10x PBMC multiome analysis
(07_multiome_pbmc10x{,_link}.py) for scGPT, Geneformer, TranscriptFormer and UCE. Reads only; the scGPT rows come from
the unchanged results/chipseq/ and results/multiome/pbmc10x_{tcell,pbmc}_scgpt_L7/ outputs.

Writes
  results/chipseq/cross_model_summary.csv            rows: model x layer x method (pca / ica / sae)
  results/multiome/pbmc10x_cross_model_summary.csv   rows: model x method (incl. the random-direction nulls)
  results/report/figs/chipseq_cross_model.{png,pdf}
  results/report/figs/multiome_pbmc10x_cross_model.{png,pdf}
    PYTHONPATH=src python scripts/14_cross_model_chipseq_multiome.py
"""
import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--root", default="results")
a = p.parse_args()
R = a.root
# model, run, chipseq dir, steering tag, layers (A2/A3), Katko layer (A4), 10x layer
MODELS = [("scGPT", "tcell_scgpt", f"{R}/chipseq", "", [5, 7, 9], 7, 7),
          ("Geneformer", "tcell_geneformer", f"{R}/chipseq/tcell_geneformer", "", [5, 8], 8, 8),
          ("TranscriptFormer", "tcell_transcriptformer", f"{R}/chipseq/tcell_transcriptformer", "_native", [3, 7], 7, 7),
          ("UCE", "tcell_uce", f"{R}/chipseq/tcell_uce", "", [16, 22], 16, 16)]
READOUT = {"scGPT": "MVC-decoder expression", "Geneformer": "MLM logits at <cls>",
           "TranscriptFormer": "count-head log expression shares", "UCE": "binary-decoder detection logits"}
SAE = [f"sae_s{i}" for i in range(5)]
FAM = {"pca": ["pca"], "ica": ["ica"], "sae": SAE}

# style: copied from the top of scripts/08_report.py
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"
COL = dict(diffmeans="#257de0", pca="#f47230", ica="#00b894", sae="#f2a600", probe="#ee7fac", random="#8a8a8a",
           random_cov="#8a8a8a")
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight", "lines.linewidth": 2,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left"})
MK = dict(pca="o", ica="s", sae="D", diffmeans="^", random="X")  # second encoding besides colour
NICE = dict(pca="PCA", ica="ICA", sae="SAE", diffmeans="Diff-of-means", random="Random directions")

# ------------------------------------------------------------------ ChIP-seq
rows = []
for model, run, cd, tag, layers, lk, _ in MODELS:
    if not os.path.exists(f"{cd}/annot_method_summary.csv"):
        print("MISSING", cd)
        continue
    ms = pd.read_csv(f"{cd}/annot_method_summary.csv").set_index(["layer", "dict"])
    vs = pd.read_csv(f"{cd}/annot_vs_steering.csv").set_index(["layer", "dict"])
    sm = pd.read_csv(f"{cd}/steer_vs_measured.csv").set_index(["layer", "method"])
    t3 = pd.read_csv(f"{cd}/steer_vs_measured_tier3.csv").set_index(["layer", "method"]) if os.path.exists(f"{cd}/steer_vs_measured_tier3.csv") else None
    kd = cd + f"/multiome_katko_L{lk}/method_summary.csv"
    km = pd.read_csv(kd).set_index("dict") if os.path.exists(kd) else None
    for L in layers:
        zt = pd.read_csv(f"{cd}/steer_z_L{L}.csv", index_col=0)
        for m, ds in FAM.items():
            g = lambda c, dd=ds: float(np.mean([ms.loc[(L, d), c] for d in dd]))
            e = "sae_s0" if m == "sae" else m
            row = dict(model=model, run=run, layer=L, method=m, readout=READOUT[model], n_alive=g("n_alive"),
                       frac_chip_link=g("frac_linked_up"),
                       frac_chip_link_min=min(ms.loc[(L, d), "frac_linked_up"] for d in ds), frac_chip_link_max=max(ms.loc[(L, d), "frac_linked_up"] for d in ds),
                       n_tf_median_linked=g("n_tf_median_linked_up"), frac_linked_exactly_1tf=g("frac_specific_1tf_up"),
                       frac_activation_tf=g("frac_activation_tf_up"), frac_resting_tf=g("frac_resting_tf_up"), frac_control_tf=g("frac_control_tf_up"),
                       frac_chip_link_restingside=g("frac_linked_dn"),
                       random_frac_chip_link_fitted16=ms.loc[(L, "random"), "frac_linked_up"], random_cov_frac_chip_link_fitted16=ms.loc[(L, "random_cov"), "frac_linked_up"],
                       random_frac_chip_link_iso256=ms.loc[(L, "random256"), "frac_linked_up"], random_frac_chip_link_cov256=ms.loc[(L, "random_cov256"), "frac_linked_up"],
                       random_frac_control_tf_iso256=ms.loc[(L, "random256"), "frac_control_tf_up"],
                       spearman_chip_vs_E=vs.loc[(L, e), "rho_chip_best"], spearman_chip_vs_E_p=vs.loc[(L, e), "p_chip_best"], spearman_chip_vs_E_n=int(vs.loc[(L, e), "n"]),
                       spearman_chip_vs_E_dict=e, spearman_hallmark_vs_E=vs.loc[(L, e), "rho_hallmark_best"], spearman_auroc_vs_E=vs.loc[(L, e), "rho_auroc"],
                       steer_rho_vs_measured_diffmeans=sm.loc[(L, "diffmeans"), "spearman_vs_measured"], steer_p_diffmeans=sm.loc[(L, "diffmeans"), "spearman_p"],
                       steer_rho_vs_measured_sae_top10=sm.loc[(L, "sae:combo10"), "spearman_vs_measured"], steer_p_sae_top10=sm.loc[(L, "sae:combo10"), "spearman_p"],
                       steer_rho_vs_measured_own_top10=sm.loc[(L, f"{m}:combo10"), "spearman_vs_measured"],
                       steer_rho_vs_measured_random=sm.loc[(L, "random"), "spearman_vs_measured"],
                       steer_rho_vs_measured_decoder_real=sm.loc[(L, "decoder_real"), "spearman_vs_measured"],
                       n_activation_sets_z_gt2_diffmeans=int(sm.loc[(L, "diffmeans"), "n_activation_z_gt2"]),
                       n_activation_sets_z_gt2_sae_top10=int(sm.loc[(L, "sae:combo10"), "n_activation_z_gt2"]),
                       n_activation_sets_z_gt2_own_top10=int(sm.loc[(L, f"{m}:combo10"), "n_activation_z_gt2"]),
                       n_activation_sets_z_gt2_random=int(sm.loc[(L, "random"), "n_activation_z_gt2"]),
                       n_activation_sets_z_gt2_decoder_real=int(sm.loc[(L, "decoder_real"), "n_activation_z_gt2"]),
                       n_activation_sets_z_gt2_measured=int((zt.loc["measured"].iloc[:12] > 2).sum()), n_activation_sets=12,
                       measured_max_abs_z=float(zt.loc["measured"].abs().max()), measured_TCF7_z=float(zt.loc["measured", "TCF7"]),
                       mean_abs_z_control_diffmeans=sm.loc[(L, "diffmeans"), "mean_abs_z_control"])
            if t3 is not None and (L, "sae:clamp10") in t3.index:
                row.update(tier3_steer_rho_vs_measured_sae_clamp10=t3.loc[(L, "sae:clamp10"), "spearman_vs_measured"],
                           tier3_steer_p_sae_clamp10=t3.loc[(L, "sae:clamp10"), "spearman_p"],
                           tier3_n_activation_sets_z_gt2_sae_clamp10=int(t3.loc[(L, "sae:clamp10"), "n_activation_z_gt2"]))
            if km is not None and L == lk:
                k = lambda c, dd=ds: float(np.mean([km.loc[d, c] for d in dd]))
                row.update(katko_chip_frac_sig=k("chip_frac_sig"), katko_chip_frac_maxT_p05=k("chip_frac_maxT_p05"), katko_chip_maxrho_median=k("chip_maxrho_median"),
                           katko_chip_n_linked_median=k("chip_n_linked_median"), katko_null95=k("chip_null95_max_abs_rho"),
                           katko_random_frac_maxT_p05=float(np.mean([km.loc[d, "chip_frac_maxT_p05"] for d in ("random", "random_cov")])),
                           katko_random_maxrho_median=float(np.mean([km.loc[d, "chip_maxrho_median"] for d in ("random", "random_cov")])),
                           katko_random256_frac_maxT_p05=km.loc["random256", "chip_frac_maxT_p05"], katko_random256_maxrho_median=km.loc["random256", "chip_maxrho_median"])
            rows.append(row)
cs = pd.DataFrame(rows)
cs.to_csv(f"{R}/chipseq/cross_model_summary.csv", index=False)
pd.set_option("display.width", 320)
print(cs[["model", "layer", "method", "frac_chip_link", "random_frac_chip_link_iso256", "random_frac_chip_link_cov256", "spearman_chip_vs_E", "spearman_chip_vs_E_p",
          "steer_rho_vs_measured_diffmeans", "steer_rho_vs_measured_sae_top10", "n_activation_sets_z_gt2_diffmeans", "n_activation_sets_z_gt2_sae_top10",
          "n_activation_sets_z_gt2_random"]].round(2).to_string(index=False))

# ---- figure: three panels, x = model / layer
xl = [(m, L) for m, _, _, _, layers, _, _ in MODELS for L in layers if ((cs.model == m) & (cs.layer == L)).any()]
xpos, x, prev = {}, 0.0, None
for m, L in xl:
    x += 1.0 if (prev == m or prev is None) else 2.6
    xpos[(m, L)] = x
    prev = m
fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))


def frame(ax, title, ylabel):
    ax.set_xticks([xpos[k] for k in xl])
    ax.set_xticklabels([f"L{L}" for _, L in xl], fontsize=8)
    for m in dict.fromkeys(m for m, _ in xl):
        xs = [xpos[k] for k in xl if k[0] == m]
        ax.text(np.mean(xs), -0.17, m, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=9, color=INK)
    ax.grid(axis="x", visible=False)
    ax.set_title(title)
    ax.set_ylabel(ylabel)


def dots(ax, col, m, off, label, color=None, mk=None):
    d = cs[cs.method == m] if m in FAM else cs[cs.method == "pca"]
    ax.plot([xpos[(r.model, r.layer)] + off for r in d.itertuples()], d[col].values, ls="", marker=mk or MK[m], ms=7, mfc=color or COL[m], mec="white", mew=1,
            label=label, zorder=3)


ax = axs[0]
for m, off in (("pca", -0.3), ("ica", -0.15), ("sae", 0.0)):
    dots(ax, "frac_chip_link", m, off, NICE[m])
dots(ax, "random_frac_chip_link_iso256", "x", 0.15, "Random ×256, isotropic", COL["random"], "X")
dots(ax, "random_frac_chip_link_cov256", "x", 0.3, "Random ×256, token covariance", INK, "P")
ax.set_ylim(0, 1.02)
frame(ax, "A2  Features with ≥ 1 enriched ChIP-seq target set", "fraction of alive features\n(BH q < 0.05, activated-side genes)")
ax.legend(loc="lower left", fontsize=7.5, ncol=2)
ax = axs[1]
for m, off in (("pca", -0.2), ("ica", 0.0), ("sae", 0.2)):
    dots(ax, "spearman_chip_vs_E", m, off, NICE[m] + (" (seed 0)" if m == "sae" else ""))
for y in (-0.444, 0.444):
    ax.axhline(y, color=INK, lw=1, ls=(0, (2, 1.5)))
ax.axhline(0, color=MUTED, lw=0.8)
ax.text(ax.get_xlim()[1], -0.455, "p = 0.05 (n = 20)", ha="right", va="top", fontsize=7.5, color=MUTED)
ax.set_ylim(-1, 1)
frame(ax, "A2  ChIP enrichment vs steering effect", "Spearman(best ChIP −log10 p, effectiveness E)\nover 20 tier-2 features")
ax.legend(loc="lower left", fontsize=7.5, ncol=3)
ax = axs[2]
dots(ax, "steer_rho_vs_measured_diffmeans", "x", -0.2, NICE["diffmeans"], COL["diffmeans"], MK["diffmeans"])
dots(ax, "steer_rho_vs_measured_sae_top10", "x", 0.0, "SAE top-10 (mean of 5 seeds)", COL["sae"], MK["sae"])
dots(ax, "steer_rho_vs_measured_random", "x", 0.2, "Random directions (6 draws)", COL["random"], MK["random"])
for y in (-0.456, 0.456):
    ax.axhline(y, color=INK, lw=1, ls=(0, (2, 1.5)))
ax.axhline(0, color=MUTED, lw=0.8)
ax.text(ax.get_xlim()[0], -0.467, "p = 0.05 (n = 19)", ha="left", va="top", fontsize=7.5, color=MUTED)
ax.set_ylim(-1, 1)
for r in cs[cs.method == "pca"].itertuples():
    ax.text(xpos[(r.model, r.layer)], -0.98, f"{r.n_activation_sets_z_gt2_diffmeans}|{r.n_activation_sets_z_gt2_sae_top10}|{r.n_activation_sets_z_gt2_random}",
            ha="center", va="bottom", fontsize=6.5, color=INK)
frame(ax, "A3  Steered vs measured change of 19 ChIP target sets", "Spearman over 19 factors\n(steered z vs measured z)")
ax.legend(loc="upper left", fontsize=7.5, ncol=3, columnspacing=0.8, handletextpad=0.2)
fig.suptitle("ChIP-seq target sets across four foundation models (Cano-Gamez CD4 T cells, resting → activated)", x=0.01, ha="left", fontsize=11, fontweight="bold")
fig.text(0.01, -0.05, "ChIP-Atlas blood target sets (19 factors: 12 activation, 3 resting, 4 control). A3: tier-1 additive steering at the two-fold-selected α; numbers at the bottom = "
         "activation-factor sets (of 12) with steered z > 2 for diff-of-means | SAE top-10 | random.\nRead-outs differ by model: scGPT MVC-decoder expression, Geneformer MLM logits at <cls>, "
         "TranscriptFormer count-head log expression shares, UCE binary-decoder detection logits. Dashed lines: two-sided p = 0.05 for a single Spearman correlation.",
         fontsize=7.5, color=MUTED, ha="left", va="top")
fig.tight_layout(rect=(0, 0.03, 1, 0.93))
os.makedirs(f"{R}/report/figs", exist_ok=True)
fig.savefig(f"{R}/report/figs/chipseq_cross_model.png", dpi=200)
fig.savefig(f"{R}/report/figs/chipseq_cross_model.pdf")
plt.close(fig)

# ------------------------------------------------------------------ 10x PBMC multiome
KINDS = ["lineage", "tf", "chip", "program"]
P10 = [("scGPT", "tcell_scgpt", 7, "Cano-Gamez CD4 T"), ("scGPT (PBMC dict.)", "pbmc_scgpt", 7, "Kang PBMC"), ("Geneformer", "tcell_geneformer", 8, "Cano-Gamez CD4 T"),
       ("TranscriptFormer", "tcell_transcriptformer", 7, "Cano-Gamez CD4 T"), ("UCE", "tcell_uce", 16, "Cano-Gamez CD4 T")]
GROUPS = [("pca", ["pca"]), ("ica", ["ica"]), ("sae", SAE), ("random_fitted", ["random", "random_cov"]), ("random256_iso", ["random256"]),
          ("random256_cellcov", ["random_cellcov256"])]
prow, feats = [], {}
for model, run, L, fit in P10:
    src = f"{R}/multiome/pbmc10x_{run}_L{L}"
    if not os.path.exists(f"{src}/method_summary.csv"):
        print("MISSING", src)
        continue
    ms = pd.read_csv(f"{src}/method_summary.csv").set_index("dict")
    lf = pd.read_csv(f"{src}/lineage_features.csv")
    for g, ds in GROUPS:
        f = pd.concat([pd.read_parquet(f"{src}/features/{d}.parquet") for d in ds])
        feats[(model, g)] = f
        row = dict(model=model, run=run, layer=L, dictionaries_fit_on=fit, method=g, n_dicts=len(ds), n_alive=float(np.mean([ms.loc[d, "n_alive"] for d in ds])),
                   n_cells=11095)
        for k in KINDS:
            for c in ("frac_sig", "frac_maxT_p05", "maxrho_median", "null95_max_abs_rho", "n_linked_median", "frac_sig_adj", "maxrho_median_adj"):
                row[f"{k}_{c}"] = float(np.mean([ms.loc[d, f"{k}_{c}"] for d in ds]))
        for lin in ("Monocyte", "T", "B", "NK"):
            s = lf[(lf.lineage == lin) & lf["dict"].isin(ds)]
            if len(ds) == 2:  # fitted random: the better of random / random_cov by AUROC (best-of-32 selection)
                s = s.loc[[np.maximum(s.auroc, 1 - s.auroc).idxmax()]]
            row.update({f"{lin}_auroc_eff": float(np.maximum(s.auroc, 1 - s.auroc).mean()), f"{lin}_rho_pooled_own_linTF": float(s.rho_pooled_own_linTF.mean()),
                        f"{lin}_own_is_best_frac": float(s.own_is_best.mean()), f"{lin}_rank_by_abs_pooled_rho_median": float(s.rank_among_features_by_abs_pooled_rho.median()),
                        f"{lin}_rho_within_celltype": float(s.rho_within_celltype.mean()),
                        f"{lin}_within_pos_sig_frac": float(((s.q_within < 0.05) & (s.rho_within_celltype > 0)).mean()),
                        f"{lin}_rho_within_own_lineage_cells": float(s.rho_within_own_lineage_cells.mean()),
                        f"{lin}_within_own_pos_sig_frac": float(((s.p_within_own_lineage_cells < 0.05) & (s.rho_within_own_lineage_cells > 0)).mean())})
        prow.append(row)
ps = pd.DataFrame(prow)
ps.to_csv(f"{R}/multiome/pbmc10x_cross_model_summary.csv", index=False)
print(ps[["model", "method", "n_alive", "lineage_frac_sig", "lineage_frac_maxT_p05", "lineage_maxrho_median", "lineage_null95_max_abs_rho", "tf_frac_maxT_p05", "tf_maxrho_median",
          "chip_frac_maxT_p05", "chip_maxrho_median", "Monocyte_auroc_eff", "Monocyte_rho_pooled_own_linTF", "Monocyte_rho_within_celltype", "T_auroc_eff",
          "T_rho_pooled_own_linTF", "T_rho_within_celltype"]].round(3).to_string(index=False))

# ---- figure: row 1 = (ii) strongest within-cell-type link per feature; row 2 = (i) lineage feature vs lineage-TF accessibility
models = [m for m in dict.fromkeys(ps.model) if m != "scGPT (PBMC dict.)"]
GC = dict(pca=COL["pca"], ica=COL["ica"], sae=COL["sae"], random_fitted=COL["random"], random256_iso=COL["random"], random256_cellcov=COL["random"])
GL = dict(pca="PCA", ica="ICA", sae="SAE\n×5", random_fitted="Rand.\nfit\n(32)", random256_iso="Rand.\niso\n(256)", random256_cellcov="Rand.\ncov\n(256)")
fig, axs = plt.subplots(2, 4, figsize=(15.5, 7.6), sharey="row")
for c, model in enumerate(models):
    ax = axs[0, c]
    for xk, k in enumerate(("lineage", "chip")):
        for xg, (g, ds) in enumerate(GROUPS):
            x = xk * 7 + xg
            v = feats[(model, g)][f"{k}_max_abs_rho_within"].values
            q = np.quantile(v, [.05, .25, .5, .75, .95])
            ax.plot([x, x], [q[0], q[4]], color=GC[g], lw=1, solid_capstyle="round")
            ax.plot([x, x], [q[1], q[3]], color=GC[g], lw=5, solid_capstyle="round")
            ax.plot([x], [q[2]], "o", ms=5, mfc="white", mec=INK, mew=1.2, zorder=3)
            r = ps[(ps.model == model) & (ps.method == g)].iloc[0]
            n95 = r[f"{k}_null95_max_abs_rho"]
            ax.plot([x - 0.32, x + 0.32], [n95, n95], color=INK, lw=1.2, ls=(0, (2, 1.5)))
            ax.text(x, q[4] + 0.008, f"{100 * np.mean(feats[(model, g)][f'{k}_p_maxT'].values < 0.05):.0f}", ha="center", va="bottom", fontsize=7, color=INK)
        ax.text(xk * 7 + 2.5, 1.0, {"lineage": "lineage TFs / markers", "chip": "ChIP-seq target sets"}[k], transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=8, color=MUTED)
    ax.set_xticks([xk * 7 + xg for xk in range(2) for xg in range(6)])
    ax.set_xticklabels([GL[g] for g, _ in GROUPS] * 2, fontsize=6.5)
    ax.grid(axis="x", visible=False)
    r0 = ps[ps.model == model].iloc[0]
    ax.set_title(f"{model} layer {int(r0.layer)}")
    ax.set_ylim(0, 0.29)
    if c == 0:
        ax.set_ylabel("max |ρ within cell type| per feature")
    ax = axs[1, c]
    for xk, (lin, col_, lab) in enumerate((("Monocyte", "rho_pooled_own_linTF", "Monocyte\npooled ρ"), ("T", "rho_pooled_own_linTF", "T lineage\npooled ρ"),
                                          ("Monocyte", "rho_within_celltype", "Monocyte\nρ within\ncell type"), ("T", "rho_within_celltype", "T lineage\nρ within\ncell type"))):
        for xg, (g, ds) in enumerate(GROUPS):
            r = ps[(ps.model == model) & (ps.method == g)].iloc[0]
            x = xk * 7 + xg
            ax.bar([x], [r[f"{lin}_{col_}"]], width=0.72, color=GC[g], hatch={"random_fitted": None, "random256_iso": "///", "random256_cellcov": "xxx"}.get(g), edgecolor="white",
                   linewidth=0.5)
        ax.text(xk * 7 + 2.5, -0.04, lab, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=7.5, color=INK)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xticks([])
    ax.grid(axis="x", visible=False)
    if c == 0:
        ax.set_ylabel("ρ of the lineage's best RNA feature with its\nlineage-TF accessibility (SPI1/CEBP; TCF7/LEF1/GATA3)")
        from matplotlib.patches import Patch

        ax.legend(handles=[Patch(fc=COL["pca"], label="PCA"), Patch(fc=COL["ica"], label="ICA"), Patch(fc=COL["sae"], label="SAE (mean of 5 seeds)"),
                           Patch(fc=COL["random"], label="Random, fitted (best of 32)"), Patch(fc=COL["random"], hatch="///", ec="white", label="Random ×256, isotropic"),
                           Patch(fc=COL["random"], hatch="xxx", ec="white", label="Random ×256, residual cov.")], fontsize=7, loc="upper right", ncol=1)
fig.suptitle("10x PBMC multiome (11,095 cells, 13 cell types): chromatin links of features from dictionaries fit on Cano-Gamez CD4 T cells, four models",
             x=0.01, ha="left", fontsize=11, fontweight="bold")
fig.text(0.01, -0.01, "Top: thick bar = interquartile range over features, thin bar = 5–95 %, circle = median; dashed tick = 95th percentile of the permutation null (ATAC shuffled within "
         "cell type); number = % of features with max-T permutation p < 0.05.\nBottom: for each dictionary the feature with the best one-vs-rest RNA AUROC for the lineage (random rows: "
         "best of K directions), sign-adjusted Spearman with the lineage-TF gene-activity composite. Grey = random directions (null).",
         fontsize=7.5, color=MUTED, ha="left", va="top")
fig.tight_layout(rect=(0, 0.02, 1, 0.96))
fig.savefig(f"{R}/report/figs/multiome_pbmc10x_cross_model.png", dpi=200)
fig.savefig(f"{R}/report/figs/multiome_pbmc10x_cross_model.pdf")
print("DONE")
