"""SAE architectures x models: two-fold steering table, fit-quality table and one figure.

Reads the stage-5 outputs of the TopK runs and of the SAE-variant runs (tags _sae<ARCH> / _native_sae<ARCH>,
dictionaries from scripts/15_fit_sae_variants.py) and writes
    results/report/sae_architectures_all_models.csv        model x layer x architecture x intervention
    results/report/sae_architectures_fit_quality.csv       model x layer x architecture (held-out FVU, L0, alive)
    results/report/figs/sae_architectures_all_models.{png,pdf}
Two-fold protocol as in scripts/tier1_table.py / 08_report.py: fold A = alpha chosen per direction on the val
donor, metrics on the test donor; fold B = the reverse; fold mean per direction; mean / SD over the 5 SAE seeds
(6 directions for random). Missing runs are skipped and listed.
    PYTHONPATH=src python scripts/17_sae_architectures_table.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT, OUT = "results", "results/report"
os.makedirs(f"{OUT}/figs", exist_ok=True)
# style: same rcParams / colours as the top of scripts/08_report.py
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"
COL = dict(diffmeans="#257de0", additive="#f47230", clamp="#00b894", random="#8a8a8a")
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight", "lines.linewidth": 2,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left"})

# model -> (label, run, layers, tag of the TopK / reference run)
MODELS = dict(scgpt=("scGPT", "tcell_scgpt", [5, 7, 9], ""),
              geneformer=("Geneformer", "tcell_geneformer", [5, 8], ""),
              transcriptformer=("TranscriptFormer", "tcell_transcriptformer", [3, 7], "_native"),
              uce=("UCE", "tcell_uce", [16, 22], ""))
ARCH = dict(TopK="", BatchTopK="_saeBTK", L1="_saeL1", JumpReLU="_saeJR", Gated="_saeGATED")
KIND = {"top1": "top-1 (additive)", "combo10": "top-10 (additive)", "top1pos": "top-1 firing (additive)",
        "clamp1": "clamp-1", "clamp10": "clamp-10", "clamp50": "clamp-50"}
MET = ["composite", "E", "S", "V", "alpha"]


def two_fold(df):
    out = []
    for sel, rep, fold in (("val", "test", "A"), ("test", "val", "B")):
        s = df[df["split"] == sel]
        if s.empty or df[df["split"] == rep].empty:
            continue
        best = s.loc[s.groupby("name")["composite"].idxmax(), ["name", "alpha"]]
        r = df[df["split"] == rep].merge(best, on=["name", "alpha"])
        r["fold"] = fold
        out.append(r)
    return pd.concat(out) if out else pd.DataFrame()


def per_direction(run, layer, tag, tier):
    f = f"{ROOT}/eval/{run}/L{layer}_token{tag}_tier{tier}_all.parquet"
    if not os.path.exists(f):
        return None
    df = pd.read_parquet(f)
    tf = two_fold(df)
    pd_ = tf.groupby("name")[[c for c in MET if c in tf]].mean().reset_index()
    pd_["composite_def"] = ",".join(sorted(df["composite_def"].unique())) if "composite_def" in df else "hmean(E,S,V)"
    return pd_


rows, fit, missing = [], [], []
for mkey, (mlabel, run, layers, reftag) in MODELS.items():
    for layer in layers:
        for arch, atag in ARCH.items():
            tag = reftag + atag
            t1, t3 = per_direction(run, layer, tag, 1), per_direction(run, layer, tag, 3)
            if t1 is None and t3 is None:
                if arch in ("TopK", "BatchTopK", "L1") or mkey == "scgpt":
                    missing.append(f"{mlabel} L{layer} {arch}")
                continue
            for t, tier in ((t1, 1), (t3, 3)):
                if t is None:
                    missing.append(f"{mlabel} L{layer} {arch} tier {tier}")
                    continue
                sae = t[t["name"].str.startswith("sae_s")]
                for kind, g in sae.groupby(sae["name"].str.split(":").str[1]):
                    if kind not in KIND:
                        continue
                    r = dict(model=mlabel, layer=layer, architecture=arch, intervention=KIND[kind], tier=tier, n=len(g),
                             composite_def=g["composite_def"].iloc[0])
                    for c in MET:
                        r[c], r[f"{c}_sd"] = g[c].mean(), g[c].std()
                    rows.append(r)
                if tier == 1:  # references: diff-of-means and random directions steered in the same run
                    for nm, g in (("diff-of-means", t[t["name"] == "diffmeans"]), ("random", t[t["name"].str.startswith("random")])):
                        if len(g) == 0:
                            continue
                        r = dict(model=mlabel, layer=layer, architecture=f"reference (in {arch} run)" if arch != "TopK" else "reference",
                                 intervention=nm, tier=1, n=len(g), composite_def=g["composite_def"].iloc[0])
                        for c in MET:
                            r[c], r[f"{c}_sd"] = g[c].mean(), (g[c].std() if len(g) > 1 else np.nan)
                        rows.append(r)
            # fit quality
            dd = f"{ROOT}/dicts/{run}{atag}/L{layer}_token/fit_summary.json"
            if os.path.exists(dd):
                s = json.load(open(dd))
                seeds = [s[k] for k in s if k.startswith("sae_s")]
                fit.append(dict(model=mlabel, layer=layer, architecture=arch, n_seeds=len(seeds),
                                val_fvu=np.mean([x["val_fvu"] for x in seeds]), val_fvu_sd=np.std([x["val_fvu"] for x in seeds], ddof=1),
                                val_l0=np.mean([x["val_l0"] for x in seeds]), val_l0_sd=np.std([x["val_l0"] for x in seeds], ddof=1),
                                val_alive_frac=np.mean([x["val_alive_frac"] for x in seeds]),
                                min_alive_frac=np.min([x["val_alive_frac"] for x in seeds]),
                                epochs=seeds[0].get("epochs"), coef_chosen=s.get("coef_chosen", s.get("l1_coef_chosen")),
                                sweep="; ".join(f"{x['l1_coef']:.3g}: L0 {x['val_l0']:.1f}, FVU {x['val_fvu']:.3f}, alive {x['alive']:.2f}"
                                                for x in s.get("sweep", s.get("l1_sweep", [])))))
T = pd.DataFrame(rows)
T.to_csv(f"{OUT}/sae_architectures_all_models.csv", index=False)
Fq = pd.DataFrame(fit)
Fq.to_csv(f"{OUT}/sae_architectures_fit_quality.csv", index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 500)
print("missing:", missing)
print(Fq.drop(columns=["sweep"]).round(3).to_string())
T["cell"] = T["composite"].map("{:.2f}".format) + " ± " + T["composite_sd"].map("{:.2f}".format)
for m in T["model"].unique():
    x = T[(T["model"] == m)]
    print(f"\n== {m}: composite, two-fold, mean ± SD over seeds")
    print(x.pivot_table(index=["intervention", "architecture"], columns="layer", values="cell", aggfunc="first").to_string())
    print(x[x["architecture"] != "reference"].groupby(["architecture", "intervention"])[["E", "S", "V"]].mean().round(2).to_string())

# ---------------------------------------------------------------- figure
ADD, CLAMP = ["top-1 (additive)", "top-10 (additive)"], ["clamp-1", "clamp-10", "clamp-50"]
panels = [(m, l) for m, (ml, _, ls, _) in MODELS.items() for l in ls]
fig, axes = plt.subplots(1, len(panels), figsize=(1.75 * len(panels) + 0.6, 3.3), sharey=True)
for ax, (mkey, layer) in zip(axes, panels):
    ml = MODELS[mkey][0]
    x = T[(T["model"] == ml) & (T["layer"] == layer)]
    archs = [a for a in ARCH if (x["architecture"] == a).any()]
    for i, arch in enumerate(archs):
        xa = x[x["architecture"] == arch]
        for fam, off, col, mk in ((ADD, -0.17, COL["additive"], "o"), (CLAMP, 0.17, COL["clamp"], "s")):
            b = xa[xa["intervention"].isin(fam)]
            if b.empty:
                continue
            b = b.loc[b["composite"].idxmax()]
            ax.errorbar(i + off, b["composite"], yerr=b["composite_sd"], fmt=mk, color=col, ms=6, mec="white", mew=0.8,
                        elinewidth=1.2, capsize=0, zorder=3)
    ref = x[x["architecture"] == "reference"].set_index("intervention")["composite"]
    if "diff-of-means" in ref:
        ax.axhline(ref["diff-of-means"], color=COL["diffmeans"], lw=1.6, zorder=2)
    if "random" in ref:
        ax.axhline(ref["random"], color=COL["random"], lw=1.2, ls=(0, (3, 2)), zorder=2)
    ax.set_xticks(range(len(archs)))
    ax.set_xticklabels(archs, rotation=55, ha="right")
    ax.set_xlim(-0.6, max(len(archs), 3) - 0.4)
    ax.set_ylim(0, 1)
    ax.set_title(f"{ml}\nlayer {layer}", fontsize=8.5)
    ax.grid(axis="x", visible=False)
axes[0].set_ylabel("composite hmean(E, S, V)\ntwo-fold held-out donors")
h = [plt.Line2D([], [], marker="o", ls="", color=COL["additive"], mec="white", ms=7, label="SAE additive: better of top-1 / top-10 (mean ± SD, 5 seeds)"),
     plt.Line2D([], [], marker="s", ls="", color=COL["clamp"], mec="white", ms=7, label="SAE clamping: best of clamp-1 / 10 / 50 (mean ± SD, 5 seeds)"),
     plt.Line2D([], [], color=COL["diffmeans"], lw=1.6, label="diff-of-means"),
     plt.Line2D([], [], color=COL["random"], lw=1.2, ls=(0, (3, 2)), label="random directions")]
fig.legend(handles=h, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.2), fontsize=8)
fig.suptitle("Steering with SAE features by SAE architecture, against diff-of-means (T-cell activation)", x=0.01, ha="left",
             fontsize=10.5, fontweight="bold", y=1.06)
fig.savefig(f"{OUT}/figs/sae_architectures_all_models.png", dpi=200)
fig.savefig(f"{OUT}/figs/sae_architectures_all_models.pdf")
print("DONE")
