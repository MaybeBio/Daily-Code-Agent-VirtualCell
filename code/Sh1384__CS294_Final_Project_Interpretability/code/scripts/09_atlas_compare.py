"""Atlas arm, stage 5 (CPU, light): atlas-trained vs in-distribution dictionaries for steering T-cell activation.

Same two-fold logic as scripts/08_report.py (two_fold / summarise are copied verbatim; 08 is not edited):
fold A: alpha chosen on the val donor, metrics on the test donor; fold B: the reverse; mean over folds per
direction, then mean / SD over directions (SAE seeds, random draws).

Outputs
  results/report/tcell_scgpt_atlas_vs_indist.csv            composite / E / S / V per layer x method x source
  results/report/tcell_scgpt_atlas_features.csv             top feature of every dictionary: AUROC, cosine to
                                                            diff-of-means, top genes, best gene set
  results/report/tcell_scgpt_atlas_numbers.json             FVU, seed stability, best AUROC ...
  results/report/figs/tcell_scgpt_atlas_vs_indist.{png,pdf}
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
import torch

p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_scgpt")
# dictionary sources: label, eval tag, combined dict run (selection on T cells), run the dictionaries were fit on
p.add_argument("--layers", type=int, nargs="+", default=[5, 7, 9])
p.add_argument("--fig_layer", type=int, default=9)
a = p.parse_args()
SOURCES = [("in-distribution", "", a.run, None),
           ("atlas-244k", "_atlas", f"{a.run}_atlas", "atlas_scgpt"),
           ("atlas-1M", "_atlas1M", f"{a.run}_atlas1M", "atlas1M_scgpt"),
           ("atlas-full", "_atlasFull", f"{a.run}_atlasFull", "atlasFull_scgpt")]
ROOT, OUT = "results", "results/report"
os.makedirs(f"{OUT}/figs", exist_ok=True)
# colours / rcParams of 08_report.py
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"
COL = dict(diffmeans="#257de0", pca="#f47230", ica="#00b894", sae="#f2a600", probe="#ee7fac", random="#8a8a8a",
           random_cov="#8a8a8a")
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight", "lines.linewidth": 2,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left"})


def label(name):  # as 08_report.py; 'sae_w8192:top1' keeps its own label because it has no '_s'
    if ":" not in name:
        return name
    d, k = name.split(":", 1)
    if d.startswith("random"):
        return "random"
    return f"{d.split('_s')[0]}:{k}"


def two_fold(df):
    """fold A: alpha by val -> test metrics; fold B: alpha by test -> val metrics."""
    out = []
    for sel, rep, fold in (("val", "test", "A"), ("test", "val", "B")):
        s = df[df["split"] == sel]
        if s.empty or df[df["split"] == rep].empty:
            continue
        keys = [k for k in ("layer", "name") if k in df]
        best = s.loc[s.groupby(keys)["composite"].idxmax(), keys + ["alpha"]]
        r = df[df["split"] == rep].merge(best, on=keys + ["alpha"])
        r["fold"] = fold
        out.append(r)
    return pd.concat(out) if out else pd.DataFrame()


def summarise(df2, by=("layer", "method"), cols=("composite", "E", "S", "V")):
    """mean over folds per direction, then mean / sd over directions (seeds, random draws)."""
    cols = [c for c in cols if c in df2]
    per_dir = df2.groupby(list(by) + ["name"])[cols].mean().reset_index()
    g = per_dir.groupby(list(by))[cols]
    return g.mean().join(g.std().add_suffix("_sd")).join(g.size().rename("n_dir")).reset_index()


def load(tag):
    rows = []
    for L in a.layers:
        f = f"{ROOT}/eval/{a.run}/L{L}_token{tag}_tier1_all.parquet"
        if not os.path.exists(f):
            print("missing", f)
            continue
        d = pd.read_parquet(f)
        d["layer"] = L
        rows.append(d)
    if not rows:
        return pd.DataFrame()
    d = pd.concat(rows, ignore_index=True)
    d["method"] = d["name"].map(label)
    return d


COLS = ("composite", "E", "S", "V", "alpha", "cos_diffmeans", "probe_frac_target", "ind_spearman")
summ = {}
for src, tag, _, _ in SOURCES:
    raw = load(tag)
    if raw.empty:
        continue
    s = summarise(two_fold(raw), cols=COLS)
    s.insert(0, "dictionary_source", src)
    summ[src] = s
tab = pd.concat(summ.values(), ignore_index=True)
SHARED = ("diffmeans", "probe", "random")  # identical directions in both runs (supervised refs / controls)
tab["shared_reference"] = tab["method"].isin(SHARED)
ORDER = ["diffmeans", "pca:top1", "ica:top1", "sae:top1", "sae_w8192:top1", "sae_x16384:top1", "pca:combo10", "ica:combo10",
         "sae:combo10", "sae_w8192:combo10", "sae_x16384:combo10", "probe", "random"]
tab["_o"] = tab["method"].map({m: i for i, m in enumerate(ORDER)})
tab["_s"] = tab["dictionary_source"].map({x[0]: i for i, x in enumerate(SOURCES)})
tab = tab.sort_values(["layer", "_o", "_s"]).drop(columns=["_o", "_s"])
tab.to_csv(f"{OUT}/{a.run}_atlas_vs_indist.csv", index=False)
pv = tab.pivot_table(index="method", columns=["layer", "dictionary_source"], values="composite").reindex(ORDER)
print("composite (two-fold):\n", pv.round(3).to_string())
for m in ("E", "S", "V"):
    print(m, "\n", tab.pivot_table(index="method", columns=["layer", "dictionary_source"], values=m).reindex(ORDER).round(3).to_string())
print(tab[tab["method"].str.startswith("sae") & tab["layer"].isin([7, 9])][["layer", "dictionary_source", "method", "composite", "composite_sd", "n_dir"]].round(3).to_string())

# ---------------------------------------------------------------- feature-level numbers
num = dict(fvu={}, seed_stability={}, best_auroc={})
frows = []
for L in a.layers:
    fi = json.load(open(f"{ROOT}/dicts/{a.run}/L{L}_token/fit_summary.json"))
    num["fvu"][L] = dict(indist_val_fvu_own_split={k: fi[k].get("val_fvu") for k in fi if k.startswith(("pca", "ica", "sae"))})
    for src, _, comb, arun in SOURCES:
        if arun is not None and os.path.exists(f"{ROOT}/dicts/{arun}/L{L}_token/fit_summary.json"):
            fs = json.load(open(f"{ROOT}/dicts/{arun}/L{L}_token/fit_summary.json"))
            ctx = fs.get("_indist_dictionaries", {})
            fam = lambda k: "sae2048" if re.fullmatch(r"sae_s\d+", k) else k.split("_s")[0]
            dd_ = pd.DataFrame([dict(fam=fam(k), atlas_val=fs[k]["fvu_atlas_val"], tcell=fs[k]["fvu_tcell"])
                                for k in fs if not k.startswith("_")])
            cc_ = pd.DataFrame([dict(fam=fam(k), atlas_val=v["fvu_atlas_val"], tcell=v["fvu_tcell"]) for k, v in ctx.items()])
            num["fvu"][L][src] = dict(
                by_family=dd_.groupby("fam").mean().round(4).to_dict("index"),
                indist_dicts_on_same_tokens=cc_.groupby("fam").mean().round(4).to_dict("index") if len(cc_) else None,
                n=fs.get("_n"))
        dd = f"{ROOT}/dicts/{comb}/L{L}_token"
        if not os.path.exists(f"{dd}/selection.json"):
            continue
        sel = json.load(open(f"{dd}/selection.json"))
        dm = torch.load(f"{dd}/diffmeans.pt", weights_only=False)["directions"][0]
        tops = {}
        for name in sorted(k for k in sel if k.startswith(("pca", "ica", "sae"))):
            t = sel[name]["top"][0]
            u = t["sign"] * torch.load(f"{dd}/{name}.pt", weights_only=False)["directions"][t["feature"]]
            tops[name] = u
            ft = pd.read_parquet(f"{dd}/{name}.features.parquet").set_index("feature").loc[t["feature"]]
            frows.append(dict(layer=L, dictionary_source=src, dict=name, feature=t["feature"], sign=t["sign"],
                              auroc_train=t["auroc_train"], auroc_eff=max(t["auroc_train"], 1 - t["auroc_train"]),
                              auroc_val=float(ft["auroc_val"]), cos_diffmeans=float(u @ dm),
                              frac_active=float(ft["frac_active"]), best_set=ft["best_set"], best_set_q=float(ft["best_set_q"]),
                              n_sets_sig=int(ft["n_sets_sig"]), best_prog_within=ft["best_prog_within"],
                              best_rho_within=float(ft["best_rho_within"]), top_genes=ft["top_genes"],
                              n_alive=sel[name]["n_alive"], frac_interpretable=sel[name]["frac_interpretable"]))
        seeds = [tops[k] for k in sorted(tops) if re.fullmatch(r"sae_s\d+", k)]
        C = np.array(seeds) @ np.array(seeds).T
        iu = np.triu_indices(len(seeds), 1)
        num["seed_stability"][f"{src}|L{L}"] = dict(n_seeds=len(seeds), mean_pairwise_cos_top1=float(C[iu].mean()),
                                                    min_cos=float(C[iu].min()), max_cos=float(C[iu].max()))
        wide = [tops[k] for k in sorted(tops) if k.startswith("sae_w")]
        if wide:
            num["seed_stability"][f"{src}|L{L}"]["wide_vs_seeds_mean_cos"] = float(np.mean([w @ s_ for w in wide for s_ in seeds]))
        if len(wide) == 2:
            num["seed_stability"][f"{src}|L{L}"]["wide_pair_cos"] = float(wide[0] @ wide[1])
feat = pd.DataFrame(frows)
feat.to_csv(f"{OUT}/{a.run}_atlas_features.csv", index=False)
feat["fam"] = feat["dict"].map(lambda s: "sae2048" if re.fullmatch(r"sae_s\d+", s) else s.split("_s")[0])
agg = feat.groupby(["layer", "dictionary_source", "fam"]).agg(
    auroc_eff_mean=("auroc_eff", "mean"), auroc_eff_min=("auroc_eff", "min"), cos_dm_mean=("cos_diffmeans", "mean"),
    cos_dm_min=("cos_diffmeans", "min"), cos_dm_max=("cos_diffmeans", "max"), n=("dict", "size")).reset_index()
num["best_auroc"] = agg.to_dict("records")
json.dump(num, open(f"{OUT}/{a.run}_atlas_numbers.json", "w"), indent=1)
pd.set_option("display.width", 250, "display.max_colwidth", 90, "display.max_columns", 30)
print(agg.round(3).to_string())
print(json.dumps(num["seed_stability"], indent=1))
print(json.dumps(num["fvu"], indent=1))
print(feat[feat["dictionary_source"] != "in-distribution"][["layer", "dictionary_source", "dict", "feature", "sign", "auroc_eff", "cos_diffmeans",
                                                            "frac_active", "best_set", "top_genes"]].round(3).to_string())

# ---------------------------------------------------------------- figure (layer fig_layer)
L = a.fig_layer
t = tab[tab["layer"] == L].set_index(["method", "dictionary_source"])
rows = [("pca:top1", "PCA top-1"), ("ica:top1", "ICA top-1"), ("sae:top1", "SAE top-1 (2048, 5 seeds)"),
        ("sae_w8192:top1", "SAE top-1 (8192)"), ("sae_x16384:top1", "SAE top-1 (16384, k=64)"),
        ("pca:combo10", "PCA top-10"), ("ica:combo10", "ICA top-10"),
        ("sae:combo10", "SAE top-10 (2048, 5 seeds)"), ("sae_w8192:combo10", "SAE top-10 (8192)"),
        ("sae_x16384:combo10", "SAE top-10 (16384, k=64)")]
MARK = {"in-distribution": ("o", False), "atlas-244k": ("o", True), "atlas-1M": ("D", True), "atlas-full": ("*", True)}
fig, axs = plt.subplots(1, 4, figsize=(11.5, 4.2), sharey=True)
for ax, met, ttl in zip(axs, ("composite", "E", "S", "V"), ("Composite", "Effectiveness E", "Specificity S", "Validity V")):
    for i, (m, _) in enumerate(rows):
        y = len(rows) - 1 - i
        c = COL[m.split(":")[0].split("_")[0]]
        vals = []
        for src, (mk, filled) in MARK.items():
            if (m, src) in t.index:
                r = t.loc[(m, src)]
                vals.append(r[met])
                sd_ = r.get(f"{met}_sd", np.nan)
                ax.errorbar(r[met], y, xerr=None if not np.isfinite(sd_) else sd_, fmt=mk, ms={"o": 7, "D": 6, "*": 11}[mk], color=c,
                            mfc=c if filled else "white", mew=1.6, elinewidth=1, capsize=2, zorder=3 if filled else 4)
        if len(vals) > 1:
            ax.plot([min(vals), max(vals)], [y, y], color=c, lw=1, alpha=0.6, zorder=2)
    ax.axvline(t.loc[("diffmeans", "in-distribution")][met], color=COL["diffmeans"], lw=1.2, ls="--", zorder=1)
    ax.axvline(t.loc[("random", "in-distribution")][met], color=COL["random"], lw=1.2, ls=":", zorder=1)
    ax.set_xlim(-0.03, 1.03)
    ax.set_title(ttl)
    ax.set_xlabel("two-fold held-out donors")
    ax.axhline(len(rows) / 2 - 0.5, color=GRID, lw=0.8)
axs[0].set_yticks(range(len(rows)))
axs[0].set_yticklabels([n for _, n in rows][::-1])
h = [plt.Line2D([], [], marker="o", ls="", color=INK, mfc="white", mew=1.6, ms=7, label="fit on Cano-Gamez T cells (in-distribution)"),
     plt.Line2D([], [], marker="o", ls="", color=INK, mfc=INK, ms=7, label="fit on scBaseCount, 244k cells"),
     plt.Line2D([], [], marker="D", ls="", color=INK, mfc=INK, ms=6, label="fit on scBaseCount, 1M cells"),
     plt.Line2D([], [], marker="*", ls="", color=INK, mfc=INK, ms=11, label="fit on scBaseCount, full human release (streamed)"),
     plt.Line2D([], [], color=COL["diffmeans"], ls="--", lw=1.2, label="diff-of-means (supervised)"),
     plt.Line2D([], [], color=COL["random"], ls=":", lw=1.2, label="random directions")]
fig.legend(handles=h, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.11), fontsize=8)
fig.suptitle(f"Steering CD4 T-cell activation in scGPT (layer {L}, gene-token dictionaries): features selected by train AUROC "
             f"from in-distribution vs atlas-trained dictionaries\n(error bars: SD over SAE seeds; 8192: 1 seed at 244k, 2 seeds at 1M and full)",
             x=0.01, ha="left", fontsize=10, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(f"{OUT}/figs/{a.run}_atlas_vs_indist.png", dpi=200)
fig.savefig(f"{OUT}/figs/{a.run}_atlas_vs_indist.pdf")
print("DONE")
