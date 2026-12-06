#!/usr/bin/env python
"""Compare context-dependent and static methods on each metric."""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import mannwhitneyu, rankdata, wilcoxon

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "scripts"))
import method_labels as M                                     # noqa: E402
import plot_go_boxplots as B          # metric configs + the loaders the boxplots use

FIGDIR = os.path.join(HERE, "paper", "figures")
OUTCSV = os.path.join(HERE, "results", "context_split_tests.csv")

CTX_INDEP = ["GenePT+cos", "gene2vec+cos", "UCE_ESM+cos", "scGPT+cos",
             "scFoundation+cos", "Geneformer+cos", "GeneCompass+cos", "RegFormer+cos"]
# Computed from the dataset's own cells.
CTX_DEP = ["scGPT_ctx+cos", "scGPT_attn+raw",
           "Geneformer_ctx+cos", "Geneformer_attn+raw",
           "scFoundation_ctx+cos", "scFoundation_attn+raw",
           "GeneCompass_ctx+cos", "GeneCompass_attn+raw",
           "RegFormer_ctx+cos", "scPRINT_ctx+cos", "scPRINT_attn+raw"]
GROUPS = [("context-independent", CTX_INDEP), ("context-dependent", CTX_DEP)]
MARK = "CSCORE_stat+raw"

C_INDEP, C_DEP = "#4C78A8", "#F28E2B"
C_MARK, LS_MARK = "#E15759", (0, (5, 2.5))
INK, MUTED, GRID = B.INK, B.INK_MUTED, B.GRID
BG = {"go": "#f2f5f9", "go03": "#f2f5f9", "pert": "#fbf5f1"}

GO_ORDER = list(B.SELECTED_GO_ORDER)
PERT_ORDER = list(B.SELECTED_PERT_ORDER)
ARMS = [("Density sweep", False, "cos_"), ("Top-K sweep", True, "topk_cos_")]
FAMILIES = ["go", "go03", "pert"]
FAM_LABEL = {"go": "GO reference, Jaccard > 0.1", "go03": "GO reference, Jaccard > 0.3",
             "pert": "Perturb-seq evidence"}
BLOCK_LABEL = {"go": "GO evaluation", "go03": "GO evaluation",
               "pert": "Perturb-seq evaluation"}
SHORT = {"go_or": "Fisher OR", "go_auroc": "AUROC", "go_auprc": "AUPRC",
         "de_or": "DE Fisher OR", "de_auroc": "DE AUROC",
         "enrich_sig_rate": "DE-overlap sig."}


def set_arm(topk):
    """Point plot_go_boxplots at one sweep arm; its loaders read these as globals."""
    B.TOPK = topk
    B.RESULTS = os.path.join(HERE, "results", "topk" if topk else "")
    B.SWEEP_COL = "top_k" if topk else "target_density"
    # MARK is in neither group but has to be loaded: it is the reference line.
    B.METHODS = CTX_INDEP + CTX_DEP + [MARK]
    B.BASELINE = "CSCORE+raw"          # loaded but unused; keeps load()'s reindex happy


def metrics_of(family):
    if family == "pert":
        return [(k, B.SELECTED_PERT[k]) for k in PERT_ORDER]
    if family == "go03":
        return [(k, B.SELECTED_GO03[k]) for k in GO_ORDER]
    return [(k, B.SELECTED_GO[k]) for k in GO_ORDER]


def cliffs_delta(x, y):
    """P(x > y) - P(x < y); +1 means every x beats every y."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    gt = sum((xi > y).sum() for xi in x)
    lt = sum((xi < y).sum() for xi in x)
    return (gt - lt) / (len(x) * len(y))


def rank_biserial(dep, indep):
    """Matched-pairs rank-biserial r: the signed-rank statistic on -1..1."""
    d = np.asarray(dep, float) - np.asarray(indep, float)
    d = d[d != 0]
    if not len(d):
        return np.nan
    r = rankdata(np.abs(d))
    pos, neg = r[d > 0].sum(), r[d < 0].sum()
    return float((pos - neg) / (pos + neg))


MIN_GROUP_COVERAGE = 0.75


def compare(wide):
    """Both tests + effect sizes for one metric's dataset x method table."""
    indep, dep = wide[CTX_INDEP], wide[CTX_DEP]
    enough = ((indep.notna().sum(axis=1) >= np.ceil(MIN_GROUP_COVERAGE * len(CTX_INDEP)))
              & (dep.notna().sum(axis=1) >= np.ceil(MIN_GROUP_COVERAGE * len(CTX_DEP))))
    dropped = sorted(wide.index[~enough & (indep.notna().any(axis=1)
                                           | dep.notna().any(axis=1))])
    indep, dep = indep[enough], dep[enough]
    # paired: one value per dataset per group (mean over that group's methods)
    pair = pd.DataFrame({"indep": indep.mean(axis=1, skipna=True),
                         "dep": dep.mean(axis=1, skipna=True)}).dropna()
    p_pair, med_diff, r_pair = np.nan, np.nan, np.nan
    if len(pair) >= 3:
        med_diff = float((pair["dep"] - pair["indep"]).median())
        p_pair = float(wilcoxon(pair["dep"], pair["indep"]).pvalue)
        r_pair = rank_biserial(pair["dep"], pair["indep"])
    # method-level: one value per method (mean over datasets)
    m_indep = indep.mean(axis=0, skipna=True).dropna()
    m_dep = dep.mean(axis=0, skipna=True).dropna()
    p_mw, delta = np.nan, np.nan
    if len(m_indep) >= 2 and len(m_dep) >= 2:
        p_mw = float(mannwhitneyu(m_dep, m_indep, alternative="two-sided").pvalue)
        delta = cliffs_delta(m_dep, m_indep)
    mark = (wide[MARK].reindex(pair.index).dropna() if MARK in wide
            else pd.Series(dtype=float))
    return dict(pair=pair, p_pair=p_pair, med_diff=med_diff, r_pair=r_pair,
                n_pair=len(pair), dropped_low_coverage=dropped, mark=mark,
                m_indep=m_indep, m_dep=m_dep, p_mw=p_mw, delta=delta)


def bh(p):
    """Benjamini-Hochberg q-values; NaNs pass through."""
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    v = p[ok]
    if not len(v):
        return q
    order = np.argsort(v)
    ranked = v[order] * len(v) / (np.arange(len(v)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1.0)
    out = np.empty(len(v))
    out[order] = ranked
    q[ok] = out
    return q


def fmt_p(p):
    if not np.isfinite(p):
        return "n/a"
    return f"p = {p:.3f}" if p >= 1e-3 else f"p = {p:.1e}"


def draw_panel(ax, res, cfg, key, compact=False, fs=1.0):
    """Paired slope plot + a box per group, with both p-values annotated."""
    pair = res["pair"]
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, lw=0.8)

    if cfg.get("ref") is not None:
        ax.axhline(cfg["ref"], color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)

    cols = [pair["indep"].values, pair["dep"].values]
    bp = ax.boxplot(cols, positions=[0, 1], widths=0.5, showfliers=False,
                    patch_artist=True, medianprops=dict(lw=1.8),
                    whiskerprops=dict(lw=1.0), capprops=dict(lw=1.0), zorder=2)
    for i, c in enumerate((C_INDEP, C_DEP)):
        bp["boxes"][i].set(facecolor=c, alpha=0.85, edgecolor=INK, lw=1.4)
        bp["medians"][i].set_color(INK)
        for k in ("whiskers", "caps"):
            for art in bp[k][2 * i:2 * i + 2]:
                art.set_color(INK)

    # one thin line per dataset: this is exactly what the paired test ranks
    for a, b in zip(pair["indep"], pair["dep"]):
        ax.plot([0.28, 0.72], [a, b], color=MUTED, alpha=0.35, lw=0.8, zorder=3)
    ax.scatter(np.full(len(pair), 0.28), pair["indep"], s=16, color=C_INDEP,
               alpha=0.8, linewidths=0.5, edgecolors="white", zorder=4)
    ax.scatter(np.full(len(pair), 0.72), pair["dep"], s=16, color=C_DEP,
               alpha=0.8, linewidths=0.5, edgecolors="white", zorder=4)

    mark = res.get("mark")
    if mark is not None and len(mark):
        v = float(mark.median())
        ax.axhline(v, color=C_MARK, lw=1.6, ls=LS_MARK, zorder=5)
        if not compact:
            tag = "CS-CORE" + (f" ($n$ = {len(mark)})"
                               if len(mark) != res["n_pair"] else "")
            ax.annotate(tag, xy=(-0.5, v), xycoords="data",
                        xytext=(2, 3), textcoords="offset points", fontsize=7.2 * fs,
                        color=C_MARK, ha="left", va="bottom", zorder=6)

    if cfg.get("symlog"):
        ax.set_yscale("symlog", linthresh=1.0, linscale=0.5)
        ax.set_yticks([0, 1, 10, 100])
        ax.set_yticklabels(["0", "1", "10", "100"])

    ax.set_xlim(-0.55, 1.55)
    ax.set_xticks([0, 1])
    if compact:
        ax.set_xticklabels([])
        ax.tick_params(axis="x", length=0)
    else:
        ax.set_xticklabels(["context-\nindependent", "context-\ndependent"],
                           fontsize=8 * fs, color=INK)
    ax.tick_params(axis="y", labelsize=plt.rcParams["font.size"] * fs)
    if not compact:
        ax.set_ylabel(cfg["label"], fontsize=9 * fs, color=INK)
    ax.set_title(SHORT.get(key, key), fontsize=(7.5 if compact else 10.5) * fs,
                 color=INK, pad=(16 if compact else 34) * fs)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    star = " *" if np.isfinite(res.get("q_pair", np.nan)) and res["q_pair"] < 0.05 else ""
    txt = (f"{fmt_p(res['p_pair'])}{star}" if compact else
           (f"paired Wilcoxon\n{fmt_p(res['p_pair'])}{star}"
            f"\n$n$ = {res['n_pair']} datasets"))
    ax.annotate(txt, xy=(0.5, 1.005), xycoords="axes fraction", ha="center",
                va="bottom", fontsize=8.2 * fs, color=MUTED, linespacing=1.35)


def setting_figure(arm_label, prefix, family, results, cfgs):
    keys = list(results)
    n = len(keys)
    fig, axes = plt.subplots(1, n, figsize=(2.85 * n + 0.6, 4.6))
    axes = np.atleast_1d(axes)
    for ax, k in zip(axes, keys):
        draw_panel(ax, results[k], cfgs[k], k)
    fig.suptitle(f"{arm_label} · {FAM_LABEL[family]} — context-dependent vs "
                 f"context-independent methods", fontsize=12.5, color=INK, y=1.0)
    handles = [Line2D([], [], marker="o", ls="", color=C_INDEP,
                      label=f"context-independent ({len(CTX_INDEP)} static embeddings)"),
               Line2D([], [], marker="o", ls="", color=C_DEP,
                      label=f"context-dependent ({len(CTX_DEP)}: {M.CTX} / {M.ATTN} products)"),
               Line2D([], [], color=C_MARK, lw=1.6, ls=LS_MARK,
                      label="CS-CORE (co-expression baseline), median across "
                            "datasets — held out of both groups"),
               Line2D([], [], color=MUTED, alpha=0.5, lw=0.9,
                      label="one dataset (group mean), paired across the two groups "
                            "(paired within each panel; $n$ printed per panel)")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.5, -0.10))
    fig.tight_layout(rect=(0, 0.02, 1, 0.94))
    out = os.path.join(FIGDIR, f"ctxsplit_{prefix}{family}.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))


def combined_figure(arm_label, prefix, families, per_family):
    """The GO and perturb-seq settings of one arm side by side, as a single wide strip."""
    blocks = [(fam, list(per_family[fam][0])) for fam in families]
    n = sum(len(k) for _, k in blocks)

    panels = [(fam, k) for fam, keys in blocks for k in keys]
    local_q = bh([per_family[fam][0][k]["p_pair"] for fam, k in panels])
    res_local = {(fam, k): {**per_family[fam][0][k], "q_pair": q}
                 for (fam, k), q in zip(panels, local_q)}

    fs = 2.0
    fig, axes = plt.subplots(1, n, figsize=(2.5 * n + 0.5, 3.9))
    axes = np.atleast_1d(axes)
    i, spans = 0, []
    for fam, keys in blocks:
        cfgs = per_family[fam][1]
        for k in keys:
            draw_panel(axes[i], res_local[(fam, k)], cfgs[k], k, compact=True, fs=fs)
            i += 1
        spans.append((fam, i - len(keys), i - 1))

    handles = [Line2D([], [], marker="o", ls="", color=C_INDEP,
                      label="context-independent"),
               Line2D([], [], marker="o", ls="", color=C_DEP,
                      label="context-dependent"),
               Line2D([], [], color=C_MARK, lw=1.6, ls=LS_MARK, label="CS-CORE")]
    leg = fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
                     fontsize=9 * fs, handletextpad=0.6, columnspacing=1.8)
    fig.tight_layout(rect=(0, 0.02, 1, 0.92))

    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    tb = [inv.transform_bbox(ax.get_tightbbox(rend)) for ax in axes]
    leg.set_bbox_to_anchor((0.5, min(b.y0 for b in tb) - 0.035),
                           transform=fig.transFigure)
    for fam, a, b in spans:
        pos = (axes[a].get_position().x0 + axes[b].get_position().x1) / 2
        fig.text(pos, 0.945, BLOCK_LABEL[fam], ha="center", va="bottom",
                 fontsize=9.5 * fs, color=INK)

    out = os.path.join(FIGDIR, f"ctxsplit_{prefix}{'_'.join(families)}.png")
    # Print resolution: this is the strip that goes in the paper.
    fig.savefig(out, dpi=600, bbox_inches="tight")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))


def summary_figure(rows, out="ctxsplit_summary.png", title=None, a4=False):
    """One axis per comparison: paired rank-biserial r + the paired p."""
    d = pd.DataFrame(rows)
    d = d.iloc[::-1].reset_index(drop=True)          # first comparison at the top
    y = np.arange(len(d))
    fs = dict(lab=8.5, p=7.8, head=8.5, xlab=9.5, title=12.5, note=8.2)
    if a4:
        fs = dict(lab=7.0, p=6.4, head=7.0, xlab=7.5, title=9.5, note=6.6)
    fig, ax = plt.subplots(figsize=(7.3, 0.235 * len(d) + 1.5) if a4 else
                           (11.2, 0.30 * len(d) + 1.9))
    ax.set_axisbelow(True)
    ax.xaxis.grid(True, color=GRID, lw=0.8)
    ax.axvline(0, color=MUTED, lw=1.0)

    for i, r in d.iterrows():
        ax.plot([0, r["r_pair"]], [i, i], color=MUTED, alpha=0.35, lw=0.9, zorder=2)
    sig = d["q_pair"] < 0.05
    colour = np.where(d["r_pair"] >= 0, C_DEP, C_INDEP)
    ax.scatter(d["r_pair"], y, s=np.where(sig, 62, 34), c=colour,
               edgecolors=np.where(sig, INK, "white"), linewidths=np.where(sig, 1.1, 0.6),
               zorder=4)

    # separator between the six settings
    for i in range(1, len(d)):
        if d.loc[i, "setting"] != d.loc[i - 1, "setting"]:
            ax.axhline(i - 0.5, color=GRID, lw=1.2)

    # with one arm on the figure the arm name is on every row -- it moves to the title
    one_arm = d["arm"].nunique() == 1
    labels = []
    for _, r in d.iterrows():
        setting = r["setting"]
        if one_arm:
            setting = setting.split(" · ", 1)[1]
        labels.append(f"{setting}  ·  {SHORT.get(r['metric'], r['metric'])}")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=fs["lab"], color=INK)
    ax.set_ylim(-0.8, len(d) - 0.2)
    ax.set_xlim(-1.05, 1.05)
    ax.set_xlabel("paired effect size: matched-pairs rank-biserial $r$   "
                  "($+1$ = context-dependent higher on every dataset)",
                  fontsize=fs["xlab"], color=INK)
    ax.set_title(title or "Do the two groups differ?  All 30 metric × setting "
                 "comparisons", fontsize=fs["title"], color=INK, pad=30)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)

    # paired-Wilcoxon p column to the right of the axis
    ax.annotate("paired Wilcoxon\np  ($n$ per metric)", xy=(1.09, 1.005),
                xycoords="axes fraction", ha="center", va="bottom", fontsize=fs["head"],
                color=INK, linespacing=1.3)
    for i, r in d.iterrows():
        q = r["q_pair"]
        mark = " *" if np.isfinite(q) and q < 0.05 else ""
        ax.annotate(f"{fmt_p(r['p_pair'])[4:]}{mark}", xy=(1.09, i),
                    xycoords=("axes fraction", "data"), ha="center", va="center",
                    fontsize=fs["p"], color=INK if mark else MUTED)
    ax.annotate("$r > 0$: context-dependent scores higher.  Larger + outlined dot = "
                "BH-FDR $q < 0.05$ (computed over all 30 comparisons).",
                xy=(0, 0), xycoords="axes fraction", xytext=(0, -54),
                textcoords="offset points", ha="left", va="top", fontsize=fs["note"],
                color=MUTED)

    path = os.path.join(FIGDIR, "a4" if a4 else "", out)
    fig.savefig(path, dpi=300 if a4 else 150, bbox_inches="tight")
    plt.close(fig)
    print("saved ->", os.path.relpath(path, HERE))


def main():
    rows, per_setting = [], {}
    for arm_label, topk, prefix in ARMS:
        set_arm(topk)
        for family in FAMILIES:
            res, cfgs = {}, {}
            for key, cfg in metrics_of(family):
                wide = B.load(cfg)
                r = compare(wide)
                res[key], cfgs[key] = r, cfg
                rows.append(dict(setting=f"{arm_label} · {FAM_LABEL[family]}",
                                 arm=arm_label, family=family, metric=key,
                                 n_pair=r["n_pair"], median_diff=r["med_diff"],
                                 r_pair=r["r_pair"], p_pair=r["p_pair"],
                                 p_mw=r["p_mw"], delta=r["delta"],
                                 mean_indep=float(r["m_indep"].mean()),
                                 mean_dep=float(r["m_dep"].mean())))
            per_setting[(arm_label, prefix, family)] = (res, cfgs)

    # BH across all 30 comparisons, separately per test
    q_pair = bh([r["p_pair"] for r in rows])
    q_mw = bh([r["p_mw"] for r in rows])
    for r, a, b in zip(rows, q_pair, q_mw):
        r["q_pair"], r["q_mw"] = a, b
    by_key = {(r["arm"], r["family"], r["metric"]): r for r in rows}
    for (arm_label, prefix, family), (res, cfgs) in per_setting.items():
        for key, r in res.items():
            src = by_key[(arm_label, family, key)]
            r["q_pair"], r["q_mw"] = src["q_pair"], src["q_mw"]
        setting_figure(arm_label, prefix, family, res, cfgs)

    # The strict-GO and perturb-seq settings of each arm, on one wide strip.
    for arm_label, topk, prefix in ARMS:
        combined_figure(arm_label, prefix, ["go03", "pert"],
                        {f: per_setting[(arm_label, prefix, f)] for f in ("go03", "pert")})

    summary_figure(rows)
    sub = [r for r in rows if r["arm"] == "Top-K sweep" and r["family"] in ("go03", "pert")]
    for a4 in (False, True):
        summary_figure(sub, out="ctxsplit_summary_topk_go03_pert.png", a4=a4,
                       title="Top-K sweep \u2014 GO reference (Jaccard $>0.3$) and "
                             "perturb-seq evidence")
    pd.DataFrame(rows).to_csv(OUTCSV, index=False)
    print("saved ->", os.path.relpath(OUTCSV, HERE))


if __name__ == "__main__":
    main()
