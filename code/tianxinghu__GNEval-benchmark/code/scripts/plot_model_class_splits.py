#!/usr/bin/env python
"""Compare four method-class groupings with the context-split test."""
import os
import sys
import textwrap

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "scripts"))
import method_labels as M                                     # noqa: E402
import plot_go_boxplots as B
import plot_context_split as CS       # compare(), bh(), fmt_p(), the metric configs

FIGDIR = os.path.join(HERE, "paper", "figures")
OUTCSV = os.path.join(HERE, "results", "model_class_split_tests.csv")

SC_FM_STATIC = ["scGPT+cos", "scFoundation+cos", "Geneformer+cos", "GeneCompass+cos"]
SC_FM_CTX = ["scGPT_ctx+cos", "scFoundation_ctx+cos",
             "Geneformer_ctx+cos", "GeneCompass_ctx+cos"]
SC_FM_ALL = [m for e in ("scGPT", "scFoundation", "Geneformer", "GeneCompass")
             for m in [f"{e}+cos"] + B.CONTEXTUAL_EXTRA[e]]

# (key, title, (label A, methods A), (label B, methods B), one-line note)
CONTRASTS = [
    ("corpus",
     "Pretraining corpus: single-cell transcriptomes vs text / protein priors",
     ("single-cell pretrained", SC_FM_STATIC),
     ("text / protein prior", ["GenePT+cos", "UCE_ESM+cos"]),
     "static embeddings only; GenePT = literature via an LLM, UCE_ESM = ESM2 protein embeddings"),
    ("foundation",
     "Single-cell foundation models vs conventional representation learning",
     ("foundation model", SC_FM_STATIC),
     ("gene2vec", ["gene2vec+cos"]),
     "static embeddings only; gene2vec is a co-expression-trained word2vec, not a transformer"),
    ("grn",
     "GRN-aware vs general-purpose foundation models",
     ("GRN-aware", ["scPRINT_ctx+cos", "RegFormer_ctx+cos"]),
     ("general-purpose", SC_FM_CTX),
     "contextual embeddings only, because scPRINT ships no static gene embedding"),
    ("grn_all",
     "GRN-aware vs general-purpose foundation models (all products)",
     ("GRN-aware", ["RegFormer+cos", "RegFormer_ctx+cos",
                    "scPRINT_ctx+cos", "scPRINT_attn+raw"]),
     ("general-purpose", SC_FM_ALL),
     "sensitivity: every static / contextual / attention row of each model, so the "
     "groups are no longer matched on the context axis"),
    ("corpus_noscf",
     "Pretraining corpus, scFoundation dropped",
     ("single-cell pretrained", [m for m in SC_FM_STATIC if "scFoundation" not in m]),
     ("text / protein prior", ["GenePT+cos", "UCE_ESM+cos"]),
     "sensitivity: scFoundation's static embedding scores at or below chance on every "
     "reference, so the primary contrast is re-run without it"),
    ("foundation_noscf",
     "Foundation models vs gene2vec, scFoundation dropped",
     ("foundation model", [m for m in SC_FM_STATIC if "scFoundation" not in m]),
     ("gene2vec", ["gene2vec+cos"]),
     "sensitivity: same reason as corpus_noscf"),
    ("pretrained",
     "Pretrained representations vs co-expression inferred from the data",
     ("pretrained embedding", SC_FM_STATIC),
     ("CS-CORE", ["CSCORE+raw"]),
     "CS-CORE's co-expression estimate as the edge score, computed on each dataset's own cells"),
    ("pretrained_all",
     "Pretrained representations vs co-expression inferred from the data (all variants)",
     ("pretrained embedding", SC_FM_STATIC + ["GenePT+cos", "gene2vec+cos", "UCE_ESM+cos"]),
     ("CS-CORE", ["CSCORE+raw", "CSCORE_cos+cos", "CSCORE_stat+raw", "CSCORE_p+raw"]),
     "sensitivity: all eight static embeddings against all four CS-CORE read-outs"),
]
PRIMARY = ["corpus", "foundation", "grn", "pretrained"]

C_A, C_B = B.C_RAW, B.C_GAUSS
INK, MUTED, GRID = B.INK, B.INK_MUTED, B.GRID
BG = CS.BG
FAM_LABEL, SHORT, ARMS, FAMILIES = CS.FAM_LABEL, CS.SHORT, CS.ARMS, CS.FAMILIES
FAM_SHORT = {"go": "GO  J>0.1", "go03": "GO  J>0.3", "pert": "perturb-seq"}


def set_arm(topk, methods):
    B.TOPK = topk
    B.RESULTS = os.path.join(HERE, "results", "topk" if topk else "")
    B.SWEEP_COL = "top_k" if topk else "target_density"
    B.METHODS = list(methods)
    B.BASELINE = "__unused__"        # kept out of METHODS so reindex stays unique


def compare(wide, ga, gb):
    """CS.compare with the two group lists swapped in; r > 0 = group A higher."""
    CS.CTX_INDEP, CS.CTX_DEP = list(gb), list(ga)      # dep is the +1 side
    return CS.compare(wide)


def draw_panel(ax, res, cfg, key, la, lb):
    pair = res["pair"]
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    if cfg.get("ref") is not None:
        ax.axhline(cfg["ref"], color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)

    bp = ax.boxplot([pair["dep"].values, pair["indep"].values], positions=[0, 1],
                    widths=0.5, showfliers=False, patch_artist=True,
                    medianprops=dict(lw=1.8), whiskerprops=dict(lw=1.0),
                    capprops=dict(lw=1.0), zorder=2)
    for i, c in enumerate((C_A, C_B)):
        bp["boxes"][i].set(facecolor=c, alpha=0.16, edgecolor=c, lw=1.4)
        bp["medians"][i].set_color(c)
        for k in ("whiskers", "caps"):
            for art in bp[k][2 * i:2 * i + 2]:
                art.set_color(c)
    for a, b in zip(pair["dep"], pair["indep"]):
        ax.plot([0.28, 0.72], [a, b], color=MUTED, alpha=0.35, lw=0.8, zorder=3)
    ax.scatter(np.full(len(pair), 0.28), pair["dep"], s=16, color=C_A, alpha=0.8,
               linewidths=0.5, edgecolors="white", zorder=4)
    ax.scatter(np.full(len(pair), 0.72), pair["indep"], s=16, color=C_B, alpha=0.8,
               linewidths=0.5, edgecolors="white", zorder=4)

    if cfg.get("symlog"):
        ax.set_yscale("symlog", linthresh=1.0, linscale=0.5)
        ax.set_yticks([0, 1, 10, 100])
        ax.set_yticklabels(["0", "1", "10", "100"])
    ax.set_xlim(-0.55, 1.55)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([la.replace(" ", "\n", 1), lb.replace(" ", "\n", 1)],
                       fontsize=8, color=INK)
    ax.set_ylabel(cfg["label"], fontsize=9, color=INK)
    ax.set_title(SHORT.get(key, key), fontsize=10.5, color=INK, pad=34)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    star = " *" if np.isfinite(res.get("q_pair", np.nan)) and res["q_pair"] < 0.05 else ""
    ax.annotate(f"paired Wilcoxon\n{CS.fmt_p(res['p_pair'])}{star}"
                f"\n$n$ = {res['n_pair']} datasets",
                xy=(0.5, 1.005), xycoords="axes fraction", ha="center", va="bottom",
                fontsize=8.2, color=MUTED, linespacing=1.35)


def strip_figure(con, arm_label, prefix, families, per_family):
    """One arm's GO(J>0.3) and perturb-seq panels on a single wide strip."""
    key, title, (la, ma), (lb, mb), note = con
    blocks = [(fam, list(per_family[fam][0])) for fam in families]
    n = sum(len(k) for _, k in blocks)
    panels = [(fam, k) for fam, keys in blocks for k in keys]
    local_q = CS.bh([per_family[fam][0][k]["p_pair"] for fam, k in panels])
    res_local = {(f, k): {**per_family[f][0][k], "q_pair": q}
                 for (f, k), q in zip(panels, local_q)}

    fig, axes = plt.subplots(1, n, figsize=(2.85 * n + 0.6, 5.0))
    axes = np.atleast_1d(axes)
    i, spans = 0, []
    for fam, keys in blocks:
        for k in keys:
            draw_panel(axes[i], res_local[(fam, k)], per_family[fam][1][k], k, la, lb)
            i += 1
        spans.append((fam, i - len(keys), i - 1))

    fig.suptitle(f"{arm_label} — {title}", fontsize=13, color=INK, y=0.995)
    handles = [Line2D([], [], marker="o", ls="", color=C_A,
                      label=f"{la} ({len(ma)}: {', '.join(M.reading(x) for x in ma)})"),
               Line2D([], [], marker="o", ls="", color=C_B,
                      label=f"{lb} ({len(mb)}: {', '.join(M.reading(x) for x in mb)})"),
               Line2D([], [], color=MUTED, alpha=0.5, lw=0.9,
                      label="one dataset (group mean), paired across the two groups"),
               Line2D([], [], ls="", marker="$*$", ms=8, color=INK,
                      label=f"BH-FDR $q<0.05$ over the {n} comparisons shown")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.5, -0.10))
    fig.tight_layout(rect=(0, 0.02, 1, 0.86))
    for ax in axes:
        ax.set_facecolor("none")
    cuts = [0.0] + [(axes[b].get_position().x1 + axes[a2].get_position().x0) / 2
                    for (_, _, b), (_, a2, _) in zip(spans, spans[1:])] + [1.0]
    for (fam, a, b), xl, xr in zip(spans, cuts, cuts[1:]):
        fig.add_artist(plt.Rectangle((xl, 0.055), xr - xl, 0.885,
                                     transform=fig.transFigure, zorder=-5,
                                     facecolor=BG[fam], edgecolor="none"))
        pos = (axes[a].get_position().x0 + axes[b].get_position().x1) / 2
        fig.text(pos, 0.90, FAM_LABEL[fam], ha="center", va="bottom", fontsize=11.5,
                 color=INK)
    out = os.path.join(FIGDIR, f"classsplit_{key}_{prefix}{'_'.join(families)}.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("saved ->", os.path.relpath(out, HERE))


def wrap(text, width=118):
    return "\n    ".join(textwrap.wrap(text, width))


def summary_figure(con, rows, out, title=None, a4=False):
    key, ctitle, (la, ma), (lb, mb), note = con
    d = pd.DataFrame(rows).iloc[::-1].reset_index(drop=True)
    y = np.arange(len(d))
    fs = dict(lab=8.5, p=7.8, head=8.5, xlab=9.5, title=12.5, note=8.2)
    if a4:
        fs = dict(lab=7.0, p=6.4, head=7.0, xlab=7.5, title=9.5, note=6.6)
    fig, ax = plt.subplots(figsize=(7.3, 0.235 * len(d) + 1.9) if a4 else
                           (11.2, 0.30 * len(d) + 2.3))
    ax.set_axisbelow(True)
    ax.xaxis.grid(True, color=GRID, lw=0.8)
    ax.axvline(0, color=MUTED, lw=1.0)
    for i, r in d.iterrows():
        ax.plot([0, r["r_pair"]], [i, i], color=MUTED, alpha=0.35, lw=0.9, zorder=2)
    sig = d["q_pair"] < 0.05
    colour = np.where(d["r_pair"] >= 0, C_A, C_B)
    ax.scatter(d["r_pair"], y, s=np.where(sig, 62, 34), c=colour,
               edgecolors=np.where(sig, INK, "white"),
               linewidths=np.where(sig, 1.1, 0.6), zorder=4)
    for i in range(1, len(d)):
        if d.loc[i, "setting"] != d.loc[i - 1, "setting"]:
            ax.axhline(i - 0.5, color=GRID, lw=1.2)
    one_arm = d["arm"].nunique() == 1
    labels = []
    for _, r in d.iterrows():
        setting = r["setting"].split(" · ", 1)[1] if one_arm else r["setting"]
        labels.append(f"{setting}  ·  {SHORT.get(r['metric'], r['metric'])}")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=fs["lab"], color=INK)
    ax.set_ylim(-0.8, len(d) - 0.2)
    ax.set_xlim(-1.05, 1.05)
    ax.set_xlabel(f"paired effect size: matched-pairs rank-biserial $r$   "
                  f"($+1$ = {la} higher on every dataset)",
                  fontsize=fs["xlab"], color=INK)
    ax.set_title(title or ctitle, fontsize=fs["title"], color=INK, pad=30)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.annotate("paired Wilcoxon\np  ($n$ per metric)", xy=(1.09, 1.005),
                xycoords="axes fraction", ha="center", va="bottom", fontsize=fs["head"],
                color=INK, linespacing=1.3)
    for i, r in d.iterrows():
        mark = " *" if np.isfinite(r["q_pair"]) and r["q_pair"] < 0.05 else ""
        ax.annotate(f"{CS.fmt_p(r['p_pair'])[4:]}{mark}", xy=(1.09, i),
                    xycoords=("axes fraction", "data"), ha="center", va="center",
                    fontsize=fs["p"], color=INK if mark else MUTED)
    ax.annotate(f"$r>0$: {la} scores higher; $r<0$: {lb} does.  Larger + outlined dot = "
                f"BH-FDR $q<0.05$ over this contrast's 18 comparisons.\n"
                + wrap(f"{la}: {', '.join(M.reading(x) for x in ma)}") + "\n"
                + wrap(f"{lb}: {', '.join(M.reading(x) for x in mb)}") + "\n" + wrap(note),
                xy=(0, 0), xycoords="axes fraction", xytext=(0, -54),
                textcoords="offset points", ha="left", va="top", fontsize=fs["note"],
                color=MUTED, linespacing=1.5)
    path = os.path.join(FIGDIR, "a4" if a4 else "", out)
    fig.savefig(path, dpi=300 if a4 else 150, bbox_inches="tight")
    plt.close(fig)
    print("saved ->", os.path.relpath(path, HERE))


def overview_figure(rows, contrasts, out="classsplit_overview.png", a4=False):
    """r for every contrast x comparison as one grid; sign is per-contrast."""
    d = pd.DataFrame(rows)
    d = d[d["contrast"].isin([c[0] for c in contrasts])]
    cols = [(a, f, m) for a, _, _ in ARMS for f in FAMILIES
            for m in (CS.GO_ORDER if f != "pert" else CS.PERT_ORDER)]
    keys = [c[0] for c in contrasts]
    M = np.full((len(keys), len(cols)), np.nan)
    Q = np.full((len(keys), len(cols)), np.nan)
    for i, k in enumerate(keys):
        sub = d[d["contrast"] == k].set_index(["arm", "family", "metric"])
        for j, c in enumerate(cols):
            if c in sub.index:
                M[i, j] = sub.loc[c, "r_pair"]
                Q[i, j] = sub.loc[c, "q_pair"]
    fs = 7.0 if a4 else 8.5
    fig, ax = plt.subplots(figsize=(7.3, 0.42 * len(keys) + 2.4) if a4 else
                           (13.5, 0.62 * len(keys) + 3.0))
    im = ax.imshow(M, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    for i in range(len(keys)):
        for j in range(len(cols)):
            if not np.isfinite(M[i, j]):
                continue
            star = "*" if np.isfinite(Q[i, j]) and Q[i, j] < 0.05 else ""
            ax.text(j, i, f"{M[i, j]:+.2f}{star}", ha="center", va="center",
                    fontsize=fs - 0.6,
                    color="white" if abs(M[i, j]) > 0.6 else INK)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([SHORT.get(m, m).replace("DE ", "").replace("-overlap sig.",
                        "-overlap\nsig. rate") for _, _, m in cols],
                       fontsize=fs - 1.2, color=INK)
    # family header over each block of three metrics
    for j0 in range(0, len(cols), 3):
        fam = cols[j0][1]
        ax.annotate(FAM_SHORT[fam], xy=(j0 + 1, -0.5), xycoords="data",
                    xytext=(0, 8), textcoords="offset points", ha="center",
                    va="bottom", fontsize=fs, color=INK)
    ax.set_yticks(range(len(keys)))
    lut = {c[0]: c for c in contrasts}
    ax.set_yticklabels([f"{lut[k][2][0]}\nvs {lut[k][3][0]}"
                        + ("" if k in PRIMARY else
                           "\n(sensitivity: " + ("all products)" if k.endswith("_all")
                                                else "no scFoundation)"))
                        for k in keys], fontsize=fs, color=INK)
    for j in range(1, len(cols)):
        if cols[j][:2] != cols[j - 1][:2]:
            ax.axvline(j - 0.5, color="white", lw=2.5 if cols[j][0] == cols[j-1][0] else 5)
    for i in range(1, len(keys)):
        ax.axhline(i - 0.5, color="white", lw=2.5)
    half = len(cols) / 2
    for x, lab in ((half / 2 - 0.5, ARMS[0][0]), (half + half / 2 - 0.5, ARMS[1][0])):
        ax.annotate(lab, xy=(x, -0.5), xycoords=("data", "data"), xytext=(0, 30),
                    textcoords="offset points", ha="center", va="bottom",
                    fontsize=fs + 1.5, color=INK)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.015)
    cb.set_label("paired rank-biserial $r$  (+ = first-named group higher)",
                 fontsize=fs - 0.5, color=INK)
    cb.outline.set_visible(False)
    ax.set_title("Method-class contrasts — every metric × setting",
                 fontsize=fs + 4, color=INK, pad=48)
    ax.annotate("* = BH-FDR $q<0.05$ within that contrast's 18 comparisons. "
                "Each row is its own paired Wilcoxon over the 14-dataset panel;\n"
                "the sign is oriented to the row's first-named group.",
                xy=(0, 0), xycoords="axes fraction", xytext=(0, -34),
                textcoords="offset points", annotation_clip=False, ha="left",
                va="top", fontsize=fs - 1, color=MUTED)
    fig.tight_layout()
    path = os.path.join(FIGDIR, "a4" if a4 else "", out)
    fig.savefig(path, dpi=300 if a4 else 150, bbox_inches="tight")
    plt.close(fig)
    print("saved ->", os.path.relpath(path, HERE))


def main():
    rows = []
    for con in CONTRASTS:
        key, title, (la, ma), (lb, mb), note = con
        per_setting, crows = {}, []
        for arm_label, topk, prefix in ARMS:
            set_arm(topk, ma + mb)
            for family in FAMILIES:
                res, cfgs = {}, {}
                for mkey, cfg in CS.metrics_of(family):
                    r = compare(B.load(cfg), ma, mb)
                    res[mkey], cfgs[mkey] = r, cfg
                    crows.append(dict(
                        contrast=key, contrast_title=title, group_a=la, group_b=lb,
                        setting=f"{arm_label} · {FAM_LABEL[family]}",
                        arm=arm_label, family=family, metric=mkey,
                        n_pair=r["n_pair"], median_diff=r["med_diff"],
                        r_pair=r["r_pair"], p_pair=r["p_pair"], p_mw=r["p_mw"],
                        delta=r["delta"], mean_a=float(r["m_dep"].mean()),
                        mean_b=float(r["m_indep"].mean()),
                        dropped=";".join(r["dropped_low_coverage"])))
                per_setting[(arm_label, prefix, family)] = (res, cfgs)
        for r, q in zip(crows, CS.bh([x["p_pair"] for x in crows])):
            r["q_pair"] = q
        by = {(r["arm"], r["family"], r["metric"]): r for r in crows}
        for (arm_label, prefix, family), (res, cfgs) in per_setting.items():
            for mkey, r in res.items():
                r["q_pair"] = by[(arm_label, family, mkey)]["q_pair"]
        for a4 in (False, True):
            summary_figure(con, crows, out=f"classsplit_{key}_summary.png", a4=a4)
        strip_figure(con, "Top-K sweep", "topk_cos_", ["go03", "pert"],
                     {f: per_setting[("Top-K sweep", "topk_cos_", f)]
                      for f in ("go03", "pert")})
        rows += crows

    for a4 in (False, True):
        overview_figure(rows, [c for c in CONTRASTS if c[0] in PRIMARY], a4=a4)
        overview_figure(rows, CONTRASTS, out="classsplit_overview_all.png", a4=a4)
    pd.DataFrame(rows).to_csv(OUTCSV, index=False)
    print("saved ->", os.path.relpath(OUTCSV, HERE))

    d = pd.DataFrame(rows)
    for key, title, (la, _), (lb, _), _ in CONTRASTS:
        print(f"\n=== {title}\n    + = {la} higher, - = {lb} higher")
        s = d[d["contrast"] == key]
        for (arm, fam), g in s.groupby(["arm", "family"], sort=False):
            bits = "  ".join(
                f"{SHORT.get(r['metric'], r['metric'])} r={r['r_pair']:+.2f}"
                f"{'*' if r['q_pair'] < 0.05 else ' '}(n={r['n_pair']})"
                for _, r in g.iterrows())
            print(f"  {arm:<14} {FAM_LABEL[fam]:<28} {bits}")


if __name__ == "__main__":
    main()
