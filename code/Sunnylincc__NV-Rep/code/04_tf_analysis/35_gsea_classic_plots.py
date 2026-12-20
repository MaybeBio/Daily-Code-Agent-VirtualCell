"""Step 35. The three figures every pathway paper uses, drawn from our own result.

Why these three
  The null distribution histograms answer a statistician's question. These answer a reader's. They
  are also the three panels a referee expects to see, so using them means the result is read rather
  than decoded.

  1. The running enrichment plot. The curve every GSEA paper shows, with the black ticks marking
     where the pathway's genes sit in the ranking and the peak marking the enrichment score. If
     the ticks pile up at one end, the pathway is enriched, and that is visible without any
     statistics at all.
  2. The dot plot. One row per pathway, position by enrichment, dot size by how many genes, colour
     by significance. The clusterProfiler figure that appears in most papers.
  3. The leading edge heatmap. The genes actually driving the top pathway, one column per RGC type,
     types ordered from the ones that die to the ones that live. This is the panel that shows a
     reader the raw data behind the enrichment.

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 35_gsea_classic_plots.py
    python 35_gsea_classic_plots.py --direction induction --n-curves 4
    python 35_gsea_classic_plots.py --terms "Cap-dependent Translation Initiation R-HSA-72737"

Run 33_pathway_enrichment.py first. If 34_gsea_label_permutation.py has also been run, its P values
are used on the figures, since those are the ones worth quoting.

Outputs (results/35_classic_plots/)
    p1_enrichment_curves_<direction>    the running enrichment plots
    p2_dotplot_<direction>              the dot plot
    p3_leading_edge_<direction>         the leading edge heatmap
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import json
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.gridspec import GridSpec

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--direction", default="both", choices=["both", "baseline", "induction"])
ap.add_argument("--terms", nargs="+", default=[], help="pathways to draw curves for; by default "
                                                       "the strongest ones from step 33 are used")
ap.add_argument("--n-curves", type=int, default=4)
ap.add_argument("--n-dots", type=int, default=10, help="pathways per end in the dot plot")
ap.add_argument("--n-heat", type=int, default=25, help="leading edge genes in the heatmap")
ap.add_argument("--min-pct", type=float, default=0.05)
ap.add_argument("--exclude-pattern", default="^(Rps|Rpl|Mrps|Mrpl)")
A = ap.parse_args()

ROOT = Path(A.root)
PROC = ROOT / "data" / "processed"
SETS = ROOT / "data" / "gene_sets"
GSEA = ROOT / "results" / "33_pathway_enrichment"
PERM = ROOT / "results" / "34_label_permutation" / "label_permutation.csv"
OUT = ROOT / "results" / "35_classic_plots"
OUT.mkdir(parents=True, exist_ok=True)
EARLY = ["12h", "1d", "2d"]
EPS = 0.05
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"
PINK, LBLUE = "#DFA0A0", "#A8C4E0"


def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        for d in (_P.FONT_DIR, Path("/mnt/c/Windows/Fonts")):
            for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
                if (d / fn).exists():
                    font_manager.fontManager.addfont(str(d / fn))
        have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        raise RuntimeError("Arial font not found. Figures must use Arial; install Arial and re-run.")


require_arial()
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.weight": "bold",
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42,
                     "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)",
                           (OUT / f"{stem}.pdf").read_bytes()))
    if [f for f in fonts if not f.startswith(b"Arial")]:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts")
    print(f"    saved {stem}")


def short(s, n=52):
    s = re.sub(r"\s*R-HSA-\d+$", "", re.sub(r"\s*\(GO:\d+\)$", "", str(s)))
    return s if len(s) <= n else s[:n - 1] + "\u2026"


def wrap(s, n=40):
    s = short(s, 200)
    out, line = [], ""
    for w in s.split():
        if len(line) + len(w) + 1 > n:
            out.append(line)
            line = w
        else:
            line = (line + " " + w).strip()
    out.append(line)
    return "\n".join(out[:2])


# ---------------------------------------------------------------- 1. the ranking
print("[1] rebuilding the ranking")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
pct_df = pd.read_csv(PROC / "pseudobulk_pct.csv.gz", index_col=0, header=[0, 1])
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
y = np.log2(surv.clip(lower=0.02))
have_early = [t for t in EARLY if t in set(mean_df.columns.get_level_values(1))]
use = [t for t in y.index if (t, "control") in mean_df.columns]
yv = y.reindex(use).to_numpy()
ctrl = mean_df.loc[:, [(t, "control") for t in use]].set_axis(use, axis=1)
early = sum(mean_df.loc[:, [(t, p) for t in use]].set_axis(use, axis=1) for p in have_early) \
    / len(have_early)
ind = np.log2((early + EPS) / (ctrl + EPS))
keep = pct_df.max(axis=1) >= A.min_pct
if A.exclude_pattern:
    keep = keep & ~keep.index.to_series().str.match(A.exclude_pattern, case=True).fillna(False)
ctrl = ctrl[keep.reindex(ctrl.index).fillna(False)]
ind = ind[keep.reindex(ind.index).fillna(False)]


def fast_spearman(M, yy):
    R = pd.DataFrame(M).rank(axis=1).to_numpy()
    ry = pd.Series(yy).rank().to_numpy()
    R = R - R.mean(1, keepdims=True)
    ry = ry - ry.mean()
    den = np.sqrt((R ** 2).sum(1) * (ry ** 2).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        return (R @ ry) / np.where(den > 0, den, np.nan)


SRC = {"baseline": ctrl, "induction": ind}
RANK = {d: pd.Series(np.nan_to_num(fast_spearman(np.nan_to_num(M.to_numpy(float)), yv)),
                     index=M.index).sort_values(ascending=False) for d, M in SRC.items()}
print(f"    {len(use)} types, {len(RANK['baseline']):,} genes")

gene_sets = {}
for f in sorted(SETS.glob("*.mouse.json")):
    gene_sets.update(json.loads(f.read_text()))
if not gene_sets:
    raise SystemExit(f"no cached gene sets in {SETS}. Run 33_pathway_enrichment.py first.")
UP = {k.strip().lower(): k for k in gene_sets}
perm = pd.read_csv(PERM) if PERM.exists() else None
if perm is not None:
    print(f"    label permutation P values found, {len(perm)} rows")


def members(term, index):
    key = UP.get(str(term).strip().lower())
    if key is None:
        return None
    want = {str(g).upper() for g in gene_sets[key]}
    return np.array([str(g).upper() in want for g in index])


def running_score(rho, hit):
    w = np.where(hit, np.abs(rho), 0.0)
    tot = w.sum()
    if tot <= 0 or hit.sum() == 0 or hit.all():
        return np.zeros(len(rho)), 0.0, 0
    run = np.cumsum(w / tot - (~hit) / max((~hit).sum(), 1))
    i = int(np.argmax(np.abs(run)))
    return run, float(run[i]), i


DIRS = ["baseline", "induction"] if A.direction == "both" else [A.direction]
for d in DIRS:
    src = GSEA / f"gsea_{d}.csv"
    if not src.exists():
        print(f"    [!] {src.name} not found, skipping {d}")
        continue
    g33 = pd.read_csv(src)
    g33["NES"] = pd.to_numeric(g33["NES"], errors="coerce")
    g33["FDR q-val"] = pd.to_numeric(g33["FDR q-val"], errors="coerce")
    g33 = g33.dropna(subset=["NES"]).sort_values("NES")
    rho = RANK[d]
    rv = rho.to_numpy()

    pbest = {}
    if perm is not None:
        sub = perm[perm.direction == d]
        pbest = dict(zip(sub["Term"], sub["p_label_permutation"]))

    # ------------------------------------------------------------ 2. the running enrichment plot
    if A.terms:
        terms = [t for t in A.terms]
    else:
        n = max(A.n_curves // 2, 1)
        terms = list(g33.head(n)["Term"]) + list(g33.tail(A.n_curves - n)["Term"])
    terms = [t for t in dict.fromkeys(terms) if members(t, rho.index) is not None]
    if terms:
        k = len(terms)
        fig = plt.figure(figsize=(3.5 * k, 4.6))
        gs = GridSpec(3, k, height_ratios=[3.0, 0.45, 1.0], hspace=0.10, wspace=0.30,
                      figure=fig)
        for j, t in enumerate(terms):
            hit = members(t, rho.index)
            run, es, peak = running_score(rv, hit)
            col = RED if es < 0 else BLUE
            ax = fig.add_subplot(gs[0, j])
            ax.plot(run, color=col, lw=1.8)
            ax.axhline(0, color=GREY, lw=0.8)
            ax.axvline(peak, color=col, lw=0.8, ls=":")
            ax.set_xlim(0, len(run))
            ax.set_xticks([])
            ax.tick_params(labelsize=7.5)
            p_txt = f"P {pbest[t]:.3f}" if t in pbest else \
                f"FDR {g33.loc[g33.Term == t, 'FDR q-val'].iloc[0]:.3f}"
            ax.set_title(f"{wrap(t)}\nES {es:+.2f}, {p_txt}, {int(hit.sum())} genes", fontsize=8.5)
            if j == 0:
                ax.set_ylabel("running enrichment score", fontsize=8.5)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)

            axb = fig.add_subplot(gs[1, j])
            axb.vlines(np.flatnonzero(hit), 0, 1, color=INK, lw=0.5)
            axb.set_xlim(0, len(run))
            axb.set_xticks([])
            axb.set_yticks([])
            for sp in axb.spines.values():
                sp.set_visible(False)

            axr = fig.add_subplot(gs[2, j])
            axr.fill_between(np.arange(len(rv)), rv, 0, color=LBLUE, lw=0)
            axr.fill_between(np.arange(len(rv)), np.minimum(rv, 0), 0, color=PINK, lw=0)
            axr.axhline(0, color=GREY, lw=0.6)
            axr.set_xlim(0, len(rv))
            axr.tick_params(labelsize=7)
            axr.set_xlabel("ranked genes", fontsize=8)
            if j == 0:
                axr.set_ylabel("rho", fontsize=8)
            for sp in ("top", "right"):
                axr.spines[sp].set_visible(False)
        fig.suptitle(("Uninjured level" if d == "baseline" else "Injury induction")
                     + "  |  left of the plot: higher where cells survive.  right: higher where "
                       "they die", fontsize=10.5, y=1.0)
        save(fig, f"p1_enrichment_curves_{d}")

    # ------------------------------------------------------------ 3. the dot plot
    sub = pd.concat([g33.head(A.n_dots), g33.tail(A.n_dots)]).drop_duplicates("Term")
    sizes, nes, labels, qs = [], [], [], []
    for _, r in sub.iterrows():
        hit = members(r["Term"], rho.index)
        if hit is None:
            continue
        sizes.append(int(hit.sum()))
        nes.append(r["NES"])
        labels.append(r["Term"])
        qs.append(pbest.get(r["Term"], r["FDR q-val"]))
    o = np.argsort(nes)
    nes_a, siz_a, q_a = np.array(nes)[o], np.array(sizes)[o], np.array(qs, float)[o]
    names = [short(labels[i], 54) for i in o]
    smap = 30 + 170 * siz_a / max(max(sizes), 1)
    col = -np.log10(np.clip(q_a, 1e-4, None))

    # Nothing scores near zero, because only the two ends of the ranking are drawn. On a single
    # axis that empty middle takes up most of the width, so the axis is broken across two panels
    # that share one scale per side. The break marks say where the cut is.
    neg, posm = nes_a < 0, nes_a > 0
    broken = neg.any() and posm.any() and (nes_a[posm].min() - nes_a[neg].max()) > \
        0.35 * (nes_a.max() - nes_a.min())
    if broken:
        pad = 0.12 * max(np.ptp(nes_a[neg]), np.ptp(nes_a[posm]), 0.5)
        fig, axes = plt.subplots(1, 2, figsize=(9.4, 0.30 * len(o) + 1.9), sharey=True,
                                 gridspec_kw={"wspace": 0.06,
                                              "width_ratios": [max(np.ptp(nes_a[neg]), 0.5) + pad,
                                                               max(np.ptp(nes_a[posm]), 0.5) + pad]})
        lims = [(nes_a[neg].min() - pad, nes_a[neg].max() + pad),
                (nes_a[posm].min() - pad, nes_a[posm].max() + pad)]
    else:
        fig, ax0 = plt.subplots(figsize=(9.0, 0.30 * len(o) + 1.9))
        axes = [ax0]
        lims = [(nes_a.min() - 0.2, nes_a.max() + 0.2)]

    for k, ax in enumerate(axes):
        # A guide line per row, so a dot can be read back to its label without a ruler.
        for i in range(len(o)):
            ax.axhline(i, color="#E6E6E6", lw=0.6, zorder=0)
        sc = ax.scatter(nes_a, range(len(o)), s=smap, c=col, cmap="RdYlBu_r", vmin=col.min(),
                        vmax=col.max(), edgecolor=INK, lw=0.5, zorder=3)
        ax.set_xlim(*lims[k])
        ax.set_ylim(-0.8, len(o) - 0.2)
        ax.axvline(0, color=INK, lw=0.9)
        ax.tick_params(axis="x", labelsize=8)
        ax.xaxis.set_major_locator(plt.MaxNLocator(4))
        ax.spines["top"].set_visible(False)
        ax.spines["bottom"].set_linewidth(0.9)
        ax.spines["left"].set_linewidth(0.9)
        ax.spines["right"].set_visible(False)
        if k == 0:
            ax.set_yticks(range(len(o)), names, fontsize=8)
            ax.tick_params(axis="y", length=3)
        else:
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", length=0)
    if broken:
        # The slanted marks that say the axis is cut.
        kw = dict(transform=fig.transFigure, color=INK, clip_on=False, lw=1.0)
        b0 = axes[0].get_position()
        b1 = axes[1].get_position()
        for x in (b0.x1, b1.x0):
            for dx in (-0.004, 0.004):
                fig.add_artist(plt.Line2D([x + dx - 0.005, x + dx + 0.005],
                                          [b0.y0 - 0.011, b0.y0 + 0.011], **kw))
        axes[0].spines["right"].set_visible(False)
    fig.supxlabel("normalised enrichment score", fontsize=9, y=0.02)
    fig.suptitle(("Uninjured level" if d == "baseline" else "Injury induction")
                 + f" against survival, {len(use)} RGC types", fontsize=11.5, y=0.99)
    cb = fig.colorbar(sc, ax=axes, fraction=0.028, pad=0.02)
    cb.set_label("-log10 " + ("permutation P" if pbest else "FDR"), fontsize=8)
    cb.ax.tick_params(labelsize=7)
    fig.text(0.01, -0.012, "left of zero: higher in the types that die.   right of zero: higher in "
                           "the types that survive.   dot size: genes in the pathway",
             fontsize=7.5, color=GREY)
    save(fig, f"p2_dotplot_{d}")

    # ------------------------------------------------------------ 4. the leading edge heatmap
    # With --terms the heatmap follows the first pathway named, otherwise the strongest one.
    if A.terms:
        pick = [t for t in A.terms if (g33.Term == t).any()]
        top = g33[g33.Term == pick[0]].iloc[0] if pick else g33.iloc[0]
    else:
        top = g33.iloc[0] if abs(g33.iloc[0]["NES"]) >= abs(g33.iloc[-1]["NES"]) else g33.iloc[-1]
    hit = members(top["Term"], rho.index)
    if hit is not None and hit.sum() >= 5:
        run, es, peak = running_score(rv, hit)
        lead = np.flatnonzero(hit[:peak + 1]) if es > 0 else np.flatnonzero(hit[peak:]) + peak
        genes = list(rho.index[lead][:A.n_heat])
        M = SRC[d].loc[genes, use].to_numpy(float)
        Z = (M - M.mean(1, keepdims=True)) / np.where(M.std(1, keepdims=True) > 0,
                                                      M.std(1, keepdims=True), 1)
        order = np.argsort(yv)                      # from the types that die to the ones that live
        fig, (axt, axh) = plt.subplots(2, 1, figsize=(0.26 * len(use) + 2.6, 0.22 * len(genes) + 2.2),
                                       gridspec_kw={"height_ratios": [1, 6], "hspace": 0.04},
                                       sharex=True)
        axt.bar(range(len(use)), yv[order], color=[RED if v < 0 else BLUE for v in yv[order]],
                edgecolor="none")
        axt.axhline(0, color=INK, lw=0.6)
        axt.set_ylabel("survival\n(log2)", fontsize=7.5)
        axt.tick_params(labelsize=7)
        for sp in ("top", "right"):
            axt.spines[sp].set_visible(False)
        im = axh.imshow(Z[:, order], aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
        axh.set_yticks(range(len(genes)), genes, fontsize=7, style="italic")
        axh.set_xticks(range(len(use)),
                       [str(use[i]).split("_")[0] for i in order], fontsize=6.5, rotation=90)
        axh.set_xlabel("RGC type, ordered from the ones that die to the ones that live", fontsize=8)
        cb = fig.colorbar(im, ax=axh, fraction=0.02, pad=0.015)
        cb.set_label("z score across types", fontsize=7.5)
        cb.ax.tick_params(labelsize=7)
        fig.suptitle(f"Leading edge of {short(top['Term'], 48)}", fontsize=10.5, y=0.98)
        save(fig, f"p3_leading_edge_{d}")

print(f"\n[2] done. {OUT}")
print("    the running enrichment plot is the one to put on a slide. If the black ticks crowd one")
print("    end of the ranking, the audience sees the result without reading a single number.")
