"""Step 9b (Windows, nvrep environment). Figures for the virtual knockout of TFs from
both directions: does knocking out a susceptibility TF (red) move RGCs toward the
resilient state, and does knocking out a resilience TF (blue) move them toward the
susceptible state?

Read-out ("resilience score", computed in step 9): genes weighted by their correlation
with type survival across the 39 types not in Fig. 6. A knockout that RAISES the score
moves cells toward resilient types; one that LOWERS it moves them toward susceptible types.
Effects are shown as z-scores against 100 knockouts of random RGC-expressed TFs.

Figures (results/09_celloracle_ko/, Arial, PNG + PDF)
  h1_knockout_by_direction    each candidate TF, grouped by direction, vs random TFs
  h2_knockout_group_summary   all susceptibility-TF knockouts vs resilience-TF knockouts vs random
  h3_knockout_by_type         effect of each knockout in each RGC type (types ordered by survival)

Usage:
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 09b_plot_knockout.py
"""
import _paths as _P  # shared folders, see _paths.py
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.colors import LogNorm
from scipy.stats import mannwhitneyu

ROOT = _P.ROOT
import sys
# python 09b_plot_knockout.py            -> results/09_celloracle_ko            (promoter base GRN)
# python 09b_plot_knockout.py collectri  -> results/09_celloracle_ko_collectri  (CollecTRI base GRN)
KO = ROOT / "results" / ("09_celloracle_ko_collectri" if len(sys.argv) > 1 and sys.argv[1] == "collectri" else "09_celloracle_ko")
PROC = ROOT / "data" / "processed"
SCORE = "survival_score"             # or "nvrep_score" to use the Fig. 6 gene weights
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"
FIG6 = {"28_FmidiOFF": "C28", "36_Novel": "C36", "33_M1": "C33", "43_AlphaONS": "C43"}


def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
            p = _P.FONT_DIR / fn
            if p.exists():
                font_manager.fontManager.addfont(str(p))
        have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        raise RuntimeError("Arial font not found. Figures must use Arial; install Arial and re-run.")


require_arial()
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.weight": "bold",
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42, "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(KO / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)", (KO / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


ko = pd.read_csv(KO / "ko_summary.csv", index_col=0)
z = f"{SCORE}_z_vs_random"
cand = ko[ko.set == "candidate"].copy()
rand = ko[ko.set == "random"]
# TFs whose knockout changes nothing in any type (no usable targets in the base GRN) are dropped from all
# figures and listed in the printout; their z vs random is just noise around zero and would look like a result.
pt_f = KO / "ko_per_type.csv"
pt = pd.read_csv(pt_f) if pt_f.exists() else None
if pt is not None:
    peak = pt.groupby("TF")[SCORE].apply(lambda v: v.abs().max())
    no_effect = sorted(t for t in cand.index if t in peak.index and peak[t] < 1e-9)
    if no_effect:
        print(f"[0] no predicted effect in any RGC type, removed from figures: {', '.join(no_effect)}")
        cand = cand.drop(no_effect)
sus = cand[cand.expected == "susceptibility_TF"].sort_values(z, ascending=False)
res = cand[cand.expected == "resilience_TF"].sort_values(z)
lo, hi = np.percentile(rand[z], [5, 95])
print(f"[1] knocked out: {len(sus)} susceptibility TFs, {len(res)} resilience TFs, {len(rand)} random TFs")

# ---------------------------------------------------------------- h1: each TF, grouped by direction
rows = list(sus.index) + list(res.index)
ypos = list(range(len(sus))) + [len(sus) + 0.8 + i for i in range(len(res))]
fig, ax = plt.subplots(figsize=(5.2, 0.27 * len(rows) + 1.9))
ax.axvspan(lo, hi, color="#E6E6E6", lw=0, zorder=0)
ax.axvline(0, color="#777777", lw=0.7, zorder=1)
vals = pd.concat([sus[z], res[z]])
cols = [RED] * len(sus) + [BLUE] * len(res)
ax.hlines(ypos, 0, vals.values, colors=cols, lw=1.6, zorder=2)
ax.scatter(vals.values, ypos, s=42, c=cols, edgecolors="white", linewidths=0.6, zorder=3)
ax.set_yticks(ypos, rows, fontsize=7.5)
for t, c in zip(ax.get_yticklabels(), cols):
    t.set_color(c)
ax.invert_yaxis()
ax.set_xlabel(f"Change in resilience score after knockout\n(z vs {len(rand)} random TF knockouts)", fontsize=8.5)
xl = max(abs(vals).max(), abs(lo), abs(hi)) * 1.15
ax.set_xlim(-xl, xl)
ax.text(-xl * 0.97, -1.3, "toward susceptible", color=RED, fontsize=7.5, ha="left", va="bottom")
ax.text(xl * 0.97, -1.3, "toward resilient", color=BLUE, fontsize=7.5, ha="right", va="bottom")
if len(sus):
    ax.text(xl * 1.02, (len(sus) - 1) / 2, "Susceptibility TFs\nexpected: right", color=RED, fontsize=7, va="center")
if len(res):
    ax.text(xl * 1.02, len(sus) + 0.8 + (len(res) - 1) / 2, "Resilience TFs\nexpected: left", color=BLUE, fontsize=7, va="center")
ax.set_title("Virtual knockout of TFs from both directions", fontsize=10, pad=20)
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(axis="x", labelsize=7.5)
save(fig, "h1_knockout_by_direction")

# ---------------------------------------------------------------- h2: group summary
groups = [("Susceptibility TF\nknockouts", sus[z], RED), ("Resilience TF\nknockouts", res[z], BLUE),
          ("Random TF\nknockouts", rand[z], GREY)]
fig, ax = plt.subplots(figsize=(3.6, 3.4))
rng = np.random.default_rng(0)
for i, (lbl, v, c) in enumerate(groups):
    if len(v) == 0:
        continue
    ax.boxplot(v, positions=[i], widths=0.5, showfliers=False, patch_artist=True,
               boxprops=dict(facecolor="white", edgecolor=c, lw=1.2), medianprops=dict(color=c, lw=1.6),
               whiskerprops=dict(color=c), capprops=dict(color=c))
    ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=14, c=c, alpha=0.8, edgecolors="none", zorder=3)
ax.axhline(0, color="#777777", lw=0.6)
ax.set_xticks(range(3), [g[0] for g in groups], fontsize=7.5)
ax.set_ylabel("Change in resilience score (z)", fontsize=8.5)
dmax = max(np.nanmax(np.abs(pd.concat([g[1] for g in groups]))), 1)
ax.set_ylim(-dmax * 1.15, dmax * 1.6)
for i, (lbl, v, c) in enumerate(groups[:2]):
    if len(v) >= 2:
        p = mannwhitneyu(v, rand[z], alternative="two-sided").pvalue
        ax.text(i, dmax * 1.55, f"p = {p:.2g}\nvs random", ha="center", va="top", fontsize=6.5, color=c)
ax.text(2.55, dmax * 0.5, "toward\nresilient", fontsize=6.5, color=BLUE, ha="left", va="center")
ax.text(2.55, -dmax * 0.5, "toward\nsusceptible", fontsize=6.5, color=RED, ha="left", va="center")
ax.set_xlim(-0.5, 2.5)
ax.set_title("Knockout effect by TF direction", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(axis="y", labelsize=7.5)
save(fig, "h2_knockout_group_summary")

# ---------------------------------------------------------------- h3: effect in each RGC type
if pt is not None:
    lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
    lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
    cnt = pd.crosstab(lab["type"], lab["timepoint"])
    share = cnt / cnt.sum(0)
    surv = (share["2w"] / share["control"])[cnt["control"] >= 20].sort_values()
    order = [t for t in surv.index if t in set(pt["type"])]
    M = pt[pt.TF.isin(rows)].pivot_table(index="TF", columns="type", values=SCORE).reindex(index=rows, columns=order)
    Mz = M.div(M.abs().max(1) + 1e-12, axis=0)                 # scale each TF to its largest effect
    sv_raw = surv.reindex(order)
    nT = len(order)
    fig = plt.figure(figsize=(8.4, 0.24 * len(rows) + 2.6))
    gs = fig.add_gridspec(4, 3, height_ratios=[0.16, 0.22, 0.3, 0.24 * len(rows)], width_ratios=[1, 1, 0.9],
                          hspace=0.1, wspace=0.25)
    # --- legends on top, one per colour scale, so the two scales cannot be confused
    SURV_CMAP = "Greys"                                          # white = few survive, black = most survive
    holder1 = fig.add_subplot(gs[0, 0]); holder1.axis("off")
    cax1 = holder1.inset_axes([0.1, 0, 0.8, 1])
    snorm = LogNorm(vmin=max(sv_raw.min(), 0.02), vmax=sv_raw.max())
    cb1 = fig.colorbar(plt.cm.ScalarMappable(norm=snorm, cmap=SURV_CMAP), cax=cax1, orientation="horizontal")
    cb1.set_ticks([snorm.vmin, 1, snorm.vmax])
    cb1.set_ticklabels([f"{snorm.vmin:.2g}\nmost die", "1\nno change", f"{snorm.vmax:.2g}\nmost survive"])
    cb1.ax.tick_params(labelsize=6)
    cb1.ax.set_title("Top bar: survival of each type 2 weeks after crush\n(fraction of RGCs at 2 wk / fraction before crush)", fontsize=7, pad=3)
    holder2 = fig.add_subplot(gs[0, 1]); holder2.axis("off")
    cax2 = holder2.inset_axes([0.1, 0, 0.8, 1])
    cb2 = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(-1, 1), cmap="RdBu"), cax=cax2, orientation="horizontal")
    cb2.set_ticks([-1, 0, 1])
    cb2.set_ticklabels(["toward\nsusceptible", "no change", "toward\nresilient"])
    cb2.ax.tick_params(labelsize=6)
    cb2.ax.set_title("Heatmap: knockout shifts cells\n(scaled within each TF)", fontsize=7, pad=3)
    # --- survival bar
    axb = fig.add_subplot(gs[2, :2])
    axb.imshow(sv_raw.clip(lower=snorm.vmin).values[None, :], aspect="auto", cmap=SURV_CMAP, norm=snorm)
    axb.set_yticks([0], ["Survival\n2 wk after crush"], fontsize=7)
    axb.set_xticks([])
    for sp in axb.spines.values():
        sp.set_visible(False)
    # --- knockout heatmap
    ax = fig.add_subplot(gs[3, :2])
    ax.imshow(Mz.to_numpy(), aspect="auto", cmap="RdBu", vmin=-1, vmax=1)
    ax.set_yticks(range(len(rows)), rows, fontsize=7)
    for t, c in zip(ax.get_yticklabels(), cols):
        t.set_color(c)
    ax.set_xticks(range(nT), ["C" + t.split("_")[0] for t in order], rotation=90, fontsize=5.5)
    for t, ty in zip(ax.get_xticklabels(), order):
        if ty in FIG6:
            t.set_color(RED if ty in ("28_FmidiOFF", "36_Novel") else BLUE)
            t.set_fontsize(7)
    ax.set_xlabel("RGC types, ordered by 2-week survival (left: most die, right: most survive)", fontsize=8)
    # --- right column: expected direction and overall effect (z vs random knockouts) for each TF
    axr = fig.add_subplot(gs[3, 2], sharey=ax)
    axr.axis("off")
    axr.text(0.0, -0.9, "expected KO\nshift", fontsize=6.5, ha="left", va="bottom", color=INK)
    axr.text(0.55, -0.9, "overall z\n(vs random)", fontsize=6.5, ha="left", va="bottom", color=INK)
    axr.text(1.05, -0.9, "as\nexpected?", fontsize=6.5, ha="left", va="bottom", color=INK)
    pcol = f"{SCORE}_p_vs_random"
    for i, tf in enumerate(rows):
        is_sus = tf in sus.index
        zz, pp = cand.loc[tf, z], cand.loc[tf, pcol]
        agree = (zz > 0) if is_sus else (zz < 0)
        axr.text(0.0, i, "resilient" if is_sus else "susceptible", fontsize=6.5, va="center",
                 color=BLUE if is_sus else RED)
        star = "*" if pp < 0.05 else ""
        axr.text(0.55, i, f"{zz:+.1f}{star}", fontsize=6.5, va="center",
                 color=(BLUE if zz > 0 else RED) if pp < 0.05 else GREY)
        axr.text(1.05, i, "yes" if agree else "no", fontsize=6.5, va="center", color=INK if agree else GREY)
    axr.text(0.0, len(rows) + 0.3, "* p < 0.05 vs 100 random TF knockouts;\ngrey = not significant",
             fontsize=5.8, va="top", color=GREY)
    fig.suptitle("Effect of each TF knockout in each RGC type", fontsize=11, fontweight="bold", y=0.995)
    # group brackets left of the TF names (instead of a separator line inside the heatmap)
    fig.canvas.draw()
    inv = ax.transAxes.inverted()
    left = min(inv.transform(t.get_window_extent().get_points())[0, 0] for t in ax.get_yticklabels())
    xb = left - 0.015                                            # bracket just left of the longest TF name
    for (y0, y1, name, c) in ((0, len(sus) - 1, "Susceptibility TFs", RED),
                              (len(sus), len(rows) - 1, "Resilience TFs", BLUE)):
        if y1 < y0:
            continue
        tr = ax.get_yaxis_transform()                           # x in axes fraction, y in data units
        ax.plot([xb, xb - 0.012, xb - 0.012, xb], [y0 - 0.35, y0 - 0.35, y1 + 0.35, y1 + 0.35],
                transform=tr, color=c, lw=1.1, clip_on=False)
        label = name if (y1 - y0) >= 6 else name.replace(" ", "\n")   # short group: stack on two lines
        ax.text(xb - 0.022, (y0 + y1) / 2, label, transform=tr, multialignment="center", rotation=90, ha="right", va="center",
                fontsize=7.5, color=c, clip_on=False)
    save(fig, "h3_knockout_by_type")

# ---------------------------------------------------------------- text summary
ok_s = (sus[z] > hi).sum()
ok_r = (res[z] < lo).sum()
print(f"\n[2] susceptibility-TF knockouts beyond the random 95th percentile (toward resilient): {ok_s} of {len(sus)}")
print(f"    resilience-TF knockouts beyond the random 5th percentile (toward susceptible):   {ok_r} of {len(res)}")
print("\n    Susceptibility TFs (expected positive):")
print(sus[[z, f"{SCORE}_p_vs_random"]].round(3).to_string())
print("\n    Resilience TFs (expected negative):")
print(res[[z, f"{SCORE}_p_vs_random"]].round(3).to_string())
