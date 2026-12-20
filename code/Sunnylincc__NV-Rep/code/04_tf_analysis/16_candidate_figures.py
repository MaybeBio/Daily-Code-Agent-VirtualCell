"""Step 16 (Windows, nvrep environment). Publication-style figures for the candidate factors
import _paths as _P  # shared folders, see _paths.py
from step 14: a heatmap across all RGC types, bar charts, and the test that separates a death
driver from a protective response.

Four figures, each answering a question the scatter plots cannot.

  q1  heatmap        induction after crush for every candidate in all 43 RGC types, with the
                     types ordered by survival. A death driver should be induced on the left
                     (types that die) and not on the right (types that survive).
  q2  bar chart      differential induction of each candidate, C28 and C36 side by side, with
                     significance marked. The compact version of the two scatter plots.
  q3  paired bars    mean expression before and after crush, in the target type and in the
                     resilient types. This is the check that exposes a factor whose fold change
                     comes from a low baseline rather than from a high level after injury.
  q4  correlation    per-type induction against type survival across all 43 types, one panel per
                     candidate, with Spearman rho. A negative slope means the factor is induced
                     most in the types that die, which is what a death driver should do; a
                     positive slope points to a protective response.

Outputs (results/16_candidate_figures/)
    per_type_induction.csv        induction of every candidate in every RGC type
    induction_vs_survival.csv     Spearman rho and P for each candidate, with FDR
    q1_heatmap_<type>, q2_bars, q3_baseline_<type>, q4_survival_<type>

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 16_candidate_figures.py                      # C28 and C36
    python 16_candidate_figures.py 36_Novel
"""
import argparse
import re
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager
from matplotlib.colors import LogNorm
from scipy import sparse
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
SRC = ROOT / "results" / "14_injury_tfs_strict"
OUT = ROOT / "results" / "16_candidate_figures"
OUT.mkdir(parents=True, exist_ok=True)

TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
EARLY = ["12h", "1d", "2d"]
RES_TYPES = ["33_M1", "43_AlphaONS"]
DEFAULT_TARGETS = ["28_FmidiOFF", "36_Novel"]
TOP_N = 12
# Factors kept in every figure even when they fall outside the top N. An entry ending in * is a
# family prefix, so Klf* brings in every Klf factor that step 14 tested.
ALWAYS = ["Cebpg", "Ssrp1", "Ets2", "Klf*"]
MAX_BARS = 14               # q3 gets unreadable beyond this many factors
MAX_PANELS = 12             # q4 likewise
MIN_CELLS = 8
EPS = 0.05
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"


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
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)", (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


def star(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


# ---------------------------------------------------------------- candidates from step 14
ap = argparse.ArgumentParser()
ap.add_argument("types", nargs="*", default=DEFAULT_TARGETS)
ap.add_argument("--add", nargs="+", default=ALWAYS,
                help="factors to keep in every figure even if they fall outside the top N. "
                     "An entry ending in * is a family prefix, for example Klf* or Stat*. "
                     "Default: " + " ".join(ALWAYS) + ". Pass --add none to keep only the top N")
ap.add_argument("--top", type=int, default=TOP_N)
ap.add_argument("--boot", type=int, default=500,
                help="bootstrap resamples behind the error bars on q2; 0 draws no error bars")
ap.add_argument("--heat-types", nargs="+", default=None,
                help="RGC types shown as columns of the q1 heatmap. Default: the target types and "
                     "the two resilient types. Pass --heat-types all for every type")
args = ap.parse_args()
targets = args.types or DEFAULT_TARGETS
forced = [] if (len(args.add) == 1 and args.add[0].lower() == "none") else list(args.add)

# resolve family prefixes against everything step 14 tested, so only real factors are added
tested = set()
for t in targets:
    for fn in (f"injury_tfs_{t}.csv", f"injury_tfs_{t}_all.csv"):
        if (SRC / fn).exists():
            tested |= set(pd.read_csv(SRC / fn).TF.astype(str))
def natkey(x):          # Klf2 before Klf13, not the other way round
    return [int(c) if c.isdigit() else c.lower() for c in re.split(r"(\d+)", x)]


resolved, unresolved = [], []
for g in forced:
    if g.endswith("*"):
        hits = sorted((x for x in tested if x.lower().startswith(g[:-1].lower())), key=natkey)
        if hits:
            print(f"[0] {g} matched {len(hits)} factors: {', '.join(hits)}")
            resolved += hits
        else:
            unresolved.append(g)
    elif g in tested:
        resolved.append(g)
    else:
        hit = next((x for x in tested if x.lower() == g.lower()), None)   # tolerate case and typos in case
        (resolved.append(hit) if hit else unresolved.append(g))
forced = list(dict.fromkeys(resolved))
if unresolved:
    print(f"[0] not tested in step 14, skipped: {', '.join(unresolved)}")

cand = {}
for t in targets:
    f = SRC / f"injury_tfs_{t}.csv"
    if not f.exists():
        raise SystemExit(f"Missing {f}. Run 14_injury_tfs_strict.py first.")
    d = pd.read_csv(f).sort_values("induction_score", ascending=False)
    top = d.head(args.top)
    extra, missing = [], []
    for g in forced:
        if g in set(top.TF):
            continue
        row = d[d.TF == g]
        if row.empty:
            fa = SRC / f"injury_tfs_{t}_all.csv"
            if fa.exists():
                alld = pd.read_csv(fa)
                row = alld[alld.TF == g]
        if row.empty:
            missing.append(g)
        else:
            extra.append(row.iloc[[0]])
    cand[t] = pd.concat([top] + extra, ignore_index=True) if extra else top.copy()
    cand[t]["forced"] = ~cand[t].TF.isin(set(top.TF))
    note = ""
    if extra:
        note += f"; kept on request: {', '.join(x.iloc[0].TF for x in extra)}"
    if missing:
        note += f"; not found in this type: {', '.join(missing)}"
    print(f"[1] {t}: {len(d)} candidates, using the top {len(top)}{note}")
tfs = sorted(set().union(*[set(d.TF) for d in cand.values()]))
print(f"    {len(tfs)} distinct factors across the requested types")

# ---------------------------------------------------------------- survival ordering
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cell2type = lab.set_index("cell")["type"]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20].sort_values()
order = list(surv.index)
print(f"[2] {len(order)} RGC types ordered by 2-week survival")

# ---------------------------------------------------------------- per-type expression
print("[3] reading the time course")
mean_tp, n_tp = {}, {}
# Single cell values are kept for the two target types and the two resilient types only, at the
# control and early timepoints. They are what the error bars in q2 are resampled from; keeping
# them for all 43 types would use a lot of memory for nothing.
cellmat, need_cells = {}, set(targets) | set(RES_TYPES)
for f in sorted((DATA / "h5ad").glob("GSE137398_ONCRGCs_*.h5ad")):
    x = ad.read_h5ad(f)
    tp = str(x.obs["timepoint"].iloc[0])
    x.obs["type"] = cell2type.reindex(x.obs_names).values
    x = x[x.obs["type"].isin(order)].copy()
    if not sparse.issparse(x.X):
        x.X = sparse.csr_matrix(x.X)
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    cols = [g for g in tfs if g in x.var_names]
    M = x[:, cols].X
    M = M.toarray() if sparse.issparse(M) else np.asarray(M)
    ty = x.obs["type"].astype(str).to_numpy()
    df = pd.DataFrame(M, columns=cols)
    mean_tp[tp] = df.groupby(ty).mean().reindex(index=order, columns=tfs)
    n_tp[tp] = pd.Series(ty).value_counts().reindex(order).fillna(0)
    if tp in ["control"] + EARLY:
        for ct in need_cells:
            m = ty == ct
            if m.sum():
                cellmat[(ct, tp)] = df.loc[m].reindex(columns=tfs).to_numpy(np.float32)
    print(f"    {tp:8s} {x.n_obs:6,d} cells")
    del x, M, df

ctrl_m = mean_tp["control"]
early_m = pd.concat([mean_tp[t] for t in EARLY if t in mean_tp]).groupby(level=0).mean().reindex(order)
n_ok = (n_tp["control"] >= MIN_CELLS) & (sum(n_tp[t] for t in EARLY if t in n_tp) >= MIN_CELLS)
ind = np.log2((early_m + EPS) / (ctrl_m + EPS)).where(n_ok, np.nan)
ind.to_csv(OUT / "per_type_induction.csv")

# ---------------------------------------------------------------- induction vs survival
y = np.log2(surv.reindex(order))
rows = []
for g in tfs:
    v = ind[g]
    ok = v.notna() & y.notna()
    if ok.sum() >= 10:
        rho, p = spearmanr(v[ok], y[ok])
    else:
        rho, p = np.nan, np.nan
    rows.append({"TF": g, "rho_induction_vs_survival": rho, "p": p, "n_types": int(ok.sum())})
iv = pd.DataFrame(rows)
ok = iv.p.notna()
iv.loc[ok, "fdr"] = multipletests(iv.loc[ok, "p"], method="fdr_bh")[1]
iv["reading"] = np.where(iv.rho_induction_vs_survival < 0, "induced most where cells die",
                         "induced most where cells survive")
iv.round(4).to_csv(OUT / "induction_vs_survival.csv", index=False)
print("\n[4] induction against type survival across all types "
      "(negative rho = induced most in the types that die)")
print(iv.sort_values("rho_induction_vs_survival").round(3).to_string(index=False))

# ---------------------------------------------------------------- q1 heatmap
SURV_CMAP = "Greys"
CELL = 0.5          # inches per column, so a few columns do not stretch across the page
if args.heat_types is None:
    heat_types = set(targets) | set(RES_TYPES)
elif len(args.heat_types) == 1 and args.heat_types[0].lower() == "all":
    heat_types = set(order)
else:
    heat_types = set(args.heat_types)
missing_ht = sorted(heat_types - set(order))
if missing_ht:
    print(f"[5] heatmap columns not found and skipped: {', '.join(missing_ht)}")
heat_types &= set(order)
for t in targets:
    rows_tf = list(cand[t].TF)
    cols = [c for c in order if c in heat_types]          # kept in survival order
    M = ind.loc[cols, rows_tf].T
    lim = float(np.nanpercentile(np.abs(M.to_numpy()), 98)) or 1.0
    # With only a handful of columns the heatmap would stretch across the whole page, so the
    # width of the cells is fixed and the space left over becomes an empty margin.
    heat_w = CELL * len(cols)
    fig_w = max(7.2, heat_w + 2.2)
    fig = plt.figure(figsize=(fig_w, 0.30 * len(rows_tf) + 3.3))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.35, 0.34, 0.30 * len(rows_tf)],
                          width_ratios=[heat_w, 0.42, max(0.01, fig_w - heat_w - 2.2)],
                          hspace=0.12, wspace=0.04)
    holder = fig.add_subplot(gs[0, :]); holder.axis("off")
    # The two scales are stacked rather than placed side by side, because their titles are long
    # and would run into each other as soon as the heatmap is narrow.
    cax1 = holder.inset_axes([0.03, 0.72, 0.44, 0.12])
    sv = surv.reindex(cols)
    # The grey scale always spans every type, so a shade means the same thing whether the figure
    # shows four columns or all of them.
    snorm = LogNorm(vmin=max(surv.min(), 0.02), vmax=surv.max())
    cb1 = fig.colorbar(plt.cm.ScalarMappable(norm=snorm, cmap=SURV_CMAP), cax=cax1, orientation="horizontal")
    cb1.set_ticks([snorm.vmin, 1, snorm.vmax])
    cb1.set_ticklabels([f"{snorm.vmin:.2g}\nmost die", "1", f"{snorm.vmax:.2g}\nmost survive"])
    cb1.ax.tick_params(labelsize=6)
    cb1.ax.set_title("Top bar: 2-week survival of each type", fontsize=7, pad=3)
    cax2 = holder.inset_axes([0.03, 0.10, 0.44, 0.12])
    cb2 = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(-lim, lim), cmap="RdBu_r"),
                       cax=cax2, orientation="horizontal")
    cb2.set_ticks([-lim, 0, lim])
    cb2.set_ticklabels([f"-{lim:.1f}\nrepressed", "0", f"+{lim:.1f}\ninduced"])
    cb2.ax.tick_params(labelsize=6)
    cb2.ax.set_title("Heatmap: induction after crush (log2, 12 h to 2 d vs control)", fontsize=7, pad=3)
    axb = fig.add_subplot(gs[1, 0])
    axb.imshow(sv.clip(lower=snorm.vmin).values[None, :], aspect="auto", cmap=SURV_CMAP, norm=snorm)
    axb.set_yticks([0], ["Survival"], fontsize=7)
    axb.set_xticks([])
    for sp in axb.spines.values():
        sp.set_visible(False)
    ax = fig.add_subplot(gs[2, 0])
    im = ax.imshow(M.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
    ax.set_yticks(range(len(rows_tf)), rows_tf, fontsize=7.5)
    fs_x = 5.5 if len(cols) > 20 else 8
    ax.set_xticks(range(len(cols)), ["C" + s.split("_")[0] for s in cols], rotation=90, fontsize=fs_x)
    for lb, ty in zip(ax.get_xticklabels(), cols):
        if ty == t:
            lb.set_color(RED); lb.set_fontsize(fs_x + 2)
        elif ty in RES_TYPES:
            lb.set_color(BLUE); lb.set_fontsize(fs_x + 1.5)
    ax.set_xlabel("RGC types, ordered by 2-week survival\n(left: most die, right: most survive)"
                  if len(cols) > 8 else "RGC type", fontsize=8)
    cax = fig.add_subplot(gs[2, 1])
    spacer = fig.add_subplot(gs[2, 2]); spacer.axis("off")
    for sp in cax.spines.values():
        sp.set_visible(False)
    cax.set_xticks([]); cax.set_yticks([])
    rr = iv.set_index("TF").reindex(rows_tf)
    for i, g in enumerate(rows_tf):
        v = rr.loc[g, "rho_induction_vs_survival"]
        cax.text(0.5, i, f"{v:+.2f}" if pd.notna(v) else "", fontsize=6.5, ha="center", va="center",
                 color=RED if (pd.notna(v) and v < 0) else BLUE)
    cax.set_ylim(len(rows_tf) - 0.5, -0.5)
    cax.set_title("rho vs\nsurvival", fontsize=6.5, pad=4)
    scope = "across all RGC types" if len(cols) == len(order) else \
        "in the susceptible and the resilient types"
    fig.suptitle(f"Induction of the {t} candidates\n{scope}" if len(cols) <= 8 else
                 f"Induction of the {t} candidates {scope}",
                 fontsize=11 if len(cols) > 8 else 10, fontweight="bold", y=0.995)
    save(fig, f"q1_heatmap_{t}")

# ---------------------------------------------------------------- uncertainty on the q2 bars
# The height of a bar is a difference of two log ratios, each estimated from a finite number of
# cells, so it carries sampling error. The interval is obtained by resampling the cells of every
# group with replacement and recomputing the whole quantity, which needs no assumption about the
# distribution of single cell counts. A type with few cells therefore gets a visibly wider bar.
print(f"\n[5] bootstrap confidence intervals for the differential induction, {args.boot} resamples")
tf_pos = {g: i for i, g in enumerate(tfs)}


def grp_mean(key, bootstrap, rs):
    a = cellmat.get(key)
    if a is None or not len(a):
        return None
    if not bootstrap:
        return a.mean(0)
    return a[rs.integers(0, len(a), len(a))].mean(0)


def score_vec(tname, bootstrap, rs):
    """The same quantity step 14 calls induction_score, recomputed from the cells."""
    c = grp_mean((tname, "control"), bootstrap, rs)
    ea = [grp_mean((tname, p), bootstrap, rs) for p in EARLY if (tname, p) in cellmat]
    if c is None or not ea:
        return None
    n = np.array([len(cellmat[(tname, p)]) for p in EARLY if (tname, p) in cellmat], float)
    e = (np.vstack(ea) * n[:, None]).sum(0) / n.sum()        # the early cells pooled, as in step 14
    lfc_t = np.log2((e + EPS) / (c + EPS))
    cr, er = [], []
    for r in RES_TYPES:
        cc = grp_mean((r, "control"), bootstrap, rs)
        ee = [grp_mean((r, p), bootstrap, rs) for p in EARLY if (r, p) in cellmat]
        if cc is None or not ee:
            continue
        cr.append(cc)
        er.append(np.vstack(ee).mean(0))                     # per type first, then across types
    if not cr:
        return None
    lfc_r = np.log2((np.vstack(er).mean(0) + EPS) / (np.vstack(cr).mean(0) + EPS))
    return lfc_t - lfc_r


ci = {}
for t in (targets if args.boot > 0 else []):
    pt = score_vec(t, False, None)
    if pt is None:
        print(f"    {t}: not enough cells, no intervals drawn")
        continue
    rs = np.random.default_rng(0)
    draws = np.vstack([score_vec(t, True, rs) for _ in range(args.boot)])
    lo, hi = np.nanpercentile(draws, [2.5, 97.5], axis=0)
    ci[t] = pd.DataFrame({"TF": tfs, "point": pt, "lo": lo, "hi": hi,
                          "crosses_zero": (lo < 0) & (hi > 0)}).set_index("TF")
    ci[t].round(4).to_csv(OUT / f"q2_intervals_{t}.csv")
    n_cross = int(ci[t].reindex(cand[t].TF)["crosses_zero"].sum())
    print(f"    {t}: {n_cross} of {len(cand[t])} plotted factors have an interval crossing zero")

# ---------------------------------------------------------------- q2 bars
# The height of the panel follows the number of bars, otherwise the factor names collide as soon
# as more factors are kept on request. The row pitch is fixed, and both panels are given the same
# number of rows, so a bar means the same thickness on the left and on the right.
NMAX = max(len(cand[t]) for t in targets)
ROW = 0.20
FS = 8 if NMAX <= 20 else 7 if NMAX <= 30 else 6
fig, axes = plt.subplots(1, len(targets), figsize=(4.0 * len(targets), max(4.2, ROW * NMAX + 1.8)))
axes = np.atleast_1d(axes)
for ax, t in zip(axes, targets):
    d = cand[t].sort_values("induction_score")
    col = [RED if r.fdr_target < 0.05 else GREY for _, r in d.iterrows()]
    lbl = [f"{r.TF} +" if r.get("forced", False) else r.TF for _, r in d.iterrows()]
    ax.barh(range(len(d)), d.induction_score, color=col, edgecolor="white", height=0.72)
    if t in ci:
        q = ci[t].reindex(d.TF)
        err = np.vstack([np.maximum(d.induction_score.to_numpy() - q["lo"].to_numpy(), 0),
                         np.maximum(q["hi"].to_numpy() - d.induction_score.to_numpy(), 0)])
        ax.errorbar(d.induction_score, range(len(d)), xerr=err, fmt="none", ecolor=INK,
                    elinewidth=0.7, capsize=1.6, capthick=0.7, zorder=3)
    ax.set_yticks(range(len(d)), lbl, fontsize=FS)
    ax.set_ylim(-0.7, NMAX - 0.3)
    span = float(np.nanmax(np.abs(d.induction_score))) or 1.0
    for i, (_, r) in enumerate(d.iterrows()):
        # a negative bar runs left of zero, so its label goes just right of zero where there is space,
        # otherwise it collides with the factor name on the axis
        tip = r.induction_score
        if t in ci and r.TF in ci[t].index and pd.notna(ci[t].loc[r.TF, "hi"]):
            tip = max(tip, float(ci[t].loc[r.TF, "hi"]))
        ax.text(max(tip, 0.0) + 0.02 * span, i, star(r.fdr_target), fontsize=FS - 1,
                va="center", ha="left", color=INK if r.fdr_target < 0.05 else GREY)
    ax.set_xlabel("Differential induction\n(log2 in this type minus log2 in C33 and C43)", fontsize=8)
    ax.set_title(t, fontsize=10)
    xs_lo = float(d.induction_score.min())
    xs_hi = float(d.induction_score.max())
    if t in ci:
        q = ci[t].reindex(d.TF)
        xs_lo = min(xs_lo, float(np.nanmin(q["lo"])))
        xs_hi = max(xs_hi, float(np.nanmax(q["hi"])))
    lo = min(0.0, xs_lo * 1.12)
    ax.set_xlim(lo, xs_hi * 1.22)
    if lo < 0:
        ax.axvline(0, color="#999999", lw=0.8)
    ax.tick_params(axis="x", labelsize=7.5)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Factors induced more in the susceptible type than in the resilient types",
             fontsize=11, fontweight="bold", y=1.02)
fig.tight_layout(rect=[0, 0.055, 1, 1])
fig.text(0.01, 0.015, "error bars: 95% bootstrap interval over cells;  "
                      "red: FDR < 0.05 for induction within the type;  grey: not significant;  "
                      "*** P < 0.001, ** P < 0.01, * P < 0.05;  + kept on request, outside the top "
                      f"{args.top}", fontsize=7, color=GREY)
save(fig, "q2_bars")

# ---------------------------------------------------------------- q3 baseline vs after injury
for t in targets:
    rows_tf = list(cand[t].TF)[:MAX_BARS]
    fig, ax = plt.subplots(figsize=(0.80 * len(rows_tf) + 1.8, 4.0))
    xs = np.arange(len(rows_tf))
    w = 0.20
    res_c = ctrl_m.reindex([r for r in RES_TYPES if r in ctrl_m.index])[rows_tf].mean(0)
    res_e = early_m.reindex([r for r in RES_TYPES if r in early_m.index])[rows_tf].mean(0)
    ax.bar(xs - 1.5 * w, ctrl_m.loc[t, rows_tf], w, color="#F3B5B2", edgecolor=RED, lw=0.8, label=f"{t} control")
    ax.bar(xs - 0.5 * w, early_m.loc[t, rows_tf], w, color=RED, edgecolor=RED, lw=0.8, label=f"{t} 12 h to 2 d")
    ax.bar(xs + 0.5 * w, res_c, w, color="#BCCFE6", edgecolor=BLUE, lw=0.8, label="resilient control")
    ax.bar(xs + 1.5 * w, res_e, w, color=BLUE, edgecolor=BLUE, lw=0.8, label="resilient 12 h to 2 d")
    ax.set_xticks(xs, rows_tf, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("mean expression (log normalised)", fontsize=8.5)
    ax.set_title(f"Level before and after crush in {t} and in the resilient types\n"
                 "a factor whose fold change comes from a low baseline shows a short pale red bar",
                 fontsize=9.5)
    ax.legend(fontsize=6.8, frameon=False, ncol=2, loc="upper left")
    ax.tick_params(axis="y", labelsize=7.5)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, f"q3_baseline_{t}")

# ---------------------------------------------------------------- q4 induction vs survival
for t in targets:
    rows_tf = list(cand[t].TF)[:MAX_PANELS]
    ncol = 4
    nrow = int(np.ceil(len(rows_tf) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.5 * ncol, 2.35 * nrow), sharex=True)
    axes = np.atleast_1d(axes).ravel()
    rr = iv.set_index("TF")
    for ax, g in zip(axes, rows_tf):
        v, yy = ind[g], y
        ok = v.notna() & yy.notna()
        c = [RED if s == t else (BLUE if s in RES_TYPES else "#BFBFBF") for s in np.asarray(order)[ok.to_numpy()]]
        ax.scatter(yy[ok], v[ok], s=26, c=c, edgecolors="white", linewidths=0.5)
        if ok.sum() >= 3:
            b = np.polyfit(yy[ok], v[ok], 1)
            xs = np.linspace(yy[ok].min(), yy[ok].max(), 10)
            ax.plot(xs, np.polyval(b, xs), color="#444444", lw=1.0, ls="--")
        ax.axhline(0, color="#CCCCCC", lw=0.7)
        rho, p = rr.loc[g, "rho_induction_vs_survival"], rr.loc[g, "p"]
        ax.set_title(f"{g}\nrho = {rho:+.2f}, P = {p:.2g}", fontsize=8)
        ax.tick_params(labelsize=6.5)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[len(rows_tf):]:
        ax.axis("off")
    for ax in axes[-ncol:]:
        ax.set_xlabel("log2 survival of the type", fontsize=7.5)
    axes[0].set_ylabel("induction after crush\n(log2)", fontsize=7.5)
    fig.suptitle(f"Does induction track vulnerability? {t} candidates across all RGC types\n"
                 "negative slope: induced most in types that die, as a death driver should be",
                 fontsize=10, fontweight="bold", y=1.02)
    fig.tight_layout()
    save(fig, f"q4_survival_{t}")

print(f"\n[5] figures and tables in {OUT}")
