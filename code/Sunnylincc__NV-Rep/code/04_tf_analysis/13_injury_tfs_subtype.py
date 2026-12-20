"""Step 13 (Windows, nvrep environment). Transcription factors induced by optic nerve crush
specifically in a vulnerable RGC type, as candidates for a knockdown-to-rescue experiment.

Step 12 ranked factors by how enriched they are in the target type before injury. That finds
genes that MARK a vulnerable type, which is not the same as genes that DRIVE its death. Tfap2d
is the clearest illustration, since it is strongly enriched in C36 yet its knockout is reported
to reduce RGC numbers and increase apoptosis, so it is pro-survival rather than a death driver.

This script asks a different question. Which transcription factors are switched ON after crush in
the vulnerable type, and NOT switched on in the types that survive? A factor like that is a
plausible death driver, and removing it before injury is a sensible attempt at rescue.

Ranking
    induction_score   log2 induction in the target type minus log2 induction in the resilient
                      types, computed on single cells, early post-crush (12 h to 2 d) versus
                      uninjured control
Filters
    the factor must be expressed in the target type after injury (knockdown needs a target)
    induction in the target type must be significant (Mann-Whitney, Benjamini-Hochberg FDR)
    induction in the target type must exceed induction in the resilient types

Columns
    pct_early_target    fraction of target-type cells expressing the factor after crush
    lfc_target          log2 fold change, early post-crush versus control, in the target type
    lfc_resilient       the same in the resilient Fig. 6 types (C33, C43)
    lfc_high_third      the same averaged over the third of types with the highest survival
    induction_score     lfc_target minus lfc_resilient, the main ranking statistic
    p_target, fdr_target   Mann-Whitney test of induction within the target type
    peak_timepoint      which early timepoint shows the largest mean, useful for experiment timing
    also_in_resilient   flagged when the factor is also induced in the resilient types, which makes
                        it a general injury response rather than a vulnerability-specific one
    resilient_too_low_to_compare  flagged when the factor is barely expressed in the resilient types,
                        so lfc_resilient rests on the pseudocount and induction_score overstates the
                        contrast. Such factors can still be good candidates, but rank them by
                        lfc_target rather than by induction_score

Outputs (results/13_injury_tfs/)
    injury_tfs_<type>.csv        full ranked table
    m1_induction_<type>          induction in the target type against induction in resilient types
    m2_timecourse_<type>         time course of the top candidates
    sgrna_panel_injury.csv       compact panel across the requested types

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 13_injury_tfs_subtype.py                      # C28 and C36
    python 13_injury_tfs_subtype.py 28_FmidiOFF
"""
import _paths as _P  # shared folders, see _paths.py
import re
import sys
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager
from scipy import sparse
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
OUT = ROOT / "results" / "13_injury_tfs"
OUT.mkdir(parents=True, exist_ok=True)
TF_LIST = ROOT / "mm_tfs.txt"
TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
EARLY = ["12h", "1d", "2d"]
RES_TYPES = ["33_M1", "43_AlphaONS"]
DEFAULT_TARGETS = ["28_FmidiOFF", "36_Novel"]
MIN_PCT_EARLY = 0.20          # must be expressed after injury, otherwise there is nothing to knock down
FDR_MAX = 0.10
TOP_N = 15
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


# ---------------------------------------------------------------- setup
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cell2type = lab.set_index("cell")["type"]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
surv = (share := cnt / cnt.sum(0))["2w"] / share["control"]
surv = surv[cnt["control"] >= 20].sort_values()
order = list(surv.index)
third = len(order) // 3
low_types, high_types = order[:third], order[-third:]

a0 = ad.read_h5ad(PROC / "control_all_types_counts.h5ad")
tf_all, tf_src = set(), None
if TF_LIST.exists():
    tf_all = {l.strip() for l in TF_LIST.read_text().split() if l.strip()}
    tf_src = TF_LIST.name
if not tf_all and (DATA / "collectri_mouse.csv").exists():
    tf_all = set(pd.read_csv(DATA / "collectri_mouse.csv")["source"].astype(str).unique())
    tf_src = "collectri_mouse.csv"
if not tf_all:
    raise SystemExit("No transcription factor list found. Provide mm_tfs.txt or data/collectri_mouse.csv.")
tfs = [g for g in a0.var_names if g in tf_all]
del a0
print(f"[1] {len(order)} RGC types, {len(tfs)} transcription factors (list from {tf_src})")

targets = sys.argv[1:] or DEFAULT_TARGETS
bad = [t for t in targets if t not in set(order)]
if bad:
    print(f"[!] not found: {', '.join(bad)}.  Available: {', '.join(order)}")
    targets = [t for t in targets if t not in bad]
if not targets:
    raise SystemExit("No valid target type.")
keep_types = set(targets) | set(RES_TYPES)

# ---------------------------------------------------------------- read the time course
# Single cells are kept only for the target and resilient types, which is what the test needs.
# For every other type only per-type means are kept, so memory stays small.
cells = {t: {} for t in keep_types}          # type -> timepoint -> DataFrame(cells x TFs)
type_means = {}                              # timepoint -> DataFrame(types x TFs)
print("[2] reading the time course")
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
    type_means[tp] = df.groupby(ty).mean().reindex(columns=tfs)
    for t in keep_types:
        m = ty == t
        if m.sum():
            cells[t][tp] = df.loc[m].reindex(columns=tfs)
    print(f"    {tp:8s} {x.n_obs:6,d} cells")
    del x, M, df

have_early = [t for t in EARLY if t in type_means]
if "control" not in type_means or not have_early:
    raise SystemExit("Need the control and at least one early timepoint (12h, 1d or 2d).")
EPS = 0.05


def lfc_cells(tname):
    """log2 induction in one type, computed from its own cells, early post-crush vs control."""
    if tname not in cells or "control" not in cells[tname]:
        return None, None, None
    c = cells[tname]["control"]
    e = pd.concat([cells[tname][t] for t in have_early if t in cells[tname]])
    if len(c) < 5 or len(e) < 5:
        return None, None, None
    lfc = np.log2((e.mean(0) + EPS) / (c.mean(0) + EPS))
    pv = []
    cv, ev = c.to_numpy(), e.to_numpy()
    for i in range(cv.shape[1]):
        x1, x2 = cv[:, i], ev[:, i]
        if np.all(x1 == x1[0]) and np.all(x2 == x2[0]) and x1[0] == x2[0]:
            pv.append(1.0)
        else:
            pv.append(mannwhitneyu(x2, x1, alternative="two-sided").pvalue)
    return lfc, pd.Series(pv, index=c.columns), (e > 0).mean(0)


def lfc_group(type_list):
    """log2 induction averaged over a group of types, from per-type means."""
    tl = [t for t in type_list if t in type_means["control"].index]
    if not tl:
        return pd.Series(np.nan, index=tfs)
    c = type_means["control"].reindex(tl).mean(0)
    e = pd.concat([type_means[t].reindex(tl) for t in have_early]).groupby(level=0).mean().reindex(tl).mean(0)
    return np.log2((e + EPS) / (c + EPS))


def pct_group_early(type_list):
    """fraction of cells expressing, after injury, pooled over a group of types."""
    out = {}
    for g in tfs:
        num = den = 0
        for tp in have_early:
            for t in type_list:
                if t in cells and tp in cells[t] and g in cells[t][tp]:
                    v = cells[t][tp][g].to_numpy()
                    num += int((v > 0).sum()); den += len(v)
        out[g] = num / den if den else np.nan
    return pd.Series(out)


lfc_res = lfc_group(RES_TYPES)
pct_res_early = pct_group_early(RES_TYPES)
lfc_high = lfc_group(high_types)
print(f"[3] induction computed from {len(have_early)} early timepoints ({', '.join(have_early)}) versus control")

# ---------------------------------------------------------------- per target
tables = {}
for t in targets:
    lfc_t, p_t, pct_e = lfc_cells(t)
    if lfc_t is None:
        print(f"[!] {t}: not enough cells at control or early timepoints, skipped")
        continue
    lfc_low_ex = lfc_group([x for x in low_types if x != t])
    df = pd.DataFrame({"TF": tfs, "pct_early_target": pct_e.reindex(tfs).to_numpy(),
                       "lfc_target": lfc_t.reindex(tfs).to_numpy(),
                       "lfc_resilient": lfc_res.reindex(tfs).to_numpy(),
                       "pct_early_resilient": pct_res_early.reindex(tfs).to_numpy(),
                       "lfc_high_third": lfc_high.reindex(tfs).to_numpy(),
                       "lfc_other_low_types": lfc_low_ex.reindex(tfs).to_numpy(),
                       "p_target": p_t.reindex(tfs).to_numpy()})
    df["induction_score"] = df.lfc_target - df.lfc_resilient
    ok = df.p_target.notna()
    df.loc[ok, "fdr_target"] = multipletests(df.loc[ok, "p_target"], method="fdr_bh")[1]
    df["also_in_resilient"] = df.lfc_resilient > 0.2
    # when a factor is barely expressed in the resilient types, lfc_resilient is dominated by the
    # pseudocount and the induction score is not a fair comparison; flag it rather than drop it
    df["resilient_too_low_to_compare"] = df.pct_early_resilient < 0.05
    # which early timepoint peaks, useful for timing the experiment
    peak = []
    for g in df.TF:
        vals = {tp: (cells[t][tp][g].mean() if tp in cells[t] and g in cells[t][tp] else np.nan) for tp in have_early}
        peak.append(max(vals, key=lambda k: (-np.inf if np.isnan(vals[k]) else vals[k])) if vals else "")
    df["peak_timepoint"] = peak
    df.round(4).to_csv(OUT / f"injury_tfs_{t}_all.csv", index=False)

    sel = df[(df.pct_early_target >= MIN_PCT_EARLY) & (df.fdr_target < FDR_MAX)
             & (df.lfc_target > 0) & (df.induction_score > 0)].sort_values("induction_score", ascending=False)
    sel.round(4).to_csv(OUT / f"injury_tfs_{t}.csv", index=False)
    tables[t] = sel
    n_ctrl = len(cells[t]["control"])
    print(f"\n[4] {t}  ({n_ctrl} control cells).  {int((df.fdr_target < FDR_MAX).sum())} TFs change significantly "
          f"after crush, {len(sel)} are induced here and less so in the resilient types.")
    show = ["TF", "pct_early_target", "pct_early_resilient", "lfc_target", "lfc_resilient",
            "induction_score", "lfc_other_low_types", "fdr_target", "peak_timepoint",
            "also_in_resilient", "resilient_too_low_to_compare"]
    print(sel.head(15)[show].round(3).to_string(index=False))
    spec = sel[~sel.also_in_resilient]
    if len(spec):
        print(f"    not induced in the resilient types at all: {', '.join(spec.head(8).TF)}")

# ---------------------------------------------------------------- shared and panel
if len(tables) >= 2:
    ks = list(tables)
    sh = tables[ks[0]][["TF", "induction_score", "lfc_target", "fdr_target"]].merge(
        tables[ks[1]][["TF", "induction_score", "lfc_target", "fdr_target"]], on="TF",
        suffixes=(f"_{ks[0]}", f"_{ks[1]}"))
    sh["min_score"] = sh[[f"induction_score_{ks[0]}", f"induction_score_{ks[1]}"]].min(1)
    sh = sh.sort_values("min_score", ascending=False)
    sh.round(4).to_csv(OUT / "shared_injury_induced.csv", index=False)
    print(f"\n[5] induced in BOTH {ks[0]} and {ks[1]}: {len(sh)}")
    if len(sh):
        print(sh.head(12).round(3).to_string(index=False))

rows = []
for t, df in tables.items():
    for _, r in df.head(25).iterrows():
        reason = []
        if r.pct_early_target >= 0.40:
            reason.append("expressed in much of the target type after crush")
        if not r.also_in_resilient:
            reason.append("not induced in resilient types")
        if r.lfc_other_low_types > 0.2:
            reason.append("also induced in other vulnerable types")
        if r.induction_score >= 0.5:
            reason.append("strong differential induction")
        if len(reason) >= 2:
            rows.append({"TF": r.TF, "target_type": t, "pct_early_target": round(r.pct_early_target, 3),
                         "lfc_target": round(r.lfc_target, 3), "induction_score": round(r.induction_score, 3),
                         "fdr_target": float(f"{r.fdr_target:.3g}"), "peak_timepoint": r.peak_timepoint,
                         "reasons": "; ".join(reason)})
panel = pd.DataFrame(rows)
panel.to_csv(OUT / "sgrna_panel_injury.csv", index=False)
print(f"\n[6] candidate panel: {len(panel)} entries (see sgrna_panel_injury.csv)")
if len(panel):
    print(panel.sort_values("induction_score", ascending=False).to_string(index=False))

# ---------------------------------------------------------------- figures
for t, sel in tables.items():
    if not len(sel):
        continue
    # m1: induction in target against induction in resilient types
    full = pd.read_csv(OUT / f"injury_tfs_{t}_all.csv")
    full = full[full.pct_early_target >= MIN_PCT_EARLY]
    fig, ax = plt.subplots(figsize=(4.4, 4.2))
    lim = float(np.nanpercentile(np.abs(np.r_[full.lfc_target, full.lfc_resilient]), 99.5)) * 1.15
    ax.axhline(0, color="#BBBBBB", lw=0.7)
    ax.axvline(0, color="#BBBBBB", lw=0.7)
    ax.plot([-lim, lim], [-lim, lim], color="#DDDDDD", lw=0.8, ls="--")
    ax.scatter(full.lfc_target, full.lfc_resilient, s=8, c="#CCCCCC", edgecolors="none")
    top = sel.head(TOP_N)
    ax.scatter(top.lfc_target, top.lfc_resilient, s=36, c=RED, edgecolors="white", linewidths=0.6, zorder=3)
    for _, r in top.iterrows():
        ax.annotate(r.TF, (r.lfc_target, r.lfc_resilient), fontsize=6.5, xytext=(4, 3),
                    textcoords="offset points", color=INK)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel(f"Induction after crush in {t}\n(log2, 12 h to 2 d vs control)", fontsize=8)
    ax.set_ylabel("Induction in the resilient types\n(C33, C43)", fontsize=8)
    ax.set_title(f"Factors induced in {t} but not in resilient types", fontsize=9.5)
    ax.text(lim * 0.95, -lim * 0.95, "induced here only", fontsize=7, color=RED, ha="right", va="bottom")
    ax.tick_params(labelsize=7.5)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, f"m1_induction_{t}")

    # m2: time course of the top candidates
    gl = list(sel.head(6).TF)
    tps = [p for p in TIMEPOINTS if p in type_means]
    fig, axes = plt.subplots(1, len(gl), figsize=(1.6 * len(gl), 2.2), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, g in zip(axes, gl):
        yt = [type_means[p].loc[t, g] if t in type_means[p].index else np.nan for p in tps]
        yr = [type_means[p].reindex(RES_TYPES)[g].mean() for p in tps]
        yl = [type_means[p].reindex([x for x in low_types if x != t])[g].mean() for p in tps]
        ax.plot(range(len(tps)), yt, color=RED, lw=1.9, marker="o", ms=3.2, label="C" + t.split("_")[0])
        ax.plot(range(len(tps)), yl, color=GREY, lw=1.0, ls="--", label="other vulnerable types")
        ax.plot(range(len(tps)), yr, color=BLUE, lw=1.2, ls=":", label="resilient (C33, C43)")
        ax.set_title(g, fontsize=8.5)
        ax.set_xticks(range(len(tps)), tps, rotation=90, fontsize=6)
        ax.tick_params(axis="y", labelsize=6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("mean expression\n(log normalised)", fontsize=7.5)
    axes[-1].legend(fontsize=5.5, frameon=False, loc="best")
    fig.suptitle(f"Injury-induced candidates in {t}", fontsize=9.5, y=1.05)
    save(fig, f"m2_timecourse_{t}")

print(f"\n[7] tables and figures in {OUT}")
