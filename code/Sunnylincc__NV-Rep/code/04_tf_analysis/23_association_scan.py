"""Step 23 (Windows, nvrep environment). One direct result. Which transcription factors are
associated with how well an RGC type survives, across all 43 types and all factors.

The claim this produces
    In 43 RGC types, the injury induction of N transcription factors is significantly associated
    with type survival at 2 weeks (Benjamini-Hochberg FDR < 0.05). The strongest are A, B and C,
    each induced most in the types that die.

  That is an association and nothing more. No causal direction is claimed, and none is needed for
  the statement to be useful, because it says which factors track vulnerability across the whole
  survival gradient rather than in one comparison.

Two associations per factor, both reported

  induction    how much the factor goes up after crush in a type, correlated with that type's
               survival. A negative correlation means the factor rises most in the types that die
  baseline     the factor's level in the uninjured type, correlated with survival. A negative
               correlation means the factor sits high in types that will later die, before any
               injury has happened

  The second one matters as much as the first. A factor with a strong baseline association and no
  induction association is part of what makes a type vulnerable in advance, which is a different
  and arguably more interesting statement than a factor that responds to the injury.

Everything is computed from the pseudobulk tables written by step 17, so it takes seconds and
needs no h5ad files.

Outputs (results/23_association_scan/)
    association_all_TFs.csv       every factor, both correlations, P, FDR, expression
    association_significant.csv   the ones passing FDR, which is the result
    v1_volcano                    correlation against FDR, strongest factors labelled
    v2_top_factors                the strongest associations as a bar chart
    v3_scatter_<TF>               survival against induction, one point per type, for the top few

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 23_association_scan.py
    python 23_association_scan.py --fdr 0.10 --examples 6
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

try:
    from adjustText import adjust_text
except ImportError:
    adjust_text = None

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--fdr", type=float, default=0.05)
ap.add_argument("--min-cells", type=int, default=8, help="cells needed for a type to contribute")
ap.add_argument("--min-pct", type=float, default=0.05, help="a factor must be this widely detected")
ap.add_argument("--examples", type=int, default=4, help="per-type scatter plots to draw")
ap.add_argument("--label", type=int, default=18, help="factors labelled on the volcano")
A = ap.parse_args()

ROOT = Path(A.root)
DATA, PROC = ROOT / "data", ROOT / "data" / "processed"
S14 = ROOT / "results" / "14_injury_tfs_strict"
S22 = ROOT / "results" / "22_gat_gene_level"
OUT = ROOT / "results" / "23_association_scan"
OUT.mkdir(parents=True, exist_ok=True)
EARLY = ["12h", "1d", "2d"]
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
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42,
                     "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)",
                           (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


# ---------------------------------------------------------------- 1. inputs
print("[1] reading the pseudobulk written by step 17")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
pct_df = pd.read_csv(PROC / "pseudobulk_pct.csv.gz", index_col=0, header=[0, 1])
pct_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in pct_df.columns])
ncell = pd.read_csv(PROC / "pseudobulk_n_cells.csv", index_col=[0, 1]).iloc[:, 0]

lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
y = np.log2(surv.clip(lower=0.02))
types = [t for t in y.index if (t, "control") in mean_df.columns]
print(f"    {len(types)} types with survival, {mean_df.shape[0]:,} genes")

tfl = pd.read_csv(S14 / "tf_list_used.csv")
tf_col = "symbol" if "symbol" in tfl.columns else tfl.columns[0]
tfs = [g for g in tfl[tf_col].astype(str) if g in mean_df.index]
print(f"    {len(tfs):,} transcription factors present in the data")

# ---------------------------------------------------------------- 2. per-type induction
have_early = [t for t in EARLY if t in set(mean_df.columns.get_level_values(1))]
if not have_early:
    raise SystemExit("no early timepoint found in the pseudobulk table")
print(f"[2] induction per type, {', '.join(have_early)} against control")
ctrl = mean_df.loc[tfs, [(t, "control") for t in types]]
ctrl.columns = types
early = sum(mean_df.loc[tfs, [(t, p) for t in types]].set_axis(types, axis=1)
            for p in have_early) / len(have_early)
ind = np.log2((early + EPS) / (ctrl + EPS))

# A type contributes only where enough cells were measured, otherwise one noisy type can drive the
# whole correlation.
ok_type = {}
for t in types:
    n_c = ncell.get((t, "control"), 0)
    n_e = sum(ncell.get((t, p), 0) for p in have_early)
    ok_type[t] = (n_c >= A.min_cells) and (n_e >= A.min_cells)
use_types = [t for t in types if ok_type[t]]
print(f"    {len(use_types)} of {len(types)} types have at least {A.min_cells} cells each side")
ind = ind[use_types]
ctrl = ctrl[use_types]
yv = y.reindex(use_types).to_numpy()

pct_any = pct_df.loc[tfs].max(axis=1)
keep = pct_any >= A.min_pct
print(f"    {int(keep.sum()):,} factors detected in at least {A.min_pct:.0%} of cells somewhere")

# ---------------------------------------------------------------- 3. the two associations
print("[3] correlating with survival across types")
rows = []
for g in ind.index[keep.reindex(ind.index).fillna(False)]:
    vi = ind.loc[g].to_numpy(float)
    vc = ctrl.loc[g].to_numpy(float)
    mi = np.isfinite(vi)
    mc = np.isfinite(vc)
    ri = spearmanr(vi[mi], yv[mi]) if mi.sum() >= 10 and np.ptp(vi[mi]) > 0 else None
    rc = spearmanr(vc[mc], yv[mc]) if mc.sum() >= 10 and np.ptp(vc[mc]) > 0 else None
    rows.append({
        "TF": g,
        "rho_induction": ri.statistic if ri else np.nan,
        "p_induction": ri.pvalue if ri else np.nan,
        "rho_baseline": rc.statistic if rc else np.nan,
        "p_baseline": rc.pvalue if rc else np.nan,
        "n_types": int(mi.sum()),
        "mean_induction": float(np.nanmean(vi)),
        "pct_detected": float(pct_any.get(g, np.nan)),
    })
res = pd.DataFrame(rows)
for which in ("induction", "baseline"):
    m = res[f"p_{which}"].notna()
    res.loc[m, f"fdr_{which}"] = multipletests(res.loc[m, f"p_{which}"], method="fdr_bh")[1]
res["direction"] = np.where(res.rho_induction < 0, "induced most in the types that die",
                            "induced most in the types that survive")

gat = S22 / "predictions.csv"
if gat.exists():
    g2 = pd.read_csv(gat).set_index("TF")
    res["gat_predicted_rho"] = res.TF.map(g2["predicted_rho"])
nom = S22 / "nominated_factors.csv"
if nom.exists():
    g3 = pd.read_csv(nom).set_index("TF")
    res["gat_predicted_rho"] = res["gat_predicted_rho"].fillna(res.TF.map(g3["predicted_rho"])) \
        if "gat_predicted_rho" in res.columns else res.TF.map(g3["predicted_rho"])

res = res.sort_values("p_induction")
res.round(4).to_csv(OUT / "association_all_TFs.csv", index=False)
sig_i = res[res.fdr_induction < A.fdr]
sig_b = res[res.fdr_baseline < A.fdr]
sig = res[(res.fdr_induction < A.fdr) | (res.fdr_baseline < A.fdr)]
sig.round(4).to_csv(OUT / "association_significant.csv", index=False)

# ---------------------------------------------------------------- 4. the result, in words
print("\n[4] result")
print(f"    {len(res):,} transcription factors tested across {len(use_types)} RGC types")
print(f"    {len(sig_i):,} are associated with survival through their injury induction "
      f"(FDR < {A.fdr})")
print(f"    {len(sig_b):,} are associated through their uninjured baseline level")
down = sig_i[sig_i.rho_induction < 0]
print(f"    of the induction associations, {len(down):,} are induced most in the types that die")
if len(sig_i):
    top = sig_i.reindex(sig_i.rho_induction.abs().sort_values(ascending=False).index).head(10)
    print("\n    strongest induction associations")
    print(top[["TF", "rho_induction", "p_induction", "fdr_induction", "pct_detected"]]
          .round(4).to_string(index=False))
if len(sig_b):
    topb = sig_b.reindex(sig_b.rho_baseline.abs().sort_values(ascending=False).index).head(10)
    print("\n    strongest baseline associations")
    print(topb[["TF", "rho_baseline", "p_baseline", "fdr_baseline", "pct_detected"]]
          .round(4).to_string(index=False))
    names = ", ".join(topb.TF.head(3))
    print(f"\n    One sentence for the paper. In {len(use_types)} RGC types, the uninjured level of "
          f"{len(sig_b)} transcription factors was associated with 2-week survival after optic "
          f"nerve crush (FDR < {A.fdr}), the strongest being {names}.")
if len(sig_i):
    names = ", ".join(top.TF.head(3))
    print(f"\n    And for induction. The injury induction of {len(sig_i)} transcription factors "
          f"was associated with survival across the same types (FDR < {A.fdr}), the strongest "
          f"being {names}.")
if not len(sig):
    print("    nothing passes FDR. The honest statement is that no single factor's association "
          "survives correction across this many tests, and the ranking is suggestive only.")

# ---------------------------------------------------------------- 5. figures
d = res.dropna(subset=["rho_induction", "fdr_induction"])
fig, ax = plt.subplots(figsize=(5.4, 4.6))
nl = -np.log10(d.fdr_induction.clip(lower=1e-300))
col = np.where(d.fdr_induction >= A.fdr, GREY, np.where(d.rho_induction < 0, RED, BLUE))
ax.scatter(d.rho_induction, nl, s=12, c=col, edgecolor="none", alpha=0.75)
ax.axhline(-np.log10(A.fdr), color=INK, lw=0.8, ls="--")
ax.axvline(0, color=INK, lw=0.7)
lab_d = d[d.fdr_induction < A.fdr].reindex(
    d[d.fdr_induction < A.fdr].rho_induction.abs().sort_values(ascending=False).index).head(A.label)
texts = [ax.text(r.rho_induction, -np.log10(max(r.fdr_induction, 1e-300)), r.TF, fontsize=7,
                 color=(RED if r.rho_induction < 0 else BLUE)) for r in lab_d.itertuples()]
if adjust_text is not None and texts:
    adjust_text(texts, ax=ax, expand=(1.15, 1.3),
                arrowprops=dict(arrowstyle="-", color=GREY, lw=0.5))
ax.set_xlabel("Spearman rho, induction against 2-week survival across RGC types", fontsize=8.5)
ax.set_ylabel("-log10 FDR", fontsize=9)
ax.set_title(f"{len(sig_i)} factors associated with survival (FDR < {A.fdr})\n"
             f"red: induced most where cells die", fontsize=10)
ax.tick_params(labelsize=8)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save(fig, "v1_volcano")

if len(sig_i):
    dd = sig_i.reindex(sig_i.rho_induction.abs().sort_values(ascending=False).index).head(20).iloc[::-1]
    fig, ax = plt.subplots(figsize=(4.8, 0.26 * len(dd) + 1.2))
    ax.barh(range(len(dd)), dd.rho_induction,
            color=[RED if v < 0 else BLUE for v in dd.rho_induction], edgecolor=INK, lw=0.5,
            height=0.72)
    ax.set_yticks(range(len(dd)), dd.TF, fontsize=8, style="italic")
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_xlabel("Spearman rho against survival\n(negative: induced most where cells die)",
                  fontsize=8)
    ax.tick_params(axis="x", labelsize=7.5)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    save(fig, "v2_top_factors")

    for r in sig_i.reindex(sig_i.rho_induction.abs().sort_values(ascending=False).index) \
            .head(A.examples).itertuples():
        g = r.TF
        fig, ax = plt.subplots(figsize=(3.6, 3.3))
        xv = ind.loc[g].to_numpy(float)
        ax.scatter(xv, yv, s=26, color=GREY, edgecolor=INK, lw=0.5, zorder=3)
        for t, lbl in (("28_FmidiOFF", "C28"), ("36_Novel", "C36"),
                       ("33_M1", "C33"), ("43_AlphaONS", "C43")):
            if t in use_types:
                i = use_types.index(t)
                c = RED if lbl in ("C28", "C36") else BLUE
                ax.scatter([xv[i]], [yv[i]], s=44, color=c, edgecolor=INK, lw=0.6, zorder=4)
                ax.annotate(lbl, (xv[i], yv[i]), fontsize=7, color=c,
                            textcoords="offset points", xytext=(5, 3))
        ax.set_xlabel(f"induction of {g} (log2)", fontsize=8.5)
        ax.set_ylabel("survival (log2, 2 wk / control)", fontsize=8.5)
        ax.set_title(f"{g}, rho {r.rho_induction:+.2f}, FDR {r.fdr_induction:.1e}", fontsize=9)
        ax.tick_params(labelsize=7.5)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        save(fig, f"v3_scatter_{g}")

print(f"\n[5] done. {OUT}")
print("    association_significant.csv is the result. Each row is one factor whose behaviour")
print("    tracks survival across the RGC types, with no causal claim attached.")
