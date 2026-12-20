"""Step 32. The quick off the shelf look. Transcription factor activity from decoupleR, across the
43 types, in about a minute.

What this is and what it is not
  Everything else in this project estimates a factor's involvement from its own mRNA, which is a
  weak measurement because transcription factors are lowly expressed. decoupleR asks a different
  question. It takes a published list of each factor's target genes, CollecTRI, and scores how far
  those targets are shifted up or down in each sample. The output is an activity per factor per
  sample, inferred from hundreds of targets rather than from one noisy gene.

  Step 4 already did this on single cells in uninjured retina. This script is the fast version on
  the pseudobulk that step 17 wrote, which lets it cover every timepoint and, more usefully, the
  injury response. It runs on 43 types by 7 timepoints instead of 12,000 cells, so it takes a
  minute rather than an hour.

  It is not a replacement for the GAT or for CellOracle. It is a sanity check. If a factor matters,
  a method this simple should see something, and if nothing at all comes out of it, that is worth
  knowing before more time goes into the complicated methods.

Two questions, the same two as everywhere else in the project
  baseline    is the factor's activity in uninjured cells related to how well that type survives?
  induction   is the change in its activity after injury related to how well that type survives?

Outputs (results/32_quick_tf_activity/)
    tf_activity_by_type.csv     the activity of every factor in every type, both directions
    tf_activity_vs_survival.csv rho, P and BH FDR for every factor, both directions
    q1_top_factors              the strongest factors in each direction
    q2_named                    the factors named with --genes, one panel each

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 32_quick_tf_activity.py
    python 32_quick_tf_activity.py --genes Pax6 Sox11 Atf3

If decoupler is missing:  pip install decoupler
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

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--net", default="", help="a TF to target table; the default looks for "
                                          "data/collectri_mouse.csv and otherwise downloads it")
ap.add_argument("--genes", nargs="+", default=["Pax6", "Sox11", "Atf3"])
ap.add_argument("--min-targets", type=int, default=5)
ap.add_argument("--min-pct", type=float, default=0.05,
                help="a factor must itself be detected in this fraction of cells in at least one "
                     "type and timepoint. Set to 0 to score every factor in the database, which "
                     "lets factors that are not expressed in retina reach the top of the list")
ap.add_argument("--top", type=int, default=18)
A = ap.parse_args()

ROOT = Path(A.root)
PROC = ROOT / "data" / "processed"
OUT = ROOT / "results" / "32_quick_tf_activity"
OUT.mkdir(parents=True, exist_ok=True)
EARLY = ["12h", "1d", "2d"]
EPS = 0.05
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"
MARK = {"28_FmidiOFF": ("C28", RED), "36_Novel": ("C36", RED),
        "33_M1": ("C33", BLUE), "43_AlphaONS": ("C43", BLUE)}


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
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


# ---------------------------------------------------------------- 1. the network
print("[1] the TF to target table")
import decoupler as dc

cand = Path(A.net) if A.net else ROOT / "data" / "collectri_mouse.csv"
if cand.exists():
    net = pd.read_csv(cand)
    print(f"    read {cand.name}")
else:
    getter = getattr(getattr(dc, "op", dc), "collectri", None) or getattr(dc, "get_collectri", None)
    if getter is None:
        raise SystemExit("could not find CollecTRI in this decoupler version. Pass --net with a "
                         "table of source, target, weight columns.")
    net = getter(organism="mouse", split_complexes=False)
    net.to_csv(cand, index=False)
    print(f"    downloaded and cached as {cand.name}")
ren = {"tf": "source", "TF": "source", "gene": "target", "mor": "weight"}
net = net.rename(columns={k: v for k, v in ren.items() if k in net.columns})
if "weight" not in net.columns:
    net["weight"] = 1.0
net = net[["source", "target", "weight"]].dropna()
print(f"    {net.source.nunique():,} factors, {len(net):,} links")


def run_ulm(mat, network):
    """decoupler changed its API between 1.x and 2.x. Both are handled here, and both return the
    same thing, a samples by factors table of activities."""
    if hasattr(dc, "mt") and hasattr(dc.mt, "ulm"):                       # 2.x
        res = dc.mt.ulm(mat, network, tmin=A.min_targets, verbose=False)
        score = res[0] if isinstance(res, tuple) else res
        if isinstance(score, dict):
            score = score.get("score", list(score.values())[0])
        return pd.DataFrame(score, index=mat.index) if not isinstance(score, pd.DataFrame) else score
    acts, _ = dc.run_ulm(mat=mat, net=network, min_n=A.min_targets, verbose=False)  # 1.x
    return acts


# ---------------------------------------------------------------- 2. the matrices
print("[2] pseudobulk from step 17")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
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
print(f"    {len(use)} types, {mean_df.shape[0]:,} genes, early timepoints {', '.join(have_early)}")

# A factor's activity is read off its targets, so the method will happily score a factor that is
# not transcribed in this tissue at all, provided some other factor sharing those targets is. That
# is how liver and endoderm factors reach the top of an unfiltered retina list. Requiring the
# factor itself to be detectable removes them.
if A.min_pct > 0:
    pct_path = PROC / "pseudobulk_pct.csv.gz"
    if pct_path.exists():
        pct_df = pd.read_csv(pct_path, index_col=0, header=[0, 1])
        expressed = set(pct_df.index[pct_df.max(axis=1) >= A.min_pct])
        before = net.source.nunique()
        net = net[net.source.isin(expressed)]
        print(f"    {net.source.nunique():,} of {before:,} factors are themselves detected in at "
              f"least {A.min_pct:.0%} of cells somewhere, the rest are dropped")
    else:
        print(f"    [!] {pct_path.name} not found, so no expression filter was applied")

# decoupler wants samples in rows and genes in columns.
print("[3] scoring activity, this is the fast part")
act = {"baseline": run_ulm(ctrl.T, net), "induction": run_ulm(ind.T.fillna(0), net)}
print(f"    {act['baseline'].shape[1]} factors scored with at least {A.min_targets} targets present")

# ---------------------------------------------------------------- 3. against survival
rows, long = [], []
for d, M in act.items():
    for tf in M.columns:
        v = M[tf].to_numpy(float)
        ok = np.isfinite(v)
        if ok.sum() < 10 or np.ptp(v[ok]) == 0:
            continue
        r = spearmanr(v[ok], yv[ok])
        rows.append({"TF": tf, "direction": d, "rho": r.statistic, "p": r.pvalue,
                     "n_types": int(ok.sum())})
    for t in M.index:
        for tf in M.columns:
            long.append({"type": t, "direction": d, "TF": tf, "activity": float(M.loc[t, tf])})
res = pd.DataFrame(rows)
res["fdr"] = np.nan
for d in res.direction.unique():
    m = res.direction == d
    res.loc[m, "fdr"] = multipletests(res.loc[m, "p"], method="fdr_bh")[1]
res = res.sort_values(["direction", "p"])
res.round(5).to_csv(OUT / "tf_activity_vs_survival.csv", index=False)
pd.DataFrame(long).round(4).to_csv(OUT / "tf_activity_by_type.csv", index=False)

for d in ("baseline", "induction"):
    sig = res[(res.direction == d) & (res.fdr < 0.05)]
    print(f"    {d}: {len(sig)} factors at FDR < 0.05 of {int((res.direction == d).sum())} tested")
    for r in sig.head(8).itertuples():
        print(f"      {r.TF:10s} rho {r.rho:+.3f}, P {r.p:.2e}, FDR {r.fdr:.3f}")

# ---------------------------------------------------------------- 4. figures
fig, axes = plt.subplots(1, 2, figsize=(11.0, 0.26 * A.top + 1.8))
for ax, d in zip(axes, ("baseline", "induction")):
    d_ = res[res.direction == d].reindex(res[res.direction == d].rho.abs().sort_values(
        ascending=False).index).head(A.top).sort_values("rho")
    col = [RED if v < 0 else BLUE for v in d_.rho]
    ax.barh(range(len(d_)), d_.rho, color=col, edgecolor=INK, lw=0.6)
    ax.set_yticks(range(len(d_)), d_.TF, fontsize=8, style="italic")
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_xlabel("Spearman rho against survival", fontsize=8.5)
    ax.set_title(f"{'Uninjured activity' if d == 'baseline' else 'Change in activity after injury'}",
                 fontsize=10.5)
    for i, (f_, r_) in enumerate(zip(d_.fdr, d_.rho)):
        if f_ < 0.05:
            ax.text(r_ + (0.012 if r_ > 0 else -0.012), i, "*", fontsize=11,
                    ha="left" if r_ > 0 else "right", va="center")
    ax.tick_params(axis="x", labelsize=8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.suptitle("Transcription factor activity inferred from CollecTRI targets, across the "
             f"{len(use)} RGC types", fontsize=11.5, y=1.0)
fig.text(0.01, -0.02, "red: higher activity where cells die.  blue: higher where they survive.  "
                      "*  FDR < 0.05", fontsize=8, color=GREY)
fig.tight_layout(w_pad=3.0)
save(fig, "q1_top_factors")

named = [g for g in A.genes if g in act["baseline"].columns]
if named:
    n = len(named)
    fig, axes = plt.subplots(2, n, figsize=(2.9 * n + 0.4, 5.9), squeeze=False)
    for j, g in enumerate(named):
        for i, d in enumerate(("baseline", "induction")):
            ax = axes[i][j]
            xv = act[d][g].to_numpy(float)
            r = spearmanr(xv, yv)
            ax.scatter(xv, yv, s=24, color=GREY, edgecolor=INK, lw=0.5, zorder=3)
            if np.ptp(xv) > 0:
                b1, b0 = np.polyfit(xv, yv, 1)
                xs = np.linspace(xv.min(), xv.max(), 50)
                ax.plot(xs, b0 + b1 * xs, color=INK, lw=1.0, ls="--", zorder=2)
            for t, (lbl, c) in MARK.items():
                if t in use:
                    k = use.index(t)
                    ax.scatter([xv[k]], [yv[k]], s=44, color=c, edgecolor=INK, lw=0.6, zorder=4)
                    ax.annotate(lbl, (xv[k], yv[k]), fontsize=7, color=c,
                                textcoords="offset points", xytext=(5, 3))
            ax.set_title(f"{g}  {d}\nrho {r.statistic:+.2f}, P {r.pvalue:.3g}", fontsize=9)
            ax.set_xlabel("inferred activity", fontsize=8)
            if j == 0:
                ax.set_ylabel("survival (log2, 2 wk / control)", fontsize=8)
            ax.tick_params(labelsize=7.5)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
    fig.suptitle("Named factors, activity rather than expression", fontsize=11.5, y=1.0)
    fig.tight_layout()
    save(fig, "q2_named")
    miss = [g for g in A.genes if g not in act["baseline"].columns]
    if miss:
        print(f"    [!] no CollecTRI targets, so no activity could be inferred: {', '.join(miss)}")

print(f"\n[5] done. {OUT}")
print("    activity is inferred from a factor's targets, so a factor can score here even when its")
print("    own mRNA is too low to measure. Agreement with the expression based result is evidence;")
print("    disagreement usually means the factor is regulated after transcription.")
