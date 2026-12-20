"""Step 12 (Windows, nvrep environment). Transcription factors enriched in one susceptible
RGC type, as candidates for a subtype-targeted knockdown experiment.

The question is not the one asked in steps 4 to 9. There, TF activity was correlated with
survival across all 43 types, which is sensitive to global differences between types. Here the
question is local, namely which TFs are expressed in C28 (FmidiOFF) and C36 (Novel) and not in
the types that survive. A TF that satisfies this is a candidate whose knockdown might spare that
specific type, and the read-out is a subtype marker stain rather than total RGC counts.

For a knockdown target the gene must actually be expressed in the target cells, so the ranking
uses detection fraction rather than fold change. A gene with a large fold change that is detected
in 10% of cells cannot be knocked down in most of the cells one wants to rescue.

Columns in the output
    pct_target        fraction of cells of the target type expressing the TF
    pct_resilient     the same in the resilient Fig. 6 types (C33, C43)
    pct_rest          the same in all other types
    spec_vs_rest      pct_target minus pct_rest, the main ranking statistic
    spec_vs_res       pct_target minus pct_resilient
    auroc             how well the TF alone separates the target type from the rest
    low_vs_high       mean expression in the lowest-survival third of types minus the highest
                      third; positive means the TF tracks vulnerability beyond this one type
    d_injury          log2 change in the target type at 12 h to 2 d versus control; a death
                      driver should stay on or go up while the cell is dying
    identity_risk     flagged when the TF is specific to the target type but shows no enrichment
                      across other vulnerable types, which suggests a type identity gene rather
                      than a vulnerability programme. The target type is excluded from both groups
                      when this is computed, so it measures evidence from the other types only

Outputs (results/12_subtype_tfs/)
    tfs_<type>_vulnerability.csv  primary list, ranked by vuln_score
    tfs_<type>_specific.csv       strictly type-specific factors, for reference
    tfs_<type>_all.csv            everything passing the basic filters
    shared_C28_C36.csv          TFs enriched in both susceptible types
    k1_candidates_<type>        dot plot of the top TFs across all 43 types
    k2_timecourse_<type>        expression of the top TFs across the time course
    sgrna_panel.csv             a compact recommended panel, tier A (also rises in other vulnerable
                                types, more likely a death programme) before tier B (specific to the
                                target type, so possibly an identity gene)

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 12_subtype_tfs.py                       # C28 and C36
    python 12_subtype_tfs.py 28_FmidiOFF           # one type only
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

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
OUT = ROOT / "results" / "12_subtype_tfs"
OUT.mkdir(parents=True, exist_ok=True)
TF_LIST = ROOT / "mm_tfs.txt"
TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
EARLY = ["12h", "1d", "2d"]
RES_TYPES = ["33_M1", "43_AlphaONS"]
DEFAULT_TARGETS = ["28_FmidiOFF", "36_Novel"]
MIN_PCT = 0.20          # a knockdown target must be detected in at least this fraction of target cells
TOP_N = 20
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


# ---------------------------------------------------------------- data
a = ad.read_h5ad(PROC / "control_all_types_counts.h5ad")
if not sparse.issparse(a.X):
    a.X = sparse.csr_matrix(a.X)
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
types = a.obs["type"].astype(str)
all_types = sorted(types.unique())

# Transcription factor list. mm_tfs.txt if present, otherwise taken from files earlier steps
# already wrote, so this script does not depend on a file that may not have been copied over.
tf_all, tf_src = set(), None
if TF_LIST.exists():
    tf_all = {l.strip() for l in TF_LIST.read_text().split() if l.strip()}
    tf_src = TF_LIST.name
if not tf_all:
    net = DATA / "collectri_mouse.csv"
    if net.exists():
        tf_all = set(pd.read_csv(net)["source"].astype(str).unique())
        tf_src = "collectri_mouse.csv"
if not tf_all:
    f = ROOT / "results" / "04_tf_activity" / "tf_activity_vs_survival.csv"
    if f.exists():
        tf_all = set(pd.read_csv(f, index_col=0).index.astype(str))
        tf_src = "results/04_tf_activity/tf_activity_vs_survival.csv"
if not tf_all:
    raise SystemExit("No transcription factor list found. Provide mm_tfs.txt, or run 04_tf_activity.py first.")
tfs = [g for g in a.var_names if g in tf_all]
print(f"[1] {a.n_obs:,} control cells, {len(all_types)} types, "
      f"{len(tfs)} of {len(tf_all)} transcription factors present (list from {tf_src})")

lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20].sort_values()
order = [t for t in surv.index if t in set(all_types)]
third = len(order) // 3
low_types, high_types = order[:third], order[-third:]
print(f"[2] survival ordering: {len(order)} types, lowest third n={len(low_types)}, highest third n={len(high_types)}")

targets = sys.argv[1:] or DEFAULT_TARGETS
bad = [t for t in targets if t not in set(all_types)]
if bad:
    print(f"[!] not found: {', '.join(bad)}.  Available: {', '.join(all_types)}")
    targets = [t for t in targets if t not in bad]
if not targets:
    raise SystemExit("No valid target type.")

Xt = a[:, tfs].X
X = Xt.toarray() if sparse.issparse(Xt) else np.asarray(Xt)
det = X > 0
tarr = types.to_numpy()
pct_by_type = pd.DataFrame({g: pd.Series(det[:, i]).groupby(tarr).mean() for i, g in enumerate(tfs)})
mean_by_type = pd.DataFrame({g: pd.Series(X[:, i]).groupby(tarr).mean() for i, g in enumerate(tfs)})

# ---------------------------------------------------------------- injury response per type
print("[3] reading the time course for the injury response")
tp_mean, tp_pct = {}, {}
for f in sorted((DATA / "h5ad").glob("GSE137398_ONCRGCs_*.h5ad")):
    x = ad.read_h5ad(f)
    tp = str(x.obs["timepoint"].iloc[0])
    x.obs["type"] = lab.set_index("cell")["type"].reindex(x.obs_names).values
    x = x[x.obs["type"].isin(all_types)].copy()
    if not sparse.issparse(x.X):
        x.X = sparse.csr_matrix(x.X)
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    keep = [g for g in tfs if g in x.var_names]
    sub = x[:, keep].X
    sub = sub.toarray() if sparse.issparse(sub) else np.asarray(sub)
    ty = x.obs["type"].astype(str).to_numpy()
    tp_mean[tp] = pd.DataFrame(sub, columns=keep).groupby(ty).mean().reindex(columns=tfs)
    tp_pct[tp] = pd.DataFrame(sub > 0, columns=keep).groupby(ty).mean().reindex(columns=tfs)
    print(f"    {tp:8s} {x.n_obs:6,d} cells")

have_tp = [t for t in EARLY if t in tp_mean]
ctrl = tp_mean.get("control")


def injury_change(tname):
    if ctrl is None or not have_tp or tname not in ctrl.index:
        return pd.Series(np.nan, index=tfs)
    e = pd.concat([tp_mean[t].reindex([tname]) for t in have_tp]).mean(0)
    return np.log2((e + 0.05) / (ctrl.loc[tname] + 0.05))


# ---------------------------------------------------------------- per-target ranking
def rank_for(tname):
    m = (tarr == tname)
    pct_t = det[m].mean(0)
    pct_rest = det[~m].mean(0)
    pct_res = pct_by_type.reindex([t for t in RES_TYPES if t in pct_by_type.index])[tfs].mean(0).to_numpy()
    mu_t, mu_rest = X[m].mean(0), X[~m].mean(0)
    # the target type is excluded from its own comparison group, otherwise a gene expressed only in
    # the target type automatically scores as "tracks vulnerability" simply because that type is vulnerable
    low_ex = [t for t in low_types if t != tname]
    high_ex = [t for t in high_types if t != tname]
    lv = (mean_by_type.reindex(low_ex)[tfs].mean(0) - mean_by_type.reindex(high_ex)[tfs].mean(0)).to_numpy()
    # pct_rest averages over 42 types, so a gene detected in 85% of every type and 95% of the target
    # still shows a positive difference. Compare with the best OTHER type instead, and count how many
    # types express the gene at all, so broadly expressed genes cannot look specific.
    others = [t for t in pct_by_type.index if t != tname]
    pct_other_types = pct_by_type.loc[others, tfs]
    pct_max_other = pct_other_types.max(0).to_numpy()
    n_types_expr = (pct_by_type[tfs] >= 0.25).sum(0).to_numpy()
    df = pd.DataFrame({"TF": tfs, "pct_target": pct_t, "pct_resilient": pct_res, "pct_rest": pct_rest,
                       "pct_max_other_type": pct_max_other,
                       "spec_vs_rest": pct_t - pct_rest, "spec_vs_res": pct_t - pct_res,
                       "spec_vs_best_other": pct_t - pct_max_other,
                       "n_types_expressed": n_types_expr,
                       "mean_target": mu_t, "lfc_vs_rest": np.log2((mu_t + 1e-9) / (mu_rest + 1e-9)),
                       "low_vs_high": lv})
    df = df[(df.pct_target >= MIN_PCT) & (df.spec_vs_rest > 0) & (df.spec_vs_res > 0)].copy()
    gi = {g: i for i, g in enumerate(tfs)}
    ranks = pd.DataFrame(X[:, [gi[g] for g in df.TF]]).rank(axis=0).to_numpy()
    n1, n2 = m.sum(), (~m).sum()
    df["auroc"] = (ranks[m].sum(0) - n1 * (n1 + 1) / 2) / (n1 * n2)
    df["d_injury"] = injury_change(tname).reindex(df.TF).to_numpy()
    df["_tmp"] = 0
    # a small positive value is not evidence; require the gene to be clearly higher in the other
    # vulnerable types before calling it part of a vulnerability programme
    thr = float(np.nanpercentile(np.abs(lv), 75))
    df["identity_risk"] = (df.low_vs_high <= thr)
    # vulnerability score: expressed in the target, clearly lower in the resilient types, and higher
    # in the other vulnerable types. This is the ranking for the experiment where subtype resolution
    # comes from the marker stain rather than from the transcription factor itself.
    z = lambda v: (v - np.nanmean(v)) / (np.nanstd(v) + 1e-12)
    df["vuln_score"] = z(df.spec_vs_res.to_numpy()) + z(df.low_vs_high.to_numpy()) \
        + 0.5 * z(np.nan_to_num(df.d_injury.to_numpy() if "d_injury" in df else np.zeros(len(df))))
    return df.reset_index(drop=True)


PAN_MAX = 0.75          # a gene expressed in more than this fraction of all types is pan-RGC, not informative

tables, strict_tables = {}, {}
for t in targets:
    n = int((tarr == t).sum())
    df = rank_for(t)
    df.round(4).to_csv(OUT / f"tfs_{t}_all.csv", index=False)

    # Table A, the primary list. Subtype resolution in the experiment comes from the marker stain, so
    # the factor does not have to be unique to the target type; it has to be expressed there, low in the
    # resilient types, and higher in vulnerable types generally. Pan-RGC genes are removed.
    pan_cut = int(PAN_MAX * len(all_types))
    A = df[(df.n_types_expressed <= pan_cut) & (df.spec_vs_res >= 0.10)].sort_values("vuln_score", ascending=False)
    A.round(4).to_csv(OUT / f"tfs_{t}_vulnerability.csv", index=False)
    tables[t] = A

    # Table B, strictly specific factors, for reference. Ranked against the best other type, so a gene
    # expressed everywhere scores near zero however high it is in the target.
    B = df[df.spec_vs_best_other > 0].sort_values("spec_vs_best_other", ascending=False)
    B.round(4).to_csv(OUT / f"tfs_{t}_specific.csv", index=False)
    strict_tables[t] = B

    print(f"\n[4] {t}  ({n} control cells).  {len(df)} TFs pass the basic filters, "
          f"{len(A)} enter the vulnerability list, {len(B)} are more enriched here than in any other type.")
    showA = ["TF", "pct_target", "pct_resilient", "spec_vs_res", "low_vs_high", "d_injury",
             "n_types_expressed", "auroc", "identity_risk", "vuln_score"]
    print("    A. expressed here, low in resilient types, higher in vulnerable types (primary list)")
    print(A.head(12)[showA].round(3).to_string(index=False))
    showB = ["TF", "pct_target", "pct_max_other_type", "spec_vs_best_other", "n_types_expressed",
             "low_vs_high", "identity_risk"]
    print("\n    B. most specific to this type (for reference; identity genes expected here)")
    print(B.head(8)[showB].round(3).to_string(index=False))

# ---------------------------------------------------------------- shared between the two types
if len(tables) >= 2:
    ks = list(tables)
    sh = tables[ks[0]][["TF", "vuln_score", "spec_vs_res", "low_vs_high", "d_injury"]].merge(
        tables[ks[1]][["TF", "vuln_score", "spec_vs_res", "d_injury"]], on="TF", suffixes=(f"_{ks[0]}", f"_{ks[1]}"))
    sh["min_score"] = sh[[f"vuln_score_{ks[0]}", f"vuln_score_{ks[1]}"]].min(1)
    sh = sh.sort_values("min_score", ascending=False)
    sh.round(4).to_csv(OUT / "shared_C28_C36.csv", index=False)
    print(f"\n[5] TFs enriched in BOTH {ks[0]} and {ks[1]}: {len(sh)}")
    if len(sh):
        print(sh.head(12).round(3).to_string(index=False))

# ---------------------------------------------------------------- recommended panel
panel = []
for t, df in tables.items():
    for _, r in df.head(40).iterrows():
        reason = []
        if r.pct_target >= 0.40:
            reason.append("expressed in most target cells")
        if r.spec_vs_res >= 0.15:
            reason.append("low in resilient types")
        if not r.identity_risk:
            reason.append("also higher in vulnerable types generally")
        if pd.notna(r.d_injury) and r.d_injury > 0:
            reason.append("induced after crush")
        if len(reason) >= 3:
            # tier A also rises in the other vulnerable types, so it is more likely part of a death
            # programme; tier B is specific to the target type and may instead be an identity gene,
            # in which case knockdown risks changing what the cell is rather than whether it survives
            panel.append({"TF": r.TF, "target_type": t, "tier": "B" if r.identity_risk else "A",
                          "pct_target": round(r.pct_target, 3),
                          "spec_vs_res": round(r.spec_vs_res, 3), "d_injury": round(r.d_injury, 3)
                          if pd.notna(r.d_injury) else np.nan, "reasons": "; ".join(reason)})
panel = pd.DataFrame(panel).drop_duplicates(subset=["TF", "target_type"])
if len(panel):
    panel = panel.sort_values(["tier", "spec_vs_res"], ascending=[True, False])
panel.to_csv(OUT / "sgrna_panel.csv", index=False)
print(f"\n[6] recommended sgRNA panel: {len(panel)} entries (see sgrna_panel.csv)")
if len(panel):
    print(panel.to_string(index=False))

# ---------------------------------------------------------------- figures
for t, df in tables.items():
    gl = list(df.head(TOP_N).TF)[::-1]          # df is now the vulnerability-ranked table
    if not gl:
        continue
    mat = pct_by_type.reindex(index=order, columns=gl)
    fig, ax = plt.subplots(figsize=(0.19 * len(order) + 2.8, 0.22 * len(gl) + 1.5))
    yy, xx = np.meshgrid(range(len(gl)), range(len(order)), indexing="ij")
    v = mat.T.to_numpy()
    sc_ = ax.scatter(xx.ravel(), yy.ravel(), s=(v.ravel() * 46).clip(0.4, None), c=v.ravel(),
                     cmap="Reds", vmin=0, vmax=float(np.nanmax(v)), edgecolors="#777777", linewidths=0.2)
    ax.set_yticks(range(len(gl)), gl, fontsize=6.5)
    ax.set_xticks(range(len(order)), ["C" + s.split("_")[0] for s in order], rotation=90, fontsize=5.5)
    for lb, ty in zip(ax.get_xticklabels(), order):
        if ty == t:
            lb.set_color(RED); lb.set_fontsize(7.5)
        elif ty in RES_TYPES:
            lb.set_color(BLUE); lb.set_fontsize(7)
    ax.set_xlabel("RGC types, ordered by 2-week survival (left: most die, right: most survive)", fontsize=7.5)
    ax.set_title(f"Transcription factors expressed in {t} and linked to vulnerability\n"
                 f"(red label: target type, blue: the resilient Fig. 6 types; pan-RGC genes removed)",
                 fontsize=9)
    cb = fig.colorbar(sc_, ax=ax, fraction=0.025, pad=0.02)
    cb.set_label("fraction of cells expressing", fontsize=6.5)
    cb.ax.tick_params(labelsize=6)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, f"k1_candidates_{t}")

    # time course of the top hits in the target type
    gl2 = list(df.head(6).TF)
    tps = [p for p in TIMEPOINTS if p in tp_mean]
    fig, axes = plt.subplots(1, len(gl2), figsize=(1.55 * len(gl2), 2.1), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, g in zip(axes, gl2):
        yt = [tp_mean[p].loc[t, g] if t in tp_mean[p].index else np.nan for p in tps]
        yl = [tp_mean[p].reindex(low_types)[g].mean() for p in tps]
        yh = [tp_mean[p].reindex(high_types)[g].mean() for p in tps]
        ax.plot(range(len(tps)), yt, color=RED, lw=1.8, marker="o", ms=3, label=t.split("_")[0])
        ax.plot(range(len(tps)), yl, color=GREY, lw=1.0, ls="--", label="low-survival third")
        ax.plot(range(len(tps)), yh, color=BLUE, lw=1.0, ls=":", label="high-survival third")
        ax.set_title(g, fontsize=8.5)
        ax.set_xticks(range(len(tps)), tps, rotation=90, fontsize=6)
        ax.tick_params(axis="y", labelsize=6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("mean expression\n(log normalised)", fontsize=7.5)
    axes[-1].legend(fontsize=5.5, frameon=False, loc="upper right")
    fig.suptitle(f"Top candidates in {t} across the time course", fontsize=9.5, y=1.04)
    save(fig, f"k2_timecourse_{t}")

print(f"\n[7] tables and figures in {OUT}")
