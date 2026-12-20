"""Step 4. Transcription-factor (TF) activity linked to RGC susceptibility / resilience.

Idea
  A TF's own mRNA is often too low to measure in single cells. Instead we infer
  its ACTIVITY from whether its known target genes (CollecTRI database) are
  up or down in each cell (decoupler, univariate linear model "ulm").

Two complementary tests
  A. Across all RGC types (main test, avoids the "label = cell type" problem):
     for each TF, correlate the mean activity of each type in UNINJURED retina
     with that type's survival after crush (log2 relative survival at 2 weeks,
     44 types). A TF whose activity predicts survival across many unrelated
     types is a candidate survival regulator, not just a marker of one type.
  B. The four Fig. 6 types: is the TF consistently higher in BOTH susceptible
     types (C28, C36) than in BOTH resilient types (C33, C43), or the reverse?

Depth control: activity is regressed on log(total UMI) before averaging,
because C43 has ~4x more UMI than C33 (see check_panels_BD.py).

Inputs  data/processed/control_all_types_counts.h5ad, cell_labels_all_timepoints.csv
Outputs results/04_tf_activity/  (tables + three figures, PNG and PDF)

Usage (PowerShell, nvrep environment; needs internet the first time to fetch CollecTRI):
    pip install decoupler scanpy
    cd NV-Rep/04_tf_analysis
    python 04_tf_activity.py
"""
import _paths as _P  # shared folders, see _paths.py
import warnings
from pathlib import Path

import anndata as ad
import decoupler as dc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ROOT = _P.ROOT
DATA = ROOT / "data" / "processed"
OUT = ROOT / "results" / "04_tf_activity"
OUT.mkdir(parents=True, exist_ok=True)
NET_CSV = ROOT / "data" / "collectri_mouse.csv"

SUS, RES = ["28_FmidiOFF", "36_Novel"], ["33_M1", "43_AlphaONS"]
FIG6 = SUS + RES
MIN_CELLS = 20            # types with fewer control cells are too noisy
RED, BLUE, GREY = "#D22F2F", "#2F70B7", "#9A9A9A"

# ---- Arial is REQUIRED for every figure. No silent fallback to another font.
def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:                      # register the Windows copies if the cache missed them
        for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
            p = _P.FONT_DIR / fn
            if p.exists():
                font_manager.fontManager.addfont(str(p))
        have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        raise RuntimeError("Arial font not found. Figures must use Arial; install Arial and re-run.")


require_arial()
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"],
                     "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.bf": "Arial:bold",
                     "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold",
                     "pdf.fonttype": 42, "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    # verify: every font embedded in the PDF must be Arial
    import re as _re
    fonts = set(_re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)", (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem} (fonts: {', '.join(sorted(f.decode() for f in fonts))})")


# ------------------------------------------------------------ 1. survival per type
lab = pd.read_csv(DATA / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = pd.DataFrame({"n_control": cnt["control"], "n_2w": cnt["2w"],
                     "rel_surv_2w": share["2w"] / share["control"]})
surv = surv[surv.n_control >= MIN_CELLS]
surv["log2_rel_surv_2w"] = np.log2(surv.rel_surv_2w + 0.02)
surv.to_csv(OUT / "type_survival_2w.csv")
print(f"[1] {len(surv)} RGC types with >= {MIN_CELLS} control cells; Unassigned cells excluded")

# ------------------------------------------------------------ 2. normalise
a = ad.read_h5ad(DATA / "control_all_types_counts.h5ad")
a = a[a.obs["type"].isin(surv.index)].copy()
a.obs["log_umi"] = np.log10(a.obs["total_counts"])
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
print(f"[2] {a.n_obs:,} control cells x {a.n_vars:,} genes, log-normalised")

# ------------------------------------------------------------ 3. TF activity
if NET_CSV.exists():
    net = pd.read_csv(NET_CSV)
else:
    try:
        net = dc.op.collectri(organism="mouse")
    except Exception as e:          # fallback: human CollecTRI with Title-case symbols
        print(f"    mouse CollecTRI failed ({e}); using human CollecTRI converted to mouse symbols")
        net = dc.op.collectri(organism="human")
        net["source"] = net["source"].str.capitalize()
        net["target"] = net["target"].str.capitalize()
    net.to_csv(NET_CSV, index=False)
net = net[net["target"].isin(a.var_names)]
dc.mt.ulm(data=a, net=net, tmin=5)
act = a.obsm["score_ulm"].copy()                   # cells x TFs
act = act.loc[:, act.notna().all() & (act.std() > 0)]
print(f"[3] activity inferred for {act.shape[1]} TFs (>= 5 targets detected)")

# depth-adjusted activity: residual of a linear fit on log UMI
X = np.c_[np.ones(len(a)), a.obs["log_umi"].to_numpy()]
beta = np.linalg.lstsq(X, act.to_numpy(), rcond=None)[0]
act_adj = pd.DataFrame(act.to_numpy() - X @ beta + act.to_numpy().mean(0), index=act.index, columns=act.columns)

# TF mRNA: fraction of cells expressing the TF itself (a knockout target must be expressed)
tf_in = [t for t in act.columns if t in a.var_names]
pct = pd.Series(np.asarray((a[:, tf_in].X > 0).mean(0)).ravel(), index=tf_in)

# ------------------------------------------------------------ 4A. across-type association
types = a.obs["type"].astype(str).to_numpy()
mean_raw = act.groupby(types).mean().loc[surv.index]
mean_adj = act_adj.groupby(types).mean().loc[surv.index]
y = surv["log2_rel_surv_2w"]
res = []
for tf in act.columns:
    r1, p1 = spearmanr(mean_raw[tf], y)
    r2, p2 = spearmanr(mean_adj[tf], y)
    res.append((tf, r1, p1, r2, p2))
res = pd.DataFrame(res, columns=["TF", "rho_surv", "p_surv", "rho_surv_depthadj", "p_surv_depthadj"]).set_index("TF")
res["fdr_surv"] = multipletests(res.p_surv, method="fdr_bh")[1]
res["fdr_surv_depthadj"] = multipletests(res.p_surv_depthadj, method="fdr_bh")[1]

# ------------------------------------------------------------ 4B. Fig. 6 four types
m4 = act_adj.groupby(types).mean().loc[FIG6]
res[[f"act_{t}" for t in FIG6]] = m4.T.to_numpy()
res["sus_minus_res"] = m4.loc[SUS].mean() - m4.loc[RES].mean()
lo_s, hi_s = m4.loc[SUS].min(), m4.loc[SUS].max()
lo_r, hi_r = m4.loc[RES].min(), m4.loc[RES].max()
res["fig6_pattern"] = np.select([lo_s > hi_r, hi_s < lo_r], ["susceptible_high", "resilient_high"], "mixed")
res["pct_cells_expressing_TF"] = pct.reindex(res.index)

# ------------------------------------------------------------ 5. candidate call
# Consistent direction: across-type correlation and the Fig. 6 pattern agree.
res["direction"] = np.where(res.rho_surv_depthadj < 0, "susceptibility_TF", "resilience_TF")
agree = ((res.direction == "susceptibility_TF") & (res.fig6_pattern == "susceptible_high")) | \
        ((res.direction == "resilience_TF") & (res.fig6_pattern == "resilient_high"))
res["candidate"] = (res.fdr_surv_depthadj < 0.10) & agree & (res.pct_cells_expressing_TF >= 0.05)
res = res.sort_values("rho_surv_depthadj")
res.round(4).to_csv(OUT / "tf_activity_vs_survival.csv")
cand = res[res.candidate]
print(f"[4] TFs with FDR < 0.10 (depth-adjusted, across types): {(res.fdr_surv_depthadj < 0.10).sum()}")
print(f"    candidates (also consistent in the 4 Fig. 6 types, TF expressed in >= 5% cells): {len(cand)}")
cols = ["rho_surv_depthadj", "fdr_surv_depthadj", "fig6_pattern", "pct_cells_expressing_TF"]
print("\n    Susceptibility TFs (activity high in types that die):")
print(cand[cand.direction == "susceptibility_TF"][cols].head(15).round(3).to_string())
print("\n    Resilience TFs (activity high in types that survive):")
print(cand[cand.direction == "resilience_TF"][cols].sort_values("rho_surv_depthadj", ascending=False)
      .head(15).round(3).to_string())

# ------------------------------------------------------------ 6. figures
# (a) volcano: across-type correlation with survival
fig, ax = plt.subplots(figsize=(3.8, 3.4))
nl = -np.log10(res.fdr_surv_depthadj.clip(lower=1e-10))
col = np.where(~res.candidate, GREY, np.where(res.direction == "susceptibility_TF", RED, BLUE))
ax.scatter(res.rho_surv_depthadj, nl, s=10, c=col, linewidths=0, alpha=0.85)
ax.axhline(1, color="#555555", lw=0.7, ls="--")
lab_tf = pd.concat([cand[cand.direction == "susceptibility_TF"].head(6),
                    cand[cand.direction == "resilience_TF"].tail(6)])
for tf, r in lab_tf.iterrows():
    ax.annotate(tf, (r.rho_surv_depthadj, -np.log10(max(r.fdr_surv_depthadj, 1e-10))),
                fontsize=6.5, xytext=(3 if r.rho_surv_depthadj < 0 else -3, 2), textcoords="offset points",
                ha="left" if r.rho_surv_depthadj < 0 else "right")
ax.set_xlabel(f"Spearman rho, TF activity vs survival\n({len(surv)} RGC types, depth-adjusted)", fontsize=8.5)
ax.set_ylabel("-log10 FDR", fontsize=9)
ax.set_title("TF activity predicts RGC type survival", fontsize=10, pad=16)
ax.set_ylim(0, nl.max() * 1.12 + 0.2)
ax.set_xlim(-1.08, 1.08)
ax.spines[["top", "right"]].set_visible(False)
ax.text(0.0, 1.01, "Susceptibility TFs", color=RED, transform=ax.transAxes, va="bottom", fontsize=7.5)
ax.text(1.0, 1.01, "Resilience TFs", color=BLUE, transform=ax.transAxes, va="bottom", ha="right", fontsize=7.5)
save(fig, "A_volcano_tf_vs_survival")

# (b) heatmap: top candidates across the four Fig. 6 types
top = pd.concat([cand[cand.direction == "susceptibility_TF"].head(8),
                 cand[cand.direction == "resilience_TF"].tail(8)])
if len(top):
    z = top[[f"act_{t}" for t in FIG6]]
    z = z.sub(z.mean(1), axis=0).div(z.std(1) + 1e-9, axis=0).clip(-1.5, 1.5)
    fig, ax = plt.subplots(figsize=(2.9, 0.22 * len(z) + 1.2))
    im = ax.imshow(z.to_numpy(), cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
    ax.set_xticks(range(4), ["C28\nSus.", "C36\nSus.", "C33\nRes.", "C43\nRes."], fontsize=7.5)
    ax.set_yticks(range(len(z)), z.index, fontsize=7.5)
    for t, lbl in zip(ax.get_yticklabels(), top.direction):
        t.set_color(RED if lbl == "susceptibility_TF" else BLUE)
    cb = fig.colorbar(im, ax=ax, fraction=0.08, pad=0.04)
    cb.set_label("Scaled TF activity", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    ax.set_title("Candidate TF activity\nin Fig. 6 RGC types", fontsize=9)
    save(fig, "B_heatmap_candidates_fig6_types")

# (c) scatter: two strongest candidates, type mean activity vs survival
picks = [t for t in [cand[cand.direction == "susceptibility_TF"].index[:1].tolist(),
                     cand[cand.direction == "resilience_TF"].index[-1:].tolist()] for t in t]
for tf in picks:
    fig, ax = plt.subplots(figsize=(3.0, 2.8))
    xx, yy = mean_adj[tf], y
    c = [RED if t in SUS else BLUE if t in RES else GREY for t in xx.index]
    ax.scatter(xx, yy, s=[36 if t in FIG6 else 16 for t in xx.index], c=c, edgecolors="white", linewidths=0.6)
    for t in FIG6:
        ax.annotate("C" + t.split("_")[0], (xx[t], yy[t]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    r = res.loc[tf]
    ax.set_title(f"{tf}  (rho = {r.rho_surv_depthadj:.2f}, FDR = {r.fdr_surv_depthadj:.1e})", fontsize=8.5)
    ax.set_xlabel(f"{tf} activity (type mean)", fontsize=8.5)
    ax.set_ylabel("log2 relative survival, 2 wk", fontsize=8.5)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, f"C_scatter_{tf}")

print(f"\n[5] Results written to {OUT}")
