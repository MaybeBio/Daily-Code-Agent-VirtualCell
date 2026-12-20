"""Step 8. Injury-induced TF activity and RGC type survival (finding susceptibility TFs).

Steps 4-5 asked: does a TF's activity BEFORE injury predict survival? That mostly
finds resilience TFs, because pro-death programmes are switched on only after crush.
Here we ask the mirror question: is a TF induced MORE after crush in the types that die?

For every RGC type and TF
    change = mean activity over the early timepoints (12 h, 1 d, 2 d)  -  control activity
Early timepoints only: from 4 d on, most cells of susceptible types have died and the
survivors may be atypical (survivor bias).

Test (same logic as step 5)
    Spearman rho between the change and log2 survival across the 39 types NOT in Fig. 6
      rho < 0: induced more in types that die     -> susceptibility TF (red)
      rho > 0: induced more in types that survive -> resilience TF (blue)
    Fig. 6 check: the change in C28 and C36 must be beyond that in C33 and C43.
    Per-timepoint rhos (12 h, 1 d, 2 d) are reported to show consistency.
Depth: activity is depth-adjusted WITHIN each timepoint (keeps the injury effect,
removes depth differences between cells of the same timepoint).
TF activity: CollecTRI (step 4 network), so results are comparable with step 4.

Outputs  results/08_injury_induced/tf_injury_vs_survival.csv  (plot with 04b_plot_volcano.py)
         results/08_injury_induced/type_change_matrix.csv       (types x TFs, the change)
Usage:
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 08_injury_induced_tfs.py
    python 04b_plot_volcano.py results\\08_injury_induced
"""
import _paths as _P  # shared folders, see _paths.py
import os
import warnings
from pathlib import Path

os.environ.setdefault("LOKY_MAX_CPU_COUNT", "4")

import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
OUT = ROOT / "results" / "08_injury_induced"
OUT.mkdir(parents=True, exist_ok=True)

SUS, RES = ["28_FmidiOFF", "36_Novel"], ["33_M1", "43_AlphaONS"]
FIG6 = SUS + RES
EARLY = ["12h", "1d", "2d"]
MIN_CELLS = 20          # control cells per type (type inclusion, as before)
MIN_CELLS_TP = 10       # cells per type at a timepoint to use that timepoint
TF_PCT = 0.05           # TF mRNA detected in >= 5% of cells of some type (control or early)
FDR = 0.10
CHECK = ["Atf3", "Atf4", "Ddit3", "Jun", "Klf6", "Atf2", "Hdac1", "Meis2"]

# ---------------------------------------------------------------- survival
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = pd.DataFrame({"n_control": cnt["control"], "rel_surv_2w": share["2w"] / share["control"]})
surv = surv[surv.n_control >= MIN_CELLS]
y = np.log2(surv.rel_surv_2w + 0.02)
labels = lab.set_index("cell")["type"]
net = pd.read_csv(DATA / "collectri_mouse.csv")

# ---------------------------------------------------------------- activity per timepoint
type_means, pct_tf, ncell = {}, {}, {}
for f in sorted((DATA / "h5ad").glob("GSE137398_ONCRGCs_*.h5ad")):
    x = ad.read_h5ad(f)
    tp = str(x.obs["timepoint"].iloc[0])
    if tp not in ["control"] + EARLY:
        continue
    x.obs["type"] = labels.reindex(x.obs_names).values
    x = x[x.obs["type"].isin(surv.index)].copy()
    if not sparse.issparse(x.X):
        x.X = sparse.csr_matrix(x.X)
    types = x.obs["type"].astype(str).to_numpy()
    tf_g = [g for g in net["source"].unique() if g in x.var_names]
    det = (x[:, tf_g].X > 0)
    pct_tf[tp] = pd.DataFrame({t: np.asarray(det[types == t].mean(0)).ravel() for t in np.unique(types)}, index=tf_g)
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    dc.mt.ulm(data=x, net=net[net["target"].isin(x.var_names)], tmin=5)
    act = x.obsm["score_ulm"]
    act = act.loc[:, act.notna().all()]
    X = np.c_[np.ones(x.n_obs), np.log10(x.obs["total_counts"].to_numpy())]
    beta = np.linalg.lstsq(X, act.to_numpy(), rcond=None)[0]
    adj = pd.DataFrame(act.to_numpy() - X @ beta + act.to_numpy().mean(0), index=act.index, columns=act.columns)
    type_means[tp] = adj.groupby(types).mean()
    ncell[tp] = pd.Series(types).value_counts()
    print(f"    {tp:8s} {x.n_obs:6,d} cells, {act.shape[1]} TFs scored")
    del x

tfs = sorted(set.intersection(*[set(m.columns) for m in type_means.values()]))
ctrl = type_means["control"][tfs]

# change = mean over early timepoints (each with >= MIN_CELLS_TP cells) minus control
early_stack = []
for tp in EARLY:
    m = type_means[tp][tfs].copy()
    ok = ncell[tp].reindex(m.index).fillna(0) >= MIN_CELLS_TP
    early_stack.append((m[ok] - ctrl.reindex(m[ok].index)).assign(_tp=tp))
E = pd.concat(early_stack)
n_tp = E.groupby(level=0).size()
change = E.drop(columns="_tp").groupby(level=0).mean()
change = change[n_tp.reindex(change.index) >= 2]                 # type needs >= 2 of 3 early timepoints
change.to_csv(OUT / "type_change_matrix.csv")
indep = [t for t in surv.index if t not in FIG6 and t in change.index]
fig6_ok = all(t in change.index for t in FIG6)
print(f"[1] change computed for {change.shape[0]} types x {change.shape[1]} TFs; "
      f"{len(indep)} independent types; Fig. 6 types all present: {fig6_ok}")

# ---------------------------------------------------------------- survival association
rows = []
for tf in tfs:
    r, p = spearmanr(change.loc[indep, tf], y.loc[indep])
    per_tp = []
    for tp in EARLY:
        d = E[E._tp == tp][tf]
        d = d.loc[[t for t in indep if t in d.index]]
        per_tp.append(spearmanr(d, y.loc[d.index])[0] if len(d) >= 10 else np.nan)
    rows.append((tf, r, p, *per_tp))
res = pd.DataFrame(rows, columns=["TF", "rho_surv_depthadj", "p_surv", "rho_12h", "rho_1d", "rho_2d"]).set_index("TF")
res["fdr_surv_depthadj"] = multipletests(res.p_surv, method="fdr_bh")[1]
res["n_types"] = len(indep)
res["timepoints_same_sign"] = (np.sign(res[["rho_12h", "rho_1d", "rho_2d"]]).eq(np.sign(res.rho_surv_depthadj), axis=0)).sum(1)
res["mean_change_all_types"] = change[tfs].mean().reindex(res.index)

if fig6_ok:
    m4 = change.loc[FIG6, tfs]
    for t in FIG6:
        res[f"change_{t}"] = m4.loc[t].reindex(res.index)
    res["sus_minus_res"] = (m4.loc[SUS].mean() - m4.loc[RES].mean()).reindex(res.index)
    lo_s, hi_s = m4.loc[SUS].min(), m4.loc[SUS].max()
    lo_r, hi_r = m4.loc[RES].min(), m4.loc[RES].max()
    res["fig6_pattern"] = pd.Series(np.select([lo_s > hi_r, hi_s < lo_r], ["susceptible_high", "resilient_high"], "mixed"),
                                    index=m4.columns).reindex(res.index)
else:
    res["sus_minus_res"] = np.nan
    res["fig6_pattern"] = "not_available"

pct_all = pd.concat(pct_tf.values(), axis=1)
res["tf_max_pct_in_a_type"] = pct_all.max(1).reindex(res.index).round(3)
res["direction"] = np.where(res.rho_surv_depthadj < 0, "susceptibility_TF", "resilience_TF")
agree = ((res.direction == "susceptibility_TF") & (res.fig6_pattern == "susceptible_high")) | \
        ((res.direction == "resilience_TF") & (res.fig6_pattern == "resilient_high"))
res["candidate"] = (res.fdr_surv_depthadj < FDR) & agree & (res.tf_max_pct_in_a_type >= TF_PCT)
# labels for 04b_plot_volcano.py
res["plot_title"] = "Injury-induced TF activity predicts RGC type survival"
res["x_measure"] = "Spearman rho, injury-induced TF activity change vs survival"
res["y_measure"] = "Injury-induced change, susceptible minus resilient\n(C28, C36 vs C33, C43)"
res = res.sort_values("rho_surv_depthadj")
res.round(4).to_csv(OUT / "tf_injury_vs_survival.csv")
res.round(4).to_csv(OUT / "tf_activity_vs_survival.csv")        # same table, name expected by 04b

sig = res[res.fdr_surv_depthadj < FDR]
cand = res[res.candidate]
print(f"[2] FDR < {FDR}: {len(sig)} TFs ({(sig.direction == 'susceptibility_TF').sum()} susceptibility, "
      f"{(sig.direction == 'resilience_TF').sum()} resilience); candidates: {len(cand)} "
      f"({(cand.direction == 'susceptibility_TF').sum()} susceptibility, {(cand.direction == 'resilience_TF').sum()} resilience)")
cols = ["rho_surv_depthadj", "fdr_surv_depthadj", "rho_12h", "rho_1d", "rho_2d", "fig6_pattern",
        "mean_change_all_types", "tf_max_pct_in_a_type"]
print("\n    Susceptibility TFs (induced more in types that die):")
print(cand[cand.direction == "susceptibility_TF"][cols].round(3).to_string())
print("\n    Resilience TFs (induced more in types that survive):")
print(cand[cand.direction == "resilience_TF"][cols].sort_values("rho_surv_depthadj", ascending=False).round(3).to_string())
print("\n[3] Selected TFs (known injury-response TFs and earlier candidates):")
print(res.reindex([t for t in CHECK if t in res.index])[["rho_surv_depthadj", "fdr_surv_depthadj",
      "mean_change_all_types", "fig6_pattern", "candidate"]].round(3).to_string())
print(f"\nResults in {OUT}")
