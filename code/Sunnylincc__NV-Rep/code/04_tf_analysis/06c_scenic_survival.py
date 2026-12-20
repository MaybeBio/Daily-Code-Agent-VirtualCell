"""Step 6c (Windows, nvrep environment). Survival test on pySCENIC regulon activity,
and a consensus table across all methods.

Same logic as step 5: AUCell activity is depth-adjusted, averaged per type,
correlated with survival across the 39 types NOT in Fig. 6, then checked in the
four Fig. 6 types. SCENIC regulons come only from RGC data (co-expression +
motif enrichment), so they are an independent way to build RGC regulons.

Inputs   data/scenic/auc_mtx.csv, regulons.csv, rgc_control_cells.csv (from 06a/06b)
         results/04_tf_activity, 05_rgc_regulons, 05b_sensitivity (if present)
Outputs  results/06_pyscenic/tf_activity_vs_survival.csv   (plot with 04b_plot_volcano.py)
         results/06_pyscenic/consensus_all_methods.csv      one row per TF, all lines of evidence
Usage:
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 06c_scenic_survival.py
    python 04b_plot_volcano.py results\\06_pyscenic
"""
import _paths as _P  # shared folders, see _paths.py
import ast
import re
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ROOT = _P.ROOT
DATA = ROOT / "data" / "processed"
S = ROOT / "data" / "scenic"
RESULTS = ROOT / "results"
OUT = RESULTS / "06_pyscenic"
OUT.mkdir(parents=True, exist_ok=True)

SUS, RES = ["28_FmidiOFF", "36_Novel"], ["33_M1", "43_AlphaONS"]
FIG6 = SUS + RES
MIN_CELLS, FDR, TAU_ID = 20, 0.10, 0.80

# ---------------------------------------------------------------- survival per type
lab = pd.read_csv(DATA / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = pd.DataFrame({"n_control": cnt["control"], "rel_surv_2w": share["2w"] / share["control"]})
surv = surv[surv.n_control >= MIN_CELLS]
y = np.log2(surv.rel_surv_2w + 0.02)
indep = [t for t in surv.index if t not in FIG6]

# ---------------------------------------------------------------- AUCell activity
auc = pd.read_csv(S / "auc_mtx.csv", index_col=0)
cells = pd.read_csv(S / "rgc_control_cells.csv", index_col=0).reindex(auc.index)
assert cells["type"].notna().all(), "cell IDs in auc_mtx.csv do not match rgc_control_cells.csv"
auc.columns = [re.sub(r"\(\+\)|\(-\)|_\(\d+g\)", "", c).strip() for c in auc.columns]
auc = auc.T.groupby(level=0).mean().T                       # one column per TF
auc = auc.loc[:, auc.std() > 0]
types = cells["type"].astype(str).to_numpy()
log_umi = np.log10(cells["total_counts"].to_numpy())
print(f"[1] {auc.shape[0]:,} cells, {auc.shape[1]} SCENIC regulons")

X = np.c_[np.ones(len(auc)), log_umi]
beta = np.linalg.lstsq(X, auc.to_numpy(), rcond=None)[0]
adj = pd.DataFrame(auc.to_numpy() - X @ beta + auc.to_numpy().mean(0), index=auc.index, columns=auc.columns)
tm = adj.groupby(types).mean()

# regulon size (number of target genes) from regulons.csv
size = pd.Series(dtype=float)
try:
    reg = pd.read_csv(S / "regulons.csv", index_col=[0, 1], header=[0, 1])
    tg = reg[("Enrichment", "TargetGenes")].apply(lambda s: {g for g, _ in ast.literal_eval(s)})
    size = tg.groupby(level=0).apply(lambda x: len(set().union(*x)))
except Exception as e:
    print(f"    (regulon sizes not read: {e})")

# ---------------------------------------------------------------- survival association
rows = []
for tf in adj.columns:
    r, p = spearmanr(tm.loc[indep, tf], y.loc[indep])
    ra, pa = spearmanr(tm.loc[surv.index, tf], y)
    rows.append((tf, r, p, ra, pa))
res = pd.DataFrame(rows, columns=["TF", "rho_surv_depthadj", "p_surv", "rho_all_types", "p_all_types"]).set_index("TF")
res["fdr_surv_depthadj"] = multipletests(res.p_surv, method="fdr_bh")[1]
res["n_types"] = len(indep)
m4 = tm.loc[FIG6, res.index]
for t in FIG6:
    res[f"act_{t}"] = m4.loc[t]
res["sus_minus_res"] = m4.loc[SUS].mean() - m4.loc[RES].mean()
lo_s, hi_s, lo_r, hi_r = m4.loc[SUS].min(), m4.loc[SUS].max(), m4.loc[RES].min(), m4.loc[RES].max()
res["fig6_pattern"] = np.select([lo_s > hi_r, hi_s < lo_r], ["susceptible_high", "resilient_high"], "mixed")
res["regulon_size"] = size.reindex(res.index)

# TF mRNA: detection and type restriction
a = ad.read_h5ad(DATA / "control_all_types_counts.h5ad")
a = a[a.obs_names.isin(auc.index)]
g = [t for t in res.index if t in a.var_names]
E = a[:, g].X
E = E.toarray() if sparse.issparse(E) else np.asarray(E)
E = np.log1p(E / a.obs["total_counts"].to_numpy()[:, None] * 1e4)
t_a = a.obs["type"].astype(str).to_numpy()
mean_t = pd.DataFrame({t: E[t_a == t].mean(0) for t in surv.index}, index=g)
pct_t = pd.DataFrame({t: (E[t_a == t] > 0).mean(0) for t in surv.index}, index=g)
xn = mean_t.div(mean_t.max(1) + 1e-12, axis=0)
res["tau_type_specificity"] = ((1 - xn).sum(1) / (xn.shape[1] - 1)).reindex(res.index).round(3)
res["type_restricted"] = res["tau_type_specificity"] >= TAU_ID
res["top_expressing_type"] = mean_t.idxmax(1).reindex(res.index)
res["tf_max_pct_in_a_type"] = pct_t.max(1).reindex(res.index).round(3)

res["direction"] = np.where(res.rho_surv_depthadj < 0, "susceptibility_TF", "resilience_TF")
agree = ((res.direction == "susceptibility_TF") & (res.fig6_pattern == "susceptible_high")) | \
        ((res.direction == "resilience_TF") & (res.fig6_pattern == "resilient_high"))
res["candidate"] = (res.fdr_surv_depthadj < FDR) & agree
res = res.sort_values("rho_surv_depthadj")
res.round(4).to_csv(OUT / "tf_activity_vs_survival.csv")

cand = res[res.candidate]
cols = ["rho_surv_depthadj", "fdr_surv_depthadj", "fig6_pattern", "regulon_size",
        "tf_max_pct_in_a_type", "type_restricted", "top_expressing_type"]
print(f"[2] FDR < {FDR} in {len(indep)} independent types: {(res.fdr_surv_depthadj < FDR).sum()} regulons;"
      f" candidates (also consistent in Fig. 6 types): {len(cand)}")
print("\n    Susceptibility TFs:")
print(cand[cand.direction == "susceptibility_TF"][cols].to_string())
print("\n    Resilience TFs:")
print(cand[cand.direction == "resilience_TF"][cols].sort_values("rho_surv_depthadj", ascending=False).to_string())

# ---------------------------------------------------------------- consensus across methods
ev = pd.DataFrame(index=sorted(set(res.index)))
sources = {"step4_collectri": RESULTS / "04_tf_activity" / "tf_activity_vs_survival.csv",
           "step5_rgc_filtered": RESULTS / "05_rgc_regulons" / "tf_activity_vs_survival.csv",
           "step6_pyscenic": OUT / "tf_activity_vs_survival.csv"}
for name, path in sources.items():
    if path.exists():
        d = pd.read_csv(path, index_col=0)
        ev = ev.join(d[["rho_surv_depthadj", "candidate"]].rename(
            columns={"rho_surv_depthadj": f"rho_{name}", "candidate": f"cand_{name}"}), how="outer")
sens = RESULTS / "05b_sensitivity" / "sensitivity_summary.csv"
if sens.exists():
    ev = ev.join(pd.read_csv(sens, index_col=0)[["robustness"]].rename(columns={"robustness": "robustness_05b"}), how="outer")
cand_cols = [c for c in ev.columns if c.startswith("cand_")]
ev[cand_cols] = ev[cand_cols].fillna(False).astype(bool)
ev["n_methods_candidate"] = ev[cand_cols].sum(1)
rho_cols = [c for c in ev.columns if c.startswith("rho_")]
signs = np.sign(ev[rho_cols])
ev["direction_consistent"] = signs.apply(lambda r: r.dropna().nunique() <= 1, axis=1)
ev["direction"] = np.where(ev[rho_cols].mean(1) < 0, "susceptibility_TF", "resilience_TF")
ev = ev.sort_values(["n_methods_candidate", "direction"], ascending=[False, True])
ev.round(3).to_csv(OUT / "consensus_all_methods.csv")
print(f"\n[3] Consensus (candidate in how many of: {', '.join(c[5:] for c in cand_cols)})")
print(ev[ev.n_methods_candidate > 0][cand_cols + ["n_methods_candidate", "direction", "direction_consistent"]
      + (["robustness_05b"] if "robustness_05b" in ev else [])].to_string())
print(f"\nResults in {OUT}")
