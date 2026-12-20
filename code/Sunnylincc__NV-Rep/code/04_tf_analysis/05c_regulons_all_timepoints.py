"""Step 5c. Build RGC regulons from ALL 7 timepoints; test survival on CONTROL cells only.

Same method as step 5 (CollecTRI links kept only if RGC co-expression supports them,
background-corrected, binomial test against chance), but co-expression is measured on
~70,000 labelled RGCs from control, 12 h, 1 d, 2 d, 4 d, 1 wk and 2 wk after crush.
TF activity and the survival test use only the uninjured control cells, exactly as in
step 5, so the survival question is unchanged.

Two co-expression modes, both run and reported:
  A  within_type_timepoint  metacells are centred within each type x timepoint.
                            Most conservative: only more cells, injury dynamics removed.
  B  within_type            metacells are centred within each type, across timepoints.
                            Uses injury-induced changes (TF goes up, targets follow), so
                            more power, but genes co-induced by injury without being
                            direct targets can also pass (partly controlled by the
                            random-gene background).
Both modes centre within type, so between-type differences never count as co-expression.

TF expression filter: detected in >= 10% of cells of at least one type x timepoint group,
so injury-induced TFs (for example Atf3) can have a regulon.

Outputs  results/05c_all_timepoints/<mode>/tf_activity_vs_survival.csv, regulon_summary.csv
         results/05c_all_timepoints/comparison_with_step5.csv
Usage:
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 05c_regulons_all_timepoints.py
    python 04b_plot_volcano.py results\\05c_all_timepoints\\within_type
"""
import _paths as _P  # shared folders, see _paths.py
import os
import re
import warnings
from pathlib import Path

os.environ.setdefault("LOKY_MAX_CPU_COUNT", "4")

import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.stats import binom, spearmanr
from sklearn.cluster import KMeans
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
NET_CSV = DATA / "collectri_mouse.csv"
RESULTS = ROOT / "results"
OUT = RESULTS / "05c_all_timepoints"
OUT.mkdir(parents=True, exist_ok=True)

SUS, RES = ["28_FmidiOFF", "36_Novel"], ["33_M1", "43_AlphaONS"]
FIG6 = SUS + RES
TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
MIN_CELLS, TF_PCT, TARGET_PCT = 20, 0.10, 0.01
METACELL, R_MIN, TMIN, N_BG = 20, 0.10, 5, 200
REG_FDR, FDR, TAU_ID, SEED = 0.05, 0.10, 0.80, 0
MODES = {"within_type_timepoint": ["type", "timepoint"], "within_type": ["type"]}


def col_mean(M):
    return np.asarray(M.mean(0)).ravel()


# ---------------------------------------------------------------- survival (control only, as before)
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = pd.DataFrame({"n_control": cnt["control"], "rel_surv_2w": share["2w"] / share["control"]})
surv = surv[surv.n_control >= MIN_CELLS]
y = np.log2(surv.rel_surv_2w + 0.02)
indep = [t for t in surv.index if t not in FIG6]

# ---------------------------------------------------------------- load all timepoints
labels = lab.set_index("cell")["type"]
parts = []
for f in sorted((DATA / "h5ad").glob("GSE137398_ONCRGCs_*.h5ad")):
    x = ad.read_h5ad(f)
    tp = str(x.obs["timepoint"].iloc[0])
    x.obs["type"] = labels.reindex(x.obs_names).values
    x = x[x.obs["type"].isin(surv.index)].copy()
    x.obs["timepoint"] = tp
    if not sparse.issparse(x.X):
        x.X = sparse.csr_matrix(x.X)
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    parts.append(x)
    print(f"    {tp:8s} {x.n_obs:6,d} labelled cells")
a = ad.concat(parts, join="inner", merge="same")
del parts
a.obs["group"] = a.obs["type"].astype(str) + "|" + a.obs["timepoint"].astype(str)
a.obs["log_umi"] = np.log10(a.obs["total_counts"])
print(f"[1] {a.n_obs:,} cells from {a.obs.timepoint.nunique()} timepoints, {a.n_vars:,} genes")

# ---------------------------------------------------------------- expression filters
net = pd.read_csv(NET_CSV)
det = (a.X > 0)
pct_all = pd.Series(col_mean(det), index=a.var_names)
tf_cand = sorted(set(net["source"]) & set(a.var_names))
tfi = [a.var_names.get_loc(g) for g in tf_cand]
grp = a.obs["group"].to_numpy()
big = [g for g, n in a.obs["group"].value_counts().items() if n >= MIN_CELLS]
pct_grp = pd.DataFrame({g: col_mean(det[grp == g][:, tfi]) for g in big}, index=tf_cand)
tf_ok = pct_grp.index[pct_grp.max(1) >= TF_PCT]
tg_ok = pct_all.index[pct_all >= TARGET_PCT]
net1 = net[net["source"].isin(tf_ok) & net["target"].isin(tg_ok) & (net["source"] != net["target"])].copy()
print(f"[2] TFs expressed in >= {TF_PCT:.0%} of some type x timepoint group: {len(tf_ok)}; links: {len(net1):,}")

rng = np.random.default_rng(SEED)
bg_pool = pct_all.index[(pct_all >= 0.05) & ~pct_all.index.isin(net["source"])]
bg_genes = list(rng.choice(bg_pool, size=min(N_BG, len(bg_pool)), replace=False))
genes_needed = sorted(set(net1["source"]) | set(net1["target"]) | set(bg_genes))
Xg = a.X[:, [a.var_names.get_loc(g) for g in genes_needed]]

# metacells within each type x timepoint (shared by both modes)
sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat", batch_key="timepoint")
pcs = sc.pp.pca(a[:, a.var["highly_variable"]].copy(), n_comps=30, copy=True).obsm["X_pca"]
mc = np.empty(a.n_obs, dtype=object)
for g in np.unique(grp):
    idx = np.where(grp == g)[0]
    k = max(1, len(idx) // METACELL)
    lk = KMeans(n_clusters=k, n_init=3, random_state=SEED).fit_predict(pcs[idx]) if k > 1 else np.zeros(len(idx), int)
    mc[idx] = [f"{g}|{j}" for j in lk]
ids, inv = np.unique(mc, return_inverse=True)
G = sparse.csr_matrix((np.ones(a.n_obs), (inv, np.arange(a.n_obs))), shape=(len(ids), a.n_obs))
G = sparse.diags(1 / np.asarray(G.sum(1)).ravel()) @ G
M_all = pd.DataFrame(np.asarray((G @ Xg).todense()), index=ids, columns=genes_needed)
meta = pd.DataFrame([i.split("|")[:2] for i in ids], index=ids, columns=["type", "timepoint"])
print(f"[3] {len(ids):,} metacells (~{METACELL} cells, within type x timepoint)")

# control cells for activity and survival (identical to step 5)
ctrl = a[a.obs["timepoint"] == "control"].copy()
types_c = ctrl.obs["type"].astype(str).to_numpy()


def run_mode(mode, keys):
    d = OUT / mode
    d.mkdir(exist_ok=True)
    gkey = meta[keys].agg("|".join, axis=1)
    keep = (gkey.map(gkey.value_counts()) >= 3).values
    M, gk = M_all[keep], gkey[keep]
    Mc = M - M.groupby(gk.values).transform("mean")
    Z = (Mc - Mc.mean()) / (Mc.std(ddof=0) + 1e-12)
    tg_all = sorted(net1["target"].unique())
    Zt = Z[tg_all].to_numpy()
    R_raw = Z[bg_genes].to_numpy().T @ Zt / len(Z)
    base = np.median(R_raw, axis=0)
    p0 = float(np.mean(np.abs(R_raw - base) > R_MIN) / 2)
    base = pd.Series(base, index=tg_all)
    rows = []
    for tf, sub in net1.groupby("source"):
        tg = sub["target"].to_numpy()
        rr = (Z[tg].to_numpy() * Z[[tf]].to_numpy()).mean(0) - base.loc[tg].to_numpy()
        rows.append(pd.DataFrame({"source": tf, "target": tg, "weight": sub["weight"].to_numpy(), "r_excess": rr}))
    links = pd.concat(rows, ignore_index=True)
    links["supported"] = np.sign(links["weight"]) * links["r_excess"] > R_MIN
    s = links.groupby("source").agg(targets_collectri=("target", "size"), targets_rgc_supported=("supported", "sum"))
    s["p_regulon"] = binom.sf(s.targets_rgc_supported - 1, s.targets_collectri, p0)
    s["fdr_regulon"] = multipletests(s.p_regulon, method="fdr_bh")[1]
    s["regulon_kept"] = (s.fdr_regulon < REG_FDR) & (s.targets_rgc_supported >= TMIN)
    s.to_csv(d / "regulon_summary.csv")
    reg = links[links.supported & links.source.isin(s.index[s.regulon_kept])]
    print(f"\n[{mode}] {len(M):,} metacells; chance rate {p0:.3f}; "
          f"regulons kept: {int(s.regulon_kept.sum())} of {len(s)}")
    if reg.empty:
        return None, s

    b = ad.AnnData(X=ctrl.X, obs=ctrl.obs[["log_umi"]].copy(), var=pd.DataFrame(index=ctrl.var_names))
    dc.mt.ulm(data=b, net=reg[["source", "target", "weight"]], tmin=TMIN)
    act = b.obsm["score_ulm"]
    act = act.loc[:, act.notna().all() & (act.std() > 0)]
    X = np.c_[np.ones(b.n_obs), b.obs["log_umi"].to_numpy()]
    beta = np.linalg.lstsq(X, act.to_numpy(), rcond=None)[0]
    adj = pd.DataFrame(act.to_numpy() - X @ beta + act.to_numpy().mean(0), index=act.index, columns=act.columns)
    tm = adj.groupby(types_c).mean()

    out = []
    for tf in adj.columns:
        r, p = spearmanr(tm.loc[indep, tf], y.loc[indep])
        out.append((tf, r, p))
    res = pd.DataFrame(out, columns=["TF", "rho_surv_depthadj", "p_surv"]).set_index("TF")
    res["fdr_surv_depthadj"] = multipletests(res.p_surv, method="fdr_bh")[1]
    res["n_types"] = len(indep)
    m4 = tm.loc[FIG6, res.index]
    for t in FIG6:
        res[f"act_{t}"] = m4.loc[t]
    res["sus_minus_res"] = m4.loc[SUS].mean() - m4.loc[RES].mean()
    lo_s, hi_s, lo_r, hi_r = m4.loc[SUS].min(), m4.loc[SUS].max(), m4.loc[RES].min(), m4.loc[RES].max()
    res["fig6_pattern"] = np.select([lo_s > hi_r, hi_s < lo_r], ["susceptible_high", "resilient_high"], "mixed")
    res = res.join(s[["targets_collectri", "targets_rgc_supported"]])
    res["tf_max_pct_in_a_group"] = pct_grp.max(1).reindex(res.index).round(3)
    res["tf_max_pct_group"] = pct_grp.idxmax(1).reindex(res.index)
    res["direction"] = np.where(res.rho_surv_depthadj < 0, "susceptibility_TF", "resilience_TF")
    agree = ((res.direction == "susceptibility_TF") & (res.fig6_pattern == "susceptible_high")) | \
            ((res.direction == "resilience_TF") & (res.fig6_pattern == "resilient_high"))
    res["candidate"] = (res.fdr_surv_depthadj < FDR) & agree
    res = res.sort_values("rho_surv_depthadj")
    res.round(4).to_csv(d / "tf_activity_vs_survival.csv")
    cand = res[res.candidate]
    cols = ["rho_surv_depthadj", "fdr_surv_depthadj", "fig6_pattern", "targets_rgc_supported",
            "tf_max_pct_in_a_group", "tf_max_pct_group"]
    print(f"    FDR < {FDR} in {len(indep)} independent types: {(res.fdr_surv_depthadj < FDR).sum()}; "
          f"candidates: {len(cand)}")
    for lbl, dirn, asc in [("Susceptibility", "susceptibility_TF", True), ("Resilience", "resilience_TF", False)]:
        print(f"    {lbl} TFs:")
        c = cand[cand.direction == dirn].sort_values("rho_surv_depthadj", ascending=asc)
        print(c[cols].to_string() if len(c) else "      none")
    return res, s


results, summaries = {}, {}
for m, k in MODES.items():
    results[m], summaries[m] = run_mode(m, k)

# ---------------------------------------------------------------- compare with step 5
cmp_ = pd.DataFrame()
s5 = RESULTS / "05_rgc_regulons" / "tf_activity_vs_survival.csv"
if s5.exists():
    cmp_ = pd.read_csv(s5, index_col=0)[["rho_surv_depthadj", "candidate"]].add_suffix("_step5_control_only")
for m, r in results.items():
    if r is not None:
        cmp_ = cmp_.join(r[["rho_surv_depthadj", "candidate"]].add_suffix(f"_{m}"), how="outer")
for m, s_ in summaries.items():
    cmp_ = cmp_.join(s_[["regulon_kept"]].rename(columns={"regulon_kept": f"regulon_kept_{m}"}), how="outer")
# a regulon kept only when injury dynamics are used (mode B) but not within timepoints (mode A)
# may reflect co-induction by injury rather than direct regulation
if all(f"regulon_kept_{m}" in cmp_ for m in MODES):
    cmp_["regulon_only_with_injury_dynamics"] = cmp_["regulon_kept_within_type"].fillna(False).astype(bool) & \
        ~cmp_["regulon_kept_within_type_timepoint"].fillna(False).astype(bool)
cc = [c for c in cmp_.columns if c.startswith("candidate")]
cmp_[cc] = cmp_[cc].fillna(False).astype(bool)
cmp_["n_candidate"] = cmp_[cc].sum(1)
cmp_ = cmp_.sort_values("n_candidate", ascending=False)
cmp_.round(4).to_csv(OUT / "comparison_with_step5.csv")
print("\n[compare] candidate in step 5 (control-only regulons) and in each all-timepoint mode")
extra = [c for c in ["regulon_only_with_injury_dynamics"] if c in cmp_]
print(cmp_[cmp_.n_candidate > 0][cc + ["n_candidate"] + extra].to_string())
print(f"\nResults in {OUT}")
