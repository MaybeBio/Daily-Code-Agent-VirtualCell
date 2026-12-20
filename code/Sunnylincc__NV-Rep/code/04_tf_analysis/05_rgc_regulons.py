"""Step 5. RGC-specific TF regulons and a truly independent survival test.

What changes compared with step 4
  1. RGC expression filter. A TF is kept only if its own mRNA is detected in
     >= 10% of cells in at least one RGC type. Targets must be detected in >= 1%
     of RGCs.
  2. RGC co-expression filter. CollecTRI is a generic (mostly non-neuronal)
     database. For every TF -> target link we check the RGC data: across RGC
     "metacells" (small groups of ~20 similar cells within one type), after
     removing each type's average (so only WITHIN-type variation counts), the
     target must co-vary with the TF in the direction CollecTRI says, by more
     than it co-varies with random expressed genes (empirical background):
     activation r - r_bg > +R_MIN, repression r - r_bg < -R_MIN. Links that RGCs do not
     support are removed. A TF needs >= 5 supported targets.
  3. Independent survival test. The main correlation with survival uses the
     39 types that are NOT in Fig. 6 (C28, C33, C36, C43 left out). The Fig. 6
     types are then used only for the separate 4-type check.
  4. Identity flag (data driven, no literature injected). For each TF, tau =
     how restricted its expression is to few RGC types (0 = everywhere, 1 = one
     type only). tau >= 0.8 is flagged "type-restricted": its link to survival may
     reflect cell identity rather than vulnerability.
  Literature and the lab's in vivo screen are NOT used here; they are kept for
  an external validation step.

Inputs   data/processed/control_all_types_counts.h5ad, cell_labels_all_timepoints.csv,
         data/collectri_mouse.csv (saved by step 4),
         results/04_tf_activity/tf_activity_vs_survival.csv (for comparison)
Outputs  results/05_rgc_regulons/
         rgc_filtered_network.csv          TF, target, weight, RGC correlation
         regulon_summary.csv               targets kept per TF
         tf_activity_vs_survival.csv       same columns as step 4 (+ extra), plot with 04b
         comparison_step4_vs_step5.csv / .png / .pdf

Usage (PowerShell):
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 05_rgc_regulons.py
    python 04b_plot_volcano.py results\\05_rgc_regulons
"""
import _paths as _P  # shared folders, see _paths.py
import re
import warnings
from pathlib import Path

import anndata as ad
import decoupler as dc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager
from scipy import sparse
from scipy.stats import binom, spearmanr
from sklearn.cluster import KMeans
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ROOT = _P.ROOT
DATA = ROOT / "data" / "processed"
NET_CSV = ROOT / "data" / "collectri_mouse.csv"
STEP4 = ROOT / "results" / "04_tf_activity" / "tf_activity_vs_survival.csv"
OUT = ROOT / "results" / "05_rgc_regulons"
OUT.mkdir(parents=True, exist_ok=True)

SUS, RES = ["28_FmidiOFF", "36_Novel"], ["33_M1", "43_AlphaONS"]
FIG6 = SUS + RES
MIN_CELLS = 20          # min control cells per type
TF_PCT = 0.10           # TF detected in >= 10% of cells of at least one type
TARGET_PCT = 0.01       # target detected in >= 1% of all RGCs
METACELL = 20           # cells per metacell
R_MIN = 0.10            # min co-expression in the CollecTRI direction
TMIN = 5                # min supported targets per TF
N_BG = 200              # random background genes for the co-expression null
FDR = 0.10
TAU_ID = 0.80           # type-restricted threshold
SEED = 0


# ---------------------------------------------------------------- Arial only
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
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"],
                     "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold",
                     "pdf.fonttype": 42, "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)", (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem} (fonts: {', '.join(sorted(f.decode() for f in fonts))})")


def col_mean(M):
    return np.asarray(M.mean(0)).ravel()


# ---------------------------------------------------------------- 1. survival
lab = pd.read_csv(DATA / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = pd.DataFrame({"n_control": cnt["control"], "rel_surv_2w": share["2w"] / share["control"]})
surv = surv[surv.n_control >= MIN_CELLS]
surv["log2_rel_surv_2w"] = np.log2(surv.rel_surv_2w + 0.02)
indep = [t for t in surv.index if t not in FIG6]
print(f"[1] {len(surv)} types; independent survival test uses {len(indep)} types (Fig. 6 types left out)")

# ---------------------------------------------------------------- 2. normalise
a = ad.read_h5ad(DATA / "control_all_types_counts.h5ad")
a = a[a.obs["type"].isin(surv.index)].copy()
a.obs["log_umi"] = np.log10(a.obs["total_counts"])
if not sparse.issparse(a.X):
    a.X = sparse.csr_matrix(a.X)
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
types = a.obs["type"].astype(str).to_numpy()
print(f"[2] {a.n_obs:,} cells x {a.n_vars:,} genes")

# ---------------------------------------------------------------- 3. expression filters
net = pd.read_csv(NET_CSV)
det = (a.X > 0)
pct_all = pd.Series(col_mean(det), index=a.var_names)
tf_cand = sorted(set(net["source"]) & set(a.var_names))
pct_type = pd.DataFrame({t: col_mean(det[types == t][:, [a.var_names.get_loc(g) for g in tf_cand]])
                         for t in surv.index}, index=tf_cand)
tf_ok = pct_type.index[pct_type.max(1) >= TF_PCT]
tg_ok = pct_all.index[pct_all >= TARGET_PCT]
net1 = net[net["source"].isin(tf_ok) & net["target"].isin(tg_ok)].copy()
print(f"[3] CollecTRI TFs present in data: {len(tf_cand)}; expressed in >= {TF_PCT:.0%} of cells of some type: {len(tf_ok)}")
print(f"    links after expression filter: {len(net1):,} (of {len(net):,})")

# ---------------------------------------------------------------- 4. metacells
sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat")
pcs = sc.pp.pca(a[:, a.var["highly_variable"]].copy(), n_comps=30, copy=True).obsm["X_pca"]
mc = np.empty(a.n_obs, dtype=object)
for t in surv.index:
    idx = np.where(types == t)[0]
    k = max(1, len(idx) // METACELL)
    lab_k = KMeans(n_clusters=k, n_init=5, random_state=SEED).fit_predict(pcs[idx]) if k > 1 else np.zeros(len(idx), int)
    mc[idx] = [f"{t}|{j}" for j in lab_k]
# background genes: random expressed non-TF genes, used as an empirical null for co-expression
rng = np.random.default_rng(SEED)
bg_pool = pct_all.index[(pct_all >= 0.05) & ~pct_all.index.isin(net["source"])]
bg_genes = list(rng.choice(bg_pool, size=min(N_BG, len(bg_pool)), replace=False))
genes_needed = sorted(set(net1["source"]) | set(net1["target"]) | set(bg_genes))
gi = [a.var_names.get_loc(g) for g in genes_needed]
Xg = a.X[:, gi]
mc_ids, mc_inv = np.unique(mc, return_inverse=True)
G = sparse.csr_matrix((np.ones(a.n_obs), (mc_inv, np.arange(a.n_obs))), shape=(len(mc_ids), a.n_obs))
G = sparse.diags(1 / np.asarray(G.sum(1)).ravel()) @ G
M = np.asarray((G @ Xg).todense()) if sparse.issparse(Xg) else G @ Xg        # metacells x genes
M = pd.DataFrame(M, index=mc_ids, columns=genes_needed)
print(f"[4] {len(mc_ids)} metacells (~{METACELL} cells each, built within each type)")

# ---------------------------------------------------------------- 5. co-expression filter
# Co-expression is measured WITHIN types: each type's mean is removed first.
# Otherwise a TF and a target that merely both differ between types (for example
# both track survival) would look co-expressed, which would make the filter circular.
mc_type = pd.Series([m.split("|")[0] for m in M.index], index=M.index)
multi = mc_type.map(mc_type.value_counts()) >= 3            # types with >= 3 metacells
M = M[multi.values]
Mc = M - M.groupby(mc_type[multi].values).transform("mean")
Z = (Mc - Mc.mean()) / (Mc.std(ddof=0) + 1e-12)
print(f"    within-type co-expression uses {len(M)} metacells from {mc_type[multi].nunique()} types")
# Empirical background: after library-size normalisation, many gene pairs look weakly
# co-expressed simply because they share the same size factor. For each target we
# therefore take its median correlation with N_BG random expressed genes as the
# baseline, and require the TF to beat that baseline by R_MIN in the expected direction.
tg_all = sorted(net1["target"].unique())
Zt = Z[tg_all].to_numpy()
baseline = pd.Series(np.median(Z[bg_genes].to_numpy().T @ Zt / len(Z), axis=0), index=tg_all)
r = []
for tf, sub in net1.groupby("source"):
    tg = sub["target"].to_numpy()
    rr = (Z[tg].to_numpy() * Z[[tf]].to_numpy()).mean(0)            # Pearson r across metacells
    r.append(pd.DataFrame({"source": tf, "target": tg, "weight": sub["weight"].to_numpy(), "r_rgc": rr}))
net1 = pd.concat(r, ignore_index=True)
net1["r_background"] = net1["target"].map(baseline)
net1["r_excess"] = net1["r_rgc"] - net1["r_background"]
net1["supported"] = np.sign(net1["weight"]) * net1["r_excess"] > R_MIN
# Chance rate: how often a RANDOM gene passes the same test for these targets.
# A TF's regulon is kept only if it has more supported targets than chance
# (one-sided binomial test, BH FDR < 0.05) and at least TMIN of them.
R_bg = (Z[bg_genes].to_numpy().T @ Zt / len(Z)) - baseline.to_numpy()        # bg genes x targets
p0 = float(np.mean(np.abs(R_bg) > R_MIN) / 2)                                  # one direction
net1 = net1[net1["source"] != net1["target"]]
summ = net1.groupby("source").agg(targets_collectri=("target", "size"), targets_rgc_supported=("supported", "sum"))
summ["targets_rgc_supported"] = summ["targets_rgc_supported"].astype(int)
summ["fraction_supported"] = (summ.targets_rgc_supported / summ.targets_collectri).round(3)
summ["chance_fraction"] = round(p0, 3)
summ["p_regulon"] = binom.sf(summ.targets_rgc_supported - 1, summ.targets_collectri, p0)
summ["fdr_regulon"] = multipletests(summ.p_regulon, method="fdr_bh")[1]
summ["regulon_kept"] = (summ.fdr_regulon < 0.05) & (summ.targets_rgc_supported >= TMIN)
net2 = net1[net1["supported"] & net1["source"].isin(summ.index[summ.regulon_kept])]
print(f"    chance rate per link (random genes): {p0:.3f}")
summ["tf_max_pct_in_a_type"] = pct_type.max(1).reindex(summ.index).round(3)
summ.sort_values("targets_rgc_supported", ascending=False).to_csv(OUT / "regulon_summary.csv")
net1.round(4).to_csv(OUT / "rgc_filtered_network.csv", index=False)
print(f"[5] TFs whose RGC-supported targets exceed chance (FDR < 0.05, >= {TMIN} targets): "
      f"{int(summ.regulon_kept.sum())} of {len(summ)}; links kept: {len(net2):,}")

# ---------------------------------------------------------------- 6. activity with RGC regulons
dc.mt.ulm(data=a, net=net2[["source", "target", "weight"]], tmin=TMIN)
act = a.obsm["score_ulm"].copy()
act = act.loc[:, act.notna().all() & (act.std() > 0)]
X = np.c_[np.ones(a.n_obs), a.obs["log_umi"].to_numpy()]
beta = np.linalg.lstsq(X, act.to_numpy(), rcond=None)[0]
act_adj = pd.DataFrame(act.to_numpy() - X @ beta + act.to_numpy().mean(0), index=act.index, columns=act.columns)
tmean = act_adj.groupby(types).mean()
print(f"[6] activity inferred for {act.shape[1]} TFs")

# ---------------------------------------------------------------- 7. survival association
y = surv["log2_rel_surv_2w"]
rows = []
for tf in act.columns:
    r39, p39 = spearmanr(tmean.loc[indep, tf], y.loc[indep])
    r43, p43 = spearmanr(tmean.loc[surv.index, tf], y)
    rows.append((tf, r39, p39, r43, p43))
res = pd.DataFrame(rows, columns=["TF", "rho_surv_depthadj", "p_surv", "rho_all_types", "p_all_types"]).set_index("TF")
res["fdr_surv_depthadj"] = multipletests(res.p_surv, method="fdr_bh")[1]
res["fdr_all_types"] = multipletests(res.p_all_types, method="fdr_bh")[1]
res["n_types"] = len(indep)

m4 = tmean.loc[FIG6, res.index]
for t in FIG6:
    res[f"act_{t}"] = m4.loc[t]
res["sus_minus_res"] = m4.loc[SUS].mean() - m4.loc[RES].mean()
lo_s, hi_s, lo_r, hi_r = m4.loc[SUS].min(), m4.loc[SUS].max(), m4.loc[RES].min(), m4.loc[RES].max()
res["fig6_pattern"] = np.select([lo_s > hi_r, hi_s < lo_r], ["susceptible_high", "resilient_high"], "mixed")

# identity flag: tau specificity of TF mRNA across types
tf_expr = pd.DataFrame({t: col_mean(a[types == t][:, [g for g in res.index if g in a.var_names]].X)
                        for t in surv.index}, index=[g for g in res.index if g in a.var_names])
xn = tf_expr.div(tf_expr.max(1) + 1e-12, axis=0)
res["tau_type_specificity"] = ((1 - xn).sum(1) / (xn.shape[1] - 1)).reindex(res.index).round(3)
res["type_restricted"] = res["tau_type_specificity"] >= TAU_ID
res["top_expressing_type"] = tf_expr.idxmax(1).reindex(res.index)
res["tf_max_pct_in_a_type"] = pct_type.max(1).reindex(res.index).round(3)
res = res.join(summ[["targets_collectri", "targets_rgc_supported", "fraction_supported"]])

res["direction"] = np.where(res.rho_surv_depthadj < 0, "susceptibility_TF", "resilience_TF")
agree = ((res.direction == "susceptibility_TF") & (res.fig6_pattern == "susceptible_high")) | \
        ((res.direction == "resilience_TF") & (res.fig6_pattern == "resilient_high"))
res["candidate"] = (res.fdr_surv_depthadj < FDR) & agree
res = res.sort_values("rho_surv_depthadj")
res.round(4).to_csv(OUT / "tf_activity_vs_survival.csv")

cand = res[res.candidate]
cols = ["rho_surv_depthadj", "fdr_surv_depthadj", "fig6_pattern", "targets_rgc_supported",
        "tf_max_pct_in_a_type", "type_restricted", "top_expressing_type"]
print(f"[7] FDR < {FDR} in the {len(indep)} independent types: {(res.fdr_surv_depthadj < FDR).sum()} TFs;"
      f" candidates (also consistent in Fig. 6 types): {len(cand)}")
print("\n    Susceptibility TFs:")
print(cand[cand.direction == "susceptibility_TF"][cols].to_string())
print("\n    Resilience TFs:")
print(cand[cand.direction == "resilience_TF"][cols].sort_values("rho_surv_depthadj", ascending=False).to_string())

# ---------------------------------------------------------------- 8. compare with step 4
if STEP4.exists():
    s4 = pd.read_csv(STEP4, index_col=0)
    cmp_ = pd.DataFrame({"rho_step4_collectri_43types": s4["rho_surv_depthadj"],
                         "candidate_step4": s4["candidate"].astype(bool)}).join(
        res[["rho_surv_depthadj", "candidate"]].rename(columns={"rho_surv_depthadj": "rho_step5_rgc_39types",
                                                                "candidate": "candidate_step5"}), how="outer")
    cmp_["status"] = np.select(
        [cmp_.candidate_step4.fillna(False) & cmp_.candidate_step5.fillna(False),
         cmp_.candidate_step4.fillna(False) & cmp_.rho_step5_rgc_39types.isna(),
         cmp_.candidate_step4.fillna(False),
         cmp_.candidate_step5.fillna(False)],
        ["kept", "dropped_no_RGC_regulon", "dropped_not_significant", "new_in_step5"], "")
    cmp_.round(4).to_csv(OUT / "comparison_step4_vs_step5.csv")
    print("\n[8] Step 4 candidates after RGC filtering:")
    for s in ["kept", "dropped_no_RGC_regulon", "dropped_not_significant", "new_in_step5"]:
        g = cmp_.index[cmp_.status == s].tolist()
        print(f"    {s:26s} {len(g):3d}  {', '.join(g)}")

    both = cmp_.dropna(subset=["rho_step4_collectri_43types", "rho_step5_rgc_39types"])
    fig, ax = plt.subplots(figsize=(3.6, 3.4))
    ax.scatter(both.rho_step4_collectri_43types, both.rho_step5_rgc_39types, s=6, c="#C8C8C8", linewidths=0)
    k = both[both.status == "kept"]
    ax.scatter(k.rho_step4_collectri_43types, k.rho_step5_rgc_39types, s=18, c="#1F5FA8", edgecolors="white", lw=0.3)
    for tf, rr in k.iterrows():
        ax.annotate(tf, (rr.rho_step4_collectri_43types, rr.rho_step5_rgc_39types), fontsize=6,
                    xytext=(2, 2), textcoords="offset points")
    rr_all = spearmanr(both.rho_step4_collectri_43types, both.rho_step5_rgc_39types)[0]
    ax.axhline(0, color="#999999", lw=0.5)
    ax.axvline(0, color="#999999", lw=0.5)
    ax.set_xlabel("rho, generic CollecTRI (43 types)", fontsize=8.5)
    ax.set_ylabel("rho, RGC-filtered regulons (39 independent types)", fontsize=8.5)
    ax.set_title(f"Robustness of TF-survival links (rho = {rr_all:.2f})", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=7.5)
    save(fig, "comparison_step4_vs_step5")

print(f"\nResults in {OUT}")
