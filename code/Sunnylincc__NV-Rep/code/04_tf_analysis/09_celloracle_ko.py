"""Step 9 (WSL, CellOracle environment). Virtual knockout of candidate TFs (Fig. 7g).

Question: if a candidate TF is knocked out, does the RGC's gene expression move
toward the profile of types that die after crush, or of types that survive?

How it works
  1. Control RGCs (up to CELLS_PER_TYPE per type, 43 types), 3,000 variable genes + the
     candidate TFs, raw counts.
  2. CellOracle learns a gene regulatory network (GRN): the mouse promoter base GRN
     (motif-based, mm10) says which TF CAN bind near which gene, and a regularised
     regression on these RGCs keeps the links the data support.
  3. For each TF: set its expression to 0 and let the change propagate through the GRN
     (3 steps). Result: the predicted change of every gene in every cell.
  4. Read-outs (projected onto the predicted change)
     survival score  genes weighted by their correlation with type survival across the
                     39 types NOT in Fig. 6 (higher = more like resilient types)
     NV-Rep score    genes weighted by the Fig. 6 combined primary score, sign flipped
                     so that higher = more resilient (ties Fig. 7 to Fig. 6)
  5. Null: the same knockout for NULL_N random expressed TFs from the GRN. Each candidate
     gets an empirical p (two-sided) against this null.
  Expected: knocking out a resilience TF lowers the scores (cells become more vulnerable-
  like); knocking out a susceptibility TF raises them.

Inputs   data/processed/control_all_types_counts.h5ad, cell_labels_all_timepoints.csv
         candidate lists from results/04_tf_activity, 05_rgc_regulons, 08_injury_induced
         Fig. 6 ranking (FIG6_RANKING)
Outputs  results/09_celloracle_ko/ko_summary.csv, ko_per_type.csv, figures (Arial)
Run through 09_run_celloracle.sh (it installs the environment the first time).
"""
import _paths as _P  # shared folders, see _paths.py
import logging
import os
import re
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager
from scipy.stats import spearmanr

# matplotlib subsets fonts when it writes a PDF and fontTools narrates every glyph at
# INFO level, which buries the actual output.
logging.getLogger("fontTools").setLevel(logging.WARNING)
logging.getLogger("fontTools.subset").setLevel(logging.WARNING)

import celloracle as co

ROOT = Path(os.environ.get("RGC_ROOT", str(_P.ROOT)))
FIG6_RANKING = Path(os.environ.get("FIG6_RANKING", str(_P.RANKING_CSV)))
PROC = ROOT / "data" / "processed"
RES = ROOT / "results"
# Base GRN: "promoter" = CellOracle mouse promoter motif scan (DNA-binding TFs only)
#           "collectri" = CollecTRI TF-target links (same database as step 4; also covers
#                         chromatin regulators such as Hdac1, Ezh2, Arid4b, Ep300)
#           "scatac"    = CellOracle mouse scATAC atlas base GRN, motifs scanned in accessible
#                         regions rather than in every promoter. It is built on mm9 and it is not
#                         tissue specific, CellOracle ships no brain or retina variant, so it is a
#                         third independent network for the agreement comparison in step 9c and
#                         not a neural specific one.
# choose with:  python 09_celloracle_ko.py collectri
#           "retina"    = the retina specific base GRN built by step 31 from GSE181251 peaks,
#                         mm10, motifs scanned only in regions open in retina
BASE_GRN = sys.argv[1] if len(sys.argv) > 1 else "promoter"
assert BASE_GRN in ("promoter", "collectri", "scatac", "retina"), \
    "base GRN must be 'promoter', 'collectri', 'scatac' or 'retina'"
OUT = RES / {"promoter": "09_celloracle_ko", "collectri": "09_celloracle_ko_collectri",
             "scatac": "09_celloracle_ko_scatac", "retina": "09_celloracle_ko_retina"}[BASE_GRN]
OUT.mkdir(parents=True, exist_ok=True)

CELLS_PER_TYPE = 150       # subsample per type (speed); all types keep >= 20 cells
N_HVG = 3000
GRN_UNIT = "all"           # "all" = one GRN from all cells (faster, more cells per fit); "type" = one per RGC type
NULL_N = 150               # random TFs for the null distribution
N_PROP = 3
SEED = 0
SUS, RES_T = ["28_FmidiOFF", "36_Novel"], ["33_M1", "43_AlphaONS"]
FIG6 = SUS + RES_T
EXTRA_TFS = [g for g in os.environ.get("EXTRA_TFS", "").split(",") if g]   # further factors, comma-separated in the environment variable EXTRA_TFS, added to the list above
RED, BLUE, GREY = "#C62828", "#1F5FA8", "#BDBDBD"
rng = np.random.default_rng(SEED)


# ---------------------------------------------------------------- Arial only (Windows fonts are visible from WSL)
def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        for d in (Path("/mnt/c/Windows/Fonts"), _P.FONT_DIR):
            for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
                if (d / fn).exists():
                    font_manager.fontManager.addfont(str(d / fn))
        have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        raise RuntimeError("Arial font not found (looked in /mnt/c/Windows/Fonts). Figures must use Arial.")


matplotlib.rcdefaults()          # CellOracle changes the global plot style when imported; reset it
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


# ---------------------------------------------------------------- survival per type
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
ysurv = np.log2(surv + 0.02)
indep = [t for t in ysurv.index if t not in FIG6]
order = list(ysurv.sort_values().index)
third = len(order) // 3
low_t, high_t = order[:third], order[-third:]

# ---------------------------------------------------------------- candidate TFs
cands = {}
for name, f in [("step4", RES / "04_tf_activity" / "tf_activity_vs_survival.csv"),
                ("step5", RES / "05_rgc_regulons" / "tf_activity_vs_survival.csv"),
                ("step8_injury", RES / "08_injury_induced" / "tf_injury_vs_survival.csv")]:
    if f.exists():
        d = pd.read_csv(f, index_col=0)
        for tf, r in d[d.candidate.astype(bool)].iterrows():
            cands.setdefault(tf, []).append(f"{name}:{'sus' if r.rho_surv_depthadj < 0 else 'res'}")
for tf in EXTRA_TFS:
    cands.setdefault(tf, []).append("extra")
print(f"[1] {len(cands)} candidate TFs from earlier steps")

# ---------------------------------------------------------------- data
a = sc.read_h5ad(PROC / "control_all_types_counts.h5ad")
a = a[a.obs["type"].isin(ysurv.index)].copy()
keep = []
for t, idx in a.obs.groupby("type").indices.items():
    keep += list(rng.choice(idx, size=min(len(idx), CELLS_PER_TYPE), replace=False))
a = a[np.sort(keep)].copy()
a.obs["type"] = a.obs["type"].astype(str).astype("category")
a.obs["all"] = pd.Categorical(["all"] * a.n_obs)
sc.pp.filter_genes(a, min_counts=1)
a.layers["raw_count"] = a.X.copy()
sc.pp.normalize_per_cell(a, key_n_counts="n_counts_all")
hv = sc.pp.filter_genes_dispersion(a.X, flavor="cell_ranger", n_top_genes=N_HVG, log=False)
genes = set(a.var_names[hv.gene_subset]) | {t for t in cands if t in a.var_names}
if FIG6_RANKING.exists():
    genes |= set(pd.read_csv(FIG6_RANKING).gene) & set(a.var_names)
a = a[:, sorted(genes)].copy()
sc.pp.normalize_per_cell(a)
sc.pp.log1p(a)
a.layers["log_norm"] = a.X.copy()
sc.pp.scale(a)
sc.tl.pca(a, svd_solver="arpack", random_state=SEED)
sc.pp.neighbors(a, n_neighbors=15, random_state=SEED)
sc.tl.umap(a, random_state=SEED)
a.X = a.layers["raw_count"].copy()
print(f"[2] {a.n_obs:,} cells ({len(order)} types, <= {CELLS_PER_TYPE} each) x {a.n_vars:,} genes")

# ---------------------------------------------------------------- CellOracle GRN
if BASE_GRN == "promoter":
    base = co.data.load_mouse_promoter_base_GRN()
elif BASE_GRN == "scatac":
    base = co.data.load_mouse_scATAC_atlas_base_GRN()
    print(f"    scATAC atlas base GRN: {base.shape[0]:,} rows, {base.shape[1] - 2:,} TF motifs")
elif BASE_GRN == "retina":
    p = ROOT / "data" / "celloracle_retina_base_GRN.csv.gz"
    if not p.exists():
        raise SystemExit(f"{p} not found. Build it first with 31_build_retina_base_grn.py.")
    base = pd.read_csv(p)
    print(f"    retina base GRN: {base.shape[0]:,} rows, {base.shape[1] - 2:,} TF motifs")
else:
    ct = pd.read_csv(ROOT / "data" / "collectri_mouse.csv")
    genes_in = set(a.var_names)
    ct = ct[ct["source"].isin(genes_in) & ct["target"].isin(genes_in) & (ct["source"] != ct["target"])]
    tf_dict = ct.groupby("target")["source"].apply(lambda x: sorted(set(x))).to_dict()   # {target: [TFs]}
    print(f"    CollecTRI base GRN: {ct.source.nunique()} TFs, {len(ct):,} links among the {a.n_vars:,} genes")
oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata=a, cluster_column_name=GRN_UNIT, embedding_name="X_umap")
if BASE_GRN in ("promoter", "scatac", "retina"):
    oracle.import_TF_data(TF_info_matrix=base)
else:
    oracle.import_TF_data(TFdict=tf_dict)
oracle.perform_PCA()
ev = np.cumsum(oracle.pca.explained_variance_ratio_)
n_comps = int(min(50, max(10, np.where(np.diff(np.diff(ev) > 0.002))[0][0] if np.any(np.diff(np.diff(ev) > 0.002)) else 50)))
k = max(10, int(0.025 * oracle.adata.n_obs))
oracle.knn_imputation(n_pca_dims=n_comps, k=k, balanced=True, b_sight=k * 8, b_maxl=k * 4, n_jobs=4)
links = oracle.get_links(cluster_name_for_GRN_unit=GRN_UNIT, alpha=10, verbose_level=0)
links.filter_links(p=0.001, weight="coef_abs", threshold_number=2000)
links.links_dict[list(links.links_dict)[0]].to_csv(OUT / "grn_links_filtered.csv", index=False)
oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
oracle.fit_GRN_for_simulation(alpha=10, use_cluster_specific_TFdict=True)
grn_tfs, tf_targets = set(), {}
for d in oracle.cluster_specific_TFdict.values():
    for tg, tfl in d.items():
        grn_tfs.update(tfl)
        for t in tfl:
            tf_targets.setdefault(t, set()).add(tg)
grn_size = pd.Series({t: len(v) for t, v in tf_targets.items()})   # regulon size in the fitted RGC GRN
print(f"[3] GRN fitted (base GRN: {BASE_GRN}, unit: {GRN_UNIT}); TFs with targets in the RGC GRN: {len(grn_tfs)}")

# ---------------------------------------------------------------- read-out directions
X = pd.DataFrame(oracle.adata.layers["imputed_count"], index=oracle.adata.obs_names, columns=oracle.adata.var_names)
logX = np.log1p(X)
sd = logX.std(0).replace(0, np.nan)
types = oracle.adata.obs["type"].astype(str).to_numpy()
tmean = logX.groupby(types).mean()
w_surv = pd.Series({g: spearmanr(tmean.loc[indep, g], ysurv.loc[indep])[0] for g in logX.columns}).fillna(0)
w_surv[w_surv.abs() < 0.2] = 0                      # use genes clearly linked to survival
readouts = {"survival_score": w_surv}
if FIG6_RANKING.exists():
    rk = pd.read_csv(FIG6_RANKING).set_index("gene")["combined_primary_score"]
    readouts["nvrep_score"] = (-rk).reindex(logX.columns).fillna(0)    # + = resilience-associated
print(f"[4] read-outs: {', '.join(f'{k}: {(v != 0).sum()} genes' for k, v in readouts.items())}")


def score_delta(delta):
    """delta: cells x genes change in imputed counts -> per-cell change of each score (log scale, z by gene sd)."""
    dlog = np.log1p(np.clip(X.to_numpy() + delta, 0, None)) - np.log1p(X.to_numpy())
    dz = dlog / sd.fillna(np.inf).to_numpy()
    out = {}
    for name, w in readouts.items():
        ww = w.reindex(logX.columns).fillna(0).to_numpy()
        out[name] = dz @ ww / (np.abs(ww).sum() + 1e-12)
    return pd.DataFrame(out, index=logX.index)


# ---------------------------------------------------------------- knockouts
expressed = set(logX.columns[(X > 0).mean(0) >= 0.05])
ko_list = [t for t in cands if t in grn_tfs and t in expressed]
skipped = [t for t in cands if t not in ko_list]
null_pool = sorted((grn_tfs & expressed) - set(cands))
# The knockout effect grows with regulon size, so a uniformly drawn null is dominated by hub TFs
# (Jun, Fos, Egr1) and makes any large regulon look significant. Draw the null stratified by
# regulon size instead, so that every candidate has random TFs of comparable size to compare with.
pool_sz = grn_size.reindex(null_pool).fillna(0)
nbin = 5
bins = pd.qcut(np.log10(pool_sz + 1), nbin, labels=False, duplicates="drop")
per_bin = max(1, NULL_N // (pd.Series(bins).nunique() or 1))
null_tfs = []
for b in sorted(pd.Series(bins).dropna().unique()):
    members = [t for t, bb in zip(null_pool, bins) if bb == b]
    null_tfs += list(rng.choice(members, size=min(per_bin, len(members)), replace=False))
rest = [t for t in null_pool if t not in set(null_tfs)]
if len(null_tfs) < NULL_N and rest:
    null_tfs += list(rng.choice(rest, size=min(NULL_N - len(null_tfs), len(rest)), replace=False))
print(f"[5] knocking out {len(ko_list)} candidates and {len(null_tfs)} random TFs, "
      f"the null stratified into {pd.Series(bins).nunique()} regulon-size bins "
      f"(candidate regulon sizes {int(grn_size.reindex(ko_list).min())} to {int(grn_size.reindex(ko_list).max())}, "
      f"null {int(pool_sz.reindex(null_tfs).min())} to {int(pool_sz.reindex(null_tfs).max())})")
print(f"    skipped, not in RGC GRN or not expressed: {', '.join(skipped) if skipped else 'none'}")
rows, per_type = [], []
for tf in ko_list + null_tfs:
    oracle.simulate_shift(perturb_condition={tf: 0.0}, n_propagation=N_PROP, GRN_unit="cluster")
    d = score_delta(oracle.adata.layers["delta_X"])
    m = d.groupby(types).mean()
    per_type.append(m.assign(TF=tf).reset_index().rename(columns={"index": "type"}))
    row = {"TF": tf, "set": "candidate" if tf in ko_list else "random"}
    for s in readouts:
        row[f"{s}_all"] = d[s].mean()
        row[f"{s}_low_surv_types"] = m.loc[[t for t in low_t if t in m.index], s].mean()
        row[f"{s}_high_surv_types"] = m.loc[[t for t in high_t if t in m.index], s].mean()
        row[f"{s}_fig6_res"] = m.loc[[t for t in RES_T if t in m.index], s].mean()
        row[f"{s}_fig6_sus"] = m.loc[[t for t in SUS if t in m.index], s].mean()
    rows.append(row)
    print(f"    {tf:10s} survival score change {row['survival_score_all']:+.4f}")
ko = pd.DataFrame(rows).set_index("TF")
pd.concat(per_type).to_csv(OUT / "ko_per_type.csv", index=False)

ko["n_targets_grn"] = grn_size.reindex(ko.index).fillna(0).astype(int)
null = ko[ko.set == "random"]
lsz = np.log10(ko["n_targets_grn"] + 1)
for s in readouts:
    v = null[f"{s}_all"].to_numpy()
    mu, sdv = v.mean(), v.std(ddof=1) + 1e-12
    ko[f"{s}_z_vs_random"] = (ko[f"{s}_all"] - mu) / sdv
    ko[f"{s}_p_vs_random"] = [(np.sum(np.abs(v - mu) >= abs(x - mu)) + 1) / (len(v) + 1) for x in ko[f"{s}_all"]]
    # size-adjusted: remove the linear trend with log regulon size fitted on the random TFs only
    xs, ys = np.log10(null["n_targets_grn"].to_numpy() + 1), null[f"{s}_all"].to_numpy()
    if np.ptp(xs) > 0:
        slope, icpt = np.polyfit(xs, ys, 1)
        rho_sz, p_sz = spearmanr(xs, ys)
    else:
        slope, icpt, rho_sz, p_sz = 0.0, ys.mean(), np.nan, np.nan
    resid_null = ys - (slope * xs + icpt)
    rsd = resid_null.std(ddof=1) + 1e-12
    resid = ko[f"{s}_all"].to_numpy() - (slope * lsz.to_numpy() + icpt)
    ko[f"{s}_z_size_adj"] = resid / rsd
    ko[f"{s}_p_size_adj"] = [(np.sum(np.abs(resid_null) >= abs(r)) + 1) / (len(resid_null) + 1) for r in resid]
    # empirical P against random TFs of comparable regulon size only
    pm = []
    for tf in ko.index:
        n = ko.loc[tf, "n_targets_grn"]
        sub = null[(null.n_targets_grn >= n * 0.5) & (null.n_targets_grn <= n * 1.5)]
        if len(sub) < 10:
            sub = null.iloc[(null.n_targets_grn - n).abs().to_numpy().argsort()[:15]]
        dv = sub[f"{s}_all"].to_numpy() - sub[f"{s}_all"].mean()
        pm.append((np.sum(np.abs(dv) >= abs(ko.loc[tf, f"{s}_all"] - sub[f"{s}_all"].mean())) + 1) / (len(dv) + 1))
    ko[f"{s}_p_size_matched"] = pm
    print(f"    {s}: effect vs log regulon size among random TFs, Spearman rho = {rho_sz:+.3f}, P = {p_sz:.3g}")
ko["earlier_evidence"] = [";".join(cands.get(t, [])) for t in ko.index]
ko["expected"] = ["resilience_TF" if "res" in e and "sus" not in e else "susceptibility_TF" if "sus" in e and "res" not in e
                  else ("mixed" if e else "") for e in ko["earlier_evidence"]]
ko["ko_matches_expectation"] = np.where(ko.expected == "resilience_TF", ko.survival_score_all < 0,
                                        np.where(ko.expected == "susceptibility_TF", ko.survival_score_all > 0, np.nan))
ko.sort_values("survival_score_z_vs_random").round(5).to_csv(OUT / "ko_summary.csv")
cand = ko[ko.set == "candidate"].sort_values("survival_score_z_vs_random")
print("\n[6] Candidate knockouts (negative = cells become more like types that die)")
print(cand[["expected", "n_targets_grn", "survival_score_z_vs_random", "survival_score_p_vs_random",
            "survival_score_z_size_adj", "survival_score_p_size_matched"]
           + (["nvrep_score_z_vs_random"] if "nvrep_score" in readouts else []) + ["ko_matches_expectation"]].round(4).to_string())

# ---------------------------------------------------------------- figure: knockout effect vs random TFs
for s, lbl in [("survival_score", "survival-associated genes"), ("nvrep_score", "NV-Rep genes (Fig. 6)")]:
    if s not in readouts:
        continue
    c = ko[ko.set == "candidate"].sort_values(f"{s}_z_vs_random")
    fig, ax = plt.subplots(figsize=(4.4, 0.24 * len(c) + 1.6))
    lo, hi = np.percentile(ko.loc[ko.set == "random", f"{s}_z_vs_random"], [5, 95])
    ax.axvspan(lo, hi, color=GREY, alpha=0.35, lw=0, label="random TFs (5-95%)")
    ax.axvline(0, color="#777777", lw=0.6)
    col = [BLUE if e == "resilience_TF" else RED if e == "susceptibility_TF" else "#777777" for e in c.expected]
    ax.barh(range(len(c)), c[f"{s}_z_vs_random"], color=col, height=0.7)
    ax.set_yticks(range(len(c)), c.index, fontsize=7)
    for t_, e in zip(ax.get_yticklabels(), c.expected):
        t_.set_color(BLUE if e == "resilience_TF" else RED if e == "susceptibility_TF" else "#333333")
    ax.set_xlabel(f"Knockout effect on {lbl}\n(z vs random TF knockouts)\n< 0 vulnerable-like, > 0 resilient-like", fontsize=7.5)
    ax.set_title("Virtual knockout of candidate TFs", fontsize=10, pad=18)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="x", labelsize=7)
    ax.legend(frameon=False, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1)
    save(fig, f"g_virtual_knockout_{s}")

print(f"\nResults in {OUT}")
