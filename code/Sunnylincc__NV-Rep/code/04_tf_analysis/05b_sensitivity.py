"""Step 5b. Pre-specified sensitivity analysis for step 5 (from strict to lenient).

Instead of loosening thresholds until something passes, every combination below is
run and reported. A TF's robustness = the share of settings in which it is a candidate.

Regulon construction (8 settings)
    metacell size      20 or 50 cells      (bigger metacells = less noise, higher power)
    R_MIN              0.10 or 0.05        (min excess co-expression over random genes)
    regulon test       strict  (binomial FDR < 0.05, >= 5 supported targets)
                       lenient (binomial FDR < 0.10, >= 3 supported targets)
Candidate call (4 settings)
    survival FDR       < 0.10 or < 0.20    (39 independent types, Fig. 6 types left out)
    Fig. 6 check       strict  (both susceptible types beyond both resilient types)
                       lenient (only the mean difference has the right sign)
32 settings in total. The strictest one equals step 5.
Tiers: robust = candidate in >= 75% of all 32 settings; setting-dependent = in at
least one; never. (In simulation, a TF with no real co-expression reached 50%
once R_MIN = 0.05 was allowed, so 75% is required for "robust".)

Outputs  results/05b_sensitivity/
    sensitivity_long.csv       TF x setting, all statistics
    sensitivity_summary.csv    one row per TF: robustness, direction, median rho, ...
    robustness_heatmap.(png|pdf)
Usage:
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 05b_sensitivity.py
"""
import _paths as _P  # shared folders, see _paths.py
import itertools
import os
import re
import warnings
from pathlib import Path

os.environ.setdefault("LOKY_MAX_CPU_COUNT", "4")    # silences the harmless 'wmic' message on Windows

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
OUT = ROOT / "results" / "05b_sensitivity"
OUT.mkdir(parents=True, exist_ok=True)

SUS, RES = ["28_FmidiOFF", "36_Novel"], ["33_M1", "43_AlphaONS"]
FIG6 = SUS + RES
MIN_CELLS, TF_PCT, TARGET_PCT, N_BG, SEED = 20, 0.10, 0.01, 200, 0

METACELL_SIZES = [20, 50]
R_MINS = [0.10, 0.05]
REGULON_TESTS = {"strict": (0.05, 5), "lenient": (0.10, 3)}
SURV_FDRS = [0.10, 0.20]
FIG6_RULES = ["strict", "lenient"]
ROBUST = 0.75           # candidate in >= 75% of ALL settings = robust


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


# ---------------------------------------------------------------- shared inputs (computed once)
lab = pd.read_csv(DATA / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = pd.DataFrame({"n_control": cnt["control"], "rel_surv_2w": share["2w"] / share["control"]})
surv = surv[surv.n_control >= MIN_CELLS]
y = np.log2(surv.rel_surv_2w + 0.02)
indep = [t for t in surv.index if t not in FIG6]

a = ad.read_h5ad(DATA / "control_all_types_counts.h5ad")
a = a[a.obs["type"].isin(surv.index)].copy()
a.obs["log_umi"] = np.log10(a.obs["total_counts"])
if not sparse.issparse(a.X):
    a.X = sparse.csr_matrix(a.X)
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
types = a.obs["type"].astype(str).to_numpy()

net = pd.read_csv(NET_CSV)
det = (a.X > 0)
pct_all = pd.Series(col_mean(det), index=a.var_names)
tf_cand = sorted(set(net["source"]) & set(a.var_names))
pct_type = pd.DataFrame({t: col_mean(det[types == t][:, [a.var_names.get_loc(g) for g in tf_cand]])
                         for t in surv.index}, index=tf_cand)
tf_ok = pct_type.index[pct_type.max(1) >= TF_PCT]
tg_ok = pct_all.index[pct_all >= TARGET_PCT]
net1 = net[net["source"].isin(tf_ok) & net["target"].isin(tg_ok) & (net["source"] != net["target"])].copy()

rng = np.random.default_rng(SEED)
bg_pool = pct_all.index[(pct_all >= 0.05) & ~pct_all.index.isin(net["source"])]
bg_genes = list(rng.choice(bg_pool, size=min(N_BG, len(bg_pool)), replace=False))
genes_needed = sorted(set(net1["source"]) | set(net1["target"]) | set(bg_genes))
Xg = a.X[:, [a.var_names.get_loc(g) for g in genes_needed]]

sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat")
pcs = sc.pp.pca(a[:, a.var["highly_variable"]].copy(), n_comps=30, copy=True).obsm["X_pca"]
print(f"[setup] {a.n_obs:,} cells, {len(tf_ok)} expressed TFs, {len(net1):,} candidate links, "
      f"{len(indep)} independent types")


def coexpression(size):
    """Within-type, background-corrected TF-target co-expression for one metacell size."""
    mc = np.empty(a.n_obs, dtype=object)
    for t in surv.index:
        idx = np.where(types == t)[0]
        k = max(1, len(idx) // size)
        lab_k = KMeans(n_clusters=k, n_init=5, random_state=SEED).fit_predict(pcs[idx]) if k > 1 else np.zeros(len(idx), int)
        mc[idx] = [f"{t}|{j}" for j in lab_k]
    ids, inv = np.unique(mc, return_inverse=True)
    G = sparse.csr_matrix((np.ones(a.n_obs), (inv, np.arange(a.n_obs))), shape=(len(ids), a.n_obs))
    G = sparse.diags(1 / np.asarray(G.sum(1)).ravel()) @ G
    M = pd.DataFrame(np.asarray((G @ Xg).todense()), index=ids, columns=genes_needed)
    mt = pd.Series([m.split("|")[0] for m in ids], index=ids)
    keep = (mt.map(mt.value_counts()) >= 3).values
    M, mt = M[keep], mt[keep]
    Mc = M - M.groupby(mt.values).transform("mean")
    Z = (Mc - Mc.mean()) / (Mc.std(ddof=0) + 1e-12)
    tg_all = sorted(net1["target"].unique())
    Zt = Z[tg_all].to_numpy()
    R_bg_raw = Z[bg_genes].to_numpy().T @ Zt / len(Z)
    base = np.median(R_bg_raw, axis=0)
    R_bg = R_bg_raw - base
    base = pd.Series(base, index=tg_all)
    parts = []
    for tf, sub in net1.groupby("source"):
        tg = sub["target"].to_numpy()
        rr = (Z[tg].to_numpy() * Z[[tf]].to_numpy()).mean(0)
        parts.append(pd.DataFrame({"source": tf, "target": tg, "weight": sub["weight"].to_numpy(),
                                   "r_excess": rr - base.loc[tg].to_numpy()}))
    print(f"[metacells {size}] {len(M)} metacells used for within-type co-expression")
    return pd.concat(parts, ignore_index=True), R_bg


def regulons(links, R_bg, r_min, fdr_max, tmin):
    links = links.assign(supported=np.sign(links["weight"]) * links["r_excess"] > r_min)
    p0 = float(np.mean(np.abs(R_bg) > r_min) / 2)
    s = links.groupby("source").agg(n=("target", "size"), k=("supported", "sum"))
    s["p"] = binom.sf(s.k - 1, s.n, p0)
    s["fdr"] = multipletests(s.p, method="fdr_bh")[1]
    kept = s.index[(s.fdr < fdr_max) & (s.k >= tmin)]
    return links[links.supported & links.source.isin(kept)], s, p0


def survival_test(reg, tmin):
    b = ad.AnnData(X=a.X, obs=a.obs[["log_umi"]].copy(), var=pd.DataFrame(index=a.var_names))
    dc.mt.ulm(data=b, net=reg[["source", "target", "weight"]], tmin=tmin)
    act = b.obsm["score_ulm"]
    act = act.loc[:, act.notna().all() & (act.std() > 0)]
    X = np.c_[np.ones(b.n_obs), b.obs["log_umi"].to_numpy()]
    beta = np.linalg.lstsq(X, act.to_numpy(), rcond=None)[0]
    adj = pd.DataFrame(act.to_numpy() - X @ beta + act.to_numpy().mean(0), index=act.index, columns=act.columns)
    tm = adj.groupby(types).mean()
    out = []
    for tf in adj.columns:
        r, p = spearmanr(tm.loc[indep, tf], y.loc[indep])
        m4 = tm.loc[FIG6, tf]
        diff = m4[SUS].mean() - m4[RES].mean()
        strict_sus = m4[SUS].min() > m4[RES].max()
        strict_res = m4[SUS].max() < m4[RES].min()
        out.append((tf, r, p, diff, strict_sus, strict_res))
    o = pd.DataFrame(out, columns=["TF", "rho", "p", "sus_minus_res", "fig6_strict_sus", "fig6_strict_res"]).set_index("TF")
    o["fdr"] = multipletests(o.p, method="fdr_bh")[1] if len(o) else []
    return o


# ---------------------------------------------------------------- run the grid
long = []
for size in METACELL_SIZES:
    links, R_bg = coexpression(size)
    for r_min, (tname, (fdr_max, tmin)) in itertools.product(R_MINS, REGULON_TESTS.items()):
        reg, s, p0 = regulons(links, R_bg, r_min, fdr_max, tmin)
        if reg.empty:
            print(f"  size={size} r_min={r_min} regulon={tname}: no regulons")
            continue
        o = survival_test(reg, tmin)
        o = o.join(s[["n", "k"]].rename(columns={"n": "targets_collectri", "k": "targets_supported"}))
        for sfdr, frule in itertools.product(SURV_FDRS, FIG6_RULES):
            sus = o.rho < 0
            if frule == "strict":
                agree = np.where(sus, o.fig6_strict_sus, o.fig6_strict_res)
            else:
                agree = np.where(sus, o.sus_minus_res > 0, o.sus_minus_res < 0)
            cand = (o.fdr < sfdr) & agree
            tag = f"mc{size}_r{r_min:.2f}_{tname}_fdr{sfdr:.2f}_fig6{frule}"
            long.append(o.assign(setting=tag, metacell=size, r_min=r_min, regulon_test=tname,
                                 surv_fdr=sfdr, fig6_rule=frule, chance_rate=p0, candidate=cand).reset_index())
        print(f"  size={size} r_min={r_min:.2f} regulon={tname:7s}: {reg.source.nunique():3d} regulons, "
              f"FDR<0.10: {(o.fdr < 0.10).sum():2d}, FDR<0.20: {(o.fdr < 0.20).sum():2d}")

long = pd.concat(long, ignore_index=True)
long.round(4).to_csv(OUT / "sensitivity_long.csv", index=False)
n_set = len(METACELL_SIZES) * len(R_MINS) * len(REGULON_TESTS) * len(SURV_FDRS) * len(FIG6_RULES)
# settings that produced no regulon for a TF count as "not a candidate"

g = long.groupby("TF")
summ = pd.DataFrame({
    "n_settings_with_regulon": g.setting.nunique(),
    "n_settings_candidate": g.candidate.sum().astype(int),
    "median_rho": g.rho.median().round(3),
    "min_fdr": g.fdr.min().round(4),
    "median_targets_supported": g.targets_supported.median(),
})
summ["robustness"] = (summ.n_settings_candidate / n_set).round(3)
summ["direction"] = np.where(summ.median_rho < 0, "susceptibility_TF", "resilience_TF")
strictest = f"mc{METACELL_SIZES[0]}_r{R_MINS[0]:.2f}_strict_fdr{SURV_FDRS[0]:.2f}_fig6strict"
summ["candidate_in_strictest"] = summ.index.isin(long.loc[(long.setting == strictest) & long.candidate, "TF"])
summ["tier"] = np.select([summ.robustness >= ROBUST, summ.n_settings_candidate > 0],
                         ["robust", "setting-dependent"], "never")
summ = summ.sort_values(["robustness", "median_rho"], ascending=[False, True])
summ.to_csv(OUT / "sensitivity_summary.csv")

print(f"\n[summary] {n_set} settings. TFs that are a candidate in at least one setting: "
      f"{(summ.n_settings_candidate > 0).sum()}")
show = summ[summ.n_settings_candidate > 0]
print(show[["direction", "robustness", "n_settings_candidate", "median_rho", "min_fdr",
            "median_targets_supported", "candidate_in_strictest", "tier"]].to_string())

# ---------------------------------------------------------------- heatmap: TF x setting
if len(show):
    order = show.index
    settings = sorted(long.setting.unique())
    mat = long.pivot_table(index="TF", columns="setting", values="candidate", aggfunc="max").reindex(order)
    mat = mat.reindex(columns=settings).astype(float)          # NaN = no regulon in that setting
    rho_sign = np.sign(show.median_rho).reindex(order)
    val = mat.mul(rho_sign, axis=0)                             # +1 resilience candidate, -1 susceptibility
    fig, ax = plt.subplots(figsize=(0.2 * len(settings) + 2.4, 0.24 * len(order) + 1.6))
    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#C62828", "#EEEEEE", "#1F5FA8"])
    shown = val.fillna(0).to_numpy()
    ax.imshow(shown, cmap=cmap, vmin=-1, vmax=1, aspect="auto")
    miss = np.isnan(mat.to_numpy())
    yy, xx = np.where(miss)
    ax.scatter(xx, yy, marker="x", s=6, c="#AAAAAA", linewidths=0.5)
    ax.set_yticks(range(len(order)), [f"{t}  ({show.loc[t, 'robustness']:.0%})" for t in order], fontsize=7)
    ax.set_xticks(range(len(settings)), [s.replace("_", " ") for s in settings], rotation=90, fontsize=5)
    ax.set_title(f"Candidate TFs across {n_set} pre-specified settings\n"
                 "red: susceptibility, blue: resilience, x: no RGC regulon", fontsize=8.5)
    save(fig, "robustness_heatmap")

print(f"\nResults in {OUT}")
