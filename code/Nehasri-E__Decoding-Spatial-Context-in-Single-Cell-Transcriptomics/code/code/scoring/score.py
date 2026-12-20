"""
score.py — Spatial Neighbourhood Recovery Benchmark
CS690A Project 1, IIT Kanpur, 2026

For every index cell we compare two neighbour sets inside the same tissue section:
  real      = its k nearest cells by (x, y) position             (ground truth)
  predicted = its k nearest cells by cosine distance in the embedding
and score how alike the two sets are. The same scores are computed for three controls,
so every number can be read against a reference point:
  Oracle (type only)  embedding = one-hot cell type (+ tiny noise): knows the type, nothing else
  Random              k random cells of the section: the floor
  Positive control    PCA of expression averaged over the 15 nearest cells on the tissue:
                      shows the test can be passed when position information is present

Usage
-----
python score.py \
    --h5ad      /path/to/dataset.h5ad \
    --emb       /path/to/ModelName_DatasetName.npy \
    --obs       /path/to/ModelName_DatasetName_obs.npy \
    --query     /path/to/query_ids.json        (or --all_cells) \
    --model     scGPT \
    --dataset   Xenium-BreastCancer \
    --section_col section --celltype_col class \
    --out_dir   ./results/xenium/scGPT

Then, after several models were scored on the same cells:
python compare_models.py --runs results/xenium/* --out results/xenium/_comparison

Outputs (out_dir/)
------------------
summary_by_k.csv          every metric at every k, per section and section-weighted average,
                          for the model, its 64-d version (--pca64) and the three controls; mean + 95% CI
paired_vs_oracle.csv      model minus "Oracle (type only)" per cell: mean difference + CI, Wilcoxon
                          signed-rank p, rank-biserial r, Cohen's d   (same against Random)
summary_k30_by_label.csv  per cell type at the headline k
morans_i.csv              M5 per section and method
per_cell_scores.csv.gz    per-cell scores at the headline k (input for compare_models.py)
fig_k_sweep.png, fig_by_label_k30.png, fig_per_cell_distributions_k30.png, run_log.txt

Metric suite (direction)
------------------------
JS     Jensen-Shannon divergence of the two cell-type mixes, base 2     (lower better; course metric)
KL     KL(real || predicted), epsilon-smoothed, base 2                  (lower better; course metric)
M1     Normalised JS = 1 - mean(JS_model) / mean(JS_null), JS_null = JS(real mix, section-wide mix)
                                                                         (higher better; 0 = no better than null)
M2     EMD between the two mixes; ground cost = cosine distance of cell-type mean expression (lower better)
M3/M6  SNS = |real ∩ predicted| / k. With two sets of size k, precision = recall = F1 = SNS,
       so M3 and M6 are the same number and are reported once as "sns_f1"            (higher better)
M4     COVET distance (ENVI, Haviv et al. 2024): COVET = covariance of the neighbours' expression
       around the dataset-wide mean, on 64 HVGs; distance = Frobenius norm between matrix square
       roots of the real and predicted COVETs                                          (lower better)
M5     Moran's I of the first 2 PCs of the embedding on a 10-nearest-cell spatial graph (higher better)
"""

import argparse, json, logging, os, sys, time, warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.stats as stats
import anndata as ad
import scanpy as sc
import ot                          # POT — pip install POT
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

CONTROLS = ["Oracle (type only)", "Random", "Positive control"]
METRICS = ["js", "kl", "emd", "sns_f1", "covet"]                      # per-cell metrics
LOWER_BETTER = {"js", "kl", "emd", "covet"}
LABELS = {"js": "JS", "kl": "KL", "norm_js": "Normalised JS (M1)", "emd": "EMD (M2)",
          "sns_f1": "SNS = kNN-F1 (M3/M6)", "covet": "COVET distance (M4)"}
EPS_KL = 1e-6


# ─────────────────────────────────────────────────────────────────
# CLI and logging
# ─────────────────────────────────────────────────────────────────
def get_args():
    p = argparse.ArgumentParser(description="Spatial neighbourhood recovery scorer")
    p.add_argument("--h5ad", required=True, help=".h5ad with raw counts in X, positions in obsm['spatial']")
    p.add_argument("--emb", required=True, help="Embedding .npy (N x D)")
    p.add_argument("--obs", required=True, help="obs_names .npy (N,) in the same row order as --emb")
    p.add_argument("--query", default=None, help="query_ids.json (list, or dict with 'obs_names')")
    p.add_argument("--all_cells", action="store_true", help="score every cell instead of --query")
    p.add_argument("--model", required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--section_col", default="section")
    p.add_argument("--celltype_col", default="class")
    p.add_argument("--out_dir", default="./results")
    p.add_argument("--k_values", default="5,10,20,30,50,75,100")
    p.add_argument("--headline_k", default=30, type=int)
    p.add_argument("--min_cells", default=50, type=int,
                   help="cell types with fewer cells in a section are removed from that section")
    p.add_argument("--n_hvg_covet", default=64, type=int, help="HVGs for COVET (ENVI default 64)")
    p.add_argument("--n_bootstrap", default=1000, type=int)
    p.add_argument("--seed", default=0, type=int)
    p.add_argument("--pca64", action="store_true", help="also score the embedding reduced to 64-d by PCA")
    p.add_argument("--no_covet", action="store_true", help="skip M4 (the slowest metric)")
    a = p.parse_args()
    if not a.all_cells and not a.query:
        p.error("give --query or --all_cells")
    return a


def setup_logging(out_dir):
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s",
                        handlers=[logging.FileHandler(os.path.join(out_dir, "run_log.txt"), mode="w"),
                                  logging.StreamHandler(sys.stdout)])
    return logging.getLogger()


# ─────────────────────────────────────────────────────────────────
# Dataset-level structures (built once)
# ─────────────────────────────────────────────────────────────────
def log_normalise(X):
    """Library-size normalise to 1e4 and log1p; keeps sparse input sparse."""
    X = sp.csr_matrix(X, dtype=np.float32) if sp.issparse(X) else sp.csr_matrix(np.asarray(X, dtype=np.float32))
    tot = np.asarray(X.sum(1)).ravel(); tot[tot == 0] = 1
    X = sp.diags(1e4 / tot) @ X
    X.data = np.log1p(X.data)
    return X


def build_cost_matrix(Xlog, types):
    """EMD ground cost: cosine distance between mean log-expression of every pair of cell types."""
    names = np.array(sorted(set(types)))
    means = np.vstack([np.asarray(Xlog[types == t].mean(0)).ravel() for t in names])
    means /= np.maximum(np.linalg.norm(means, axis=1, keepdims=True), 1e-12)
    cost = np.clip(1 - means @ means.T, 0, None)
    np.fill_diagonal(cost, 0)
    return cost, {t: i for i, t in enumerate(names)}


def select_hvgs(adata, n_hvg):
    """Top n_hvg highly variable genes (Seurat flavour) on log-normalised data."""
    tmp = adata.copy()
    sc.pp.normalize_total(tmp, target_sum=1e4); sc.pp.log1p(tmp)
    sc.pp.highly_variable_genes(tmp, n_top_genes=min(n_hvg, tmp.n_vars - 1), flavor="seurat")
    return tmp.var["highly_variable"].to_numpy()


# ─────────────────────────────────────────────────────────────────
# Neighbours
# ─────────────────────────────────────────────────────────────────
def knn_excluding_self(X, k, cosine=False):
    """k nearest rows of X for every row, the row itself removed BY INDEX (not by assuming it
    comes first: duplicate points or identical embeddings can put another row at distance 0)."""
    X = np.asarray(X, dtype=np.float32)
    if cosine:
        X = X / np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-12)
    nb = NearestNeighbors(n_neighbors=k + 1, algorithm="brute" if X.shape[1] > 10 else "auto",
                          n_jobs=-1).fit(X).kneighbors(X, return_distance=False)
    is_self = nb == np.arange(len(X))[:, None]
    has_self = is_self.any(1)
    out = np.empty((len(X), k), dtype=np.int64)
    out[has_self] = nb[has_self][~is_self[has_self]].reshape(-1, k)
    out[~has_self] = nb[~has_self, :k]          # self pushed out by ties: keep the first k
    return out


def random_neighbours(n, k, rng):
    """k random other cells per cell (drawn with replacement; a repeat is rare and harmless for a floor)."""
    r = rng.integers(0, n - 1, size=(n, k))
    return r + (r >= np.arange(n)[:, None])


# ─────────────────────────────────────────────────────────────────
# Metrics (vectorised over cells)
# ─────────────────────────────────────────────────────────────────
def mix(nb, lab, C):
    """(n, k) neighbour ids -> (n, C) cell-type proportions."""
    out = np.zeros((nb.shape[0], C))
    np.add.at(out, (np.repeat(np.arange(nb.shape[0]), nb.shape[1]), lab[nb].ravel()), 1)
    return out / nb.shape[1]


def _xlog2(x, y):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(x > 0, x * np.log2(x / y), 0.0)


def js_div(P, Q):
    M = 0.5 * (P + Q)
    return 0.5 * _xlog2(P, M).sum(1) + 0.5 * _xlog2(Q, M).sum(1)


def kl_div(P, Q):
    C = P.shape[1]
    Ps, Qs = (P + EPS_KL) / (1 + C * EPS_KL), (Q + EPS_KL) / (1 + C * EPS_KL)
    return (Ps * np.log2(Ps / Qs)).sum(1)


def emd_rows(P, Q, cost):
    """EMD per row. Mixes are multiples of 1/k, so many (P, Q) pairs repeat: each is solved once."""
    key = np.round(np.hstack([P, Q]) * 1e4).astype(np.int64)
    _, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    vals = np.array([ot.emd2(P[i].astype(np.float64), Q[i].astype(np.float64), cost) for i in first])
    return vals[np.asarray(inv).ravel()]


def overlap(a, b):
    out = np.empty(len(a))
    for s in range(0, len(a), 2000):
        out[s:s + 2000] = (a[s:s + 2000, :, None] == b[s:s + 2000, None, :]).any(2).sum(1)
    return out


def covet_sqrt(nb, Xc, batch=2000):
    """Matrix square root of each cell's COVET.
    Xc = HVG log-expression minus the dataset-wide mean (ENVI's 'shifted' covariance).
    COVET_i = (1/k) sum_j Xc_j Xc_j^T over neighbours j; it is PSD, so sqrt via eigh is exact."""
    g = Xc.shape[1]
    out = np.empty((len(nb), g, g), dtype=np.float32)
    for s in range(0, len(nb), batch):
        D = Xc[nb[s:s + batch]]                                   # (b, k, g)
        Cv = np.einsum("bkg,bkh->bgh", D, D) / nb.shape[1]
        w, V = np.linalg.eigh(Cv)
        out[s:s + batch] = (V * np.sqrt(np.clip(w, 0, None))[:, None, :]) @ V.transpose(0, 2, 1)
    return out


def covet_dist(Sa, Sb):
    return np.sqrt(((Sa - Sb) ** 2).sum((1, 2)))


def morans_i(Z, W_idx):
    """Mean Moran's I of the first 2 PCs of Z; weights = W_idx neighbours, row-standardised (S0 = n)."""
    pcs = PCA(min(2, Z.shape[1]), random_state=0).fit_transform(np.asarray(Z, dtype=np.float64))
    vals = []
    for j in range(pcs.shape[1]):
        z = pcs[:, j] - pcs[:, j].mean()
        vals.append(float((z * z[W_idx].mean(1)).sum() / (z * z).sum()))
    return vals


# ─────────────────────────────────────────────────────────────────
# Statistics
# ─────────────────────────────────────────────────────────────────
def boot_mean_ci(x, n_boot, seed, w=None):
    """Mean and 95% percentile-bootstrap interval over cells (chunked to keep memory small)."""
    x = np.asarray(x, dtype=np.float64); x = x[~np.isnan(x)]
    if len(x) == 0:
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed); means = []
    for s in range(0, n_boot, 50):
        b = min(50, n_boot - s)
        idx = rng.integers(0, len(x), size=(b, len(x)))
        means.append(x[idx].mean(1))
    means = np.concatenate(means)
    return float(x.mean()), float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def boot_ratio_ci(num, den, n_boot, seed):
    """1 - mean(num)/mean(den) with a paired bootstrap interval (M1 normalised JS)."""
    num, den = np.asarray(num, float), np.asarray(den, float)
    rng = np.random.default_rng(seed); r = []
    for s in range(0, n_boot, 50):
        b = min(50, n_boot - s)
        idx = rng.integers(0, len(num), size=(b, len(num)))
        r.append(1 - num[idx].mean(1) / den[idx].mean(1))
    r = np.concatenate(r)
    return float(1 - num.mean() / den.mean()), float(np.quantile(r, 0.025)), float(np.quantile(r, 0.975))


def paired_test(a, b, n_boot, seed):
    """a - b per cell: mean difference + CI, Wilcoxon signed-rank p, rank-biserial r, Cohen's d."""
    d = np.asarray(a, float) - np.asarray(b, float); d = d[~np.isnan(d)]
    m, lo, hi = boot_mean_ci(d, n_boot, seed)
    nz = d[d != 0]
    if len(nz) < 10:
        return dict(mean_diff=m, diff_ci_lo=lo, diff_ci_hi=hi, p_value=np.nan, rank_biserial=np.nan, cohens_d=np.nan)
    p = stats.wilcoxon(nz).pvalue
    r = stats.rankdata(np.abs(nz))
    rb = (r[nz > 0].sum() - r[nz < 0].sum()) / r.sum()        # +1: a always larger, -1: always smaller
    sd = d.std(ddof=1)
    return dict(mean_diff=m, diff_ci_lo=lo, diff_ci_hi=hi, p_value=p, rank_biserial=rb,
                cohens_d=m / sd if sd > 0 else np.nan)


# ─────────────────────────────────────────────────────────────────
# One section
# ─────────────────────────────────────────────────────────────────
def score_section(sec, a, emb_by_method, qmask, args, k_values, cost_all, type_idx, hvg, gmean, log):
    t0 = time.time()
    rng = np.random.default_rng(args.seed)
    types = a.obs[args.celltype_col].astype(str).to_numpy()
    vc = pd.Series(types).value_counts()
    keep = np.isin(types, vc[vc >= args.min_cells].index)       # small types leave the section entirely,
    a, types, qmask = a[keep].copy(), types[keep], qmask[keep]  # so every neighbour list has exactly k cells
    emb_by_method = {m: Z[keep] for m, Z in emb_by_method.items()}
    names, lab = np.unique(types, return_inverse=True); C = len(names); n = a.n_obs
    q = np.flatnonzero(qmask)
    log.info(f"  {sec}: {n} cells, {C} cell types kept (>= {args.min_cells} cells), {len(q)} index cells")
    cost = cost_all[np.ix_([type_idx[t] for t in names], [type_idx[t] for t in names])]
    xy = np.asarray(a.obsm["spatial"], dtype=np.float64)
    kmax = max(k_values)

    real = knn_excluding_self(xy, kmax)
    Xlog = log_normalise(a.X)
    # controls
    one_hot = np.eye(C)[lab]
    Zpos = PCA(30, random_state=args.seed).fit_transform(
        sc.pp.scale(Xlog.toarray(), max_value=10))                # expression PCA of this section
    pos15 = knn_excluding_self(xy, 15)
    emb = dict(emb_by_method)
    emb["Oracle (type only)"] = one_hot + 1e-3 * rng.standard_normal(one_hot.shape)   # noise breaks ties at random
    emb["Positive control"] = (Zpos + Zpos[pos15].sum(1)) / 16       # itself + 15 nearest cells on tissue
    nbrs = {m: knn_excluding_self(Z, kmax, cosine=True) for m, Z in emb.items()}
    nbrs["Random"] = random_neighbours(n, kmax, rng)
    W10 = real[:, :10]

    Xc = None
    if not args.no_covet:
        Xc = (Xlog[:, hvg].toarray() - gmean).astype(np.float32)

    global_mix = one_hot.mean(0)
    rows, percell, lab_rows = [], [], []
    for k in k_values:
        P = mix(real[q, :k], lab, C)
        js_null = js_div(P, np.tile(global_mix, (len(q), 1)))
        S_real = covet_sqrt(real[q, :k], Xc) if Xc is not None else None
        for m, nb in nbrs.items():
            Qm = mix(nb[q, :k], lab, C)
            v = {"js": js_div(P, Qm), "kl": kl_div(P, Qm), "emd": emd_rows(P, Qm, cost),
                 "sns_f1": overlap(nb[q, :k], real[q, :k]) / k,
                 "covet": covet_dist(S_real, covet_sqrt(nb[q, :k], Xc)) if Xc is not None else np.full(len(q), np.nan)}
            row = dict(section=sec, method=m, k=k, n_index_cells=len(q), n_types=C)
            for met, x in v.items():
                row[f"{met}_mean"], row[f"{met}_ci_lo"], row[f"{met}_ci_hi"] = boot_mean_ci(x, args.n_bootstrap, args.seed)
            row["norm_js_mean"], row["norm_js_ci_lo"], row["norm_js_ci_hi"] = boot_ratio_ci(v["js"], js_null, args.n_bootstrap, args.seed)
            rows.append(row)
            if k == args.headline_k:
                df = pd.DataFrame(v); df.insert(0, "js_null", js_null)
                df.insert(0, "celltype", names[lab[q]]); df.insert(0, "cell_id", a.obs_names[q].astype(str))
                df.insert(0, "method", m); df.insert(0, "section", sec)
                percell.append(df)
        log.info(f"    k={k} done ({time.time()-t0:.0f}s)")

    moran = [dict(section=sec, method=m, morans_i_pc1=v[0], morans_i_pc2=v[-1], morans_i_mean=float(np.mean(v)))
             for m, v in ((m, morans_i(Z, W10)) for m, Z in emb.items())]
    log.info(f"  {sec} done in {time.time()-t0:.0f}s")
    return rows, pd.concat(percell, ignore_index=True), moran


# ─────────────────────────────────────────────────────────────────
# Figures
# ─────────────────────────────────────────────────────────────────
def plot_k_sweep(avg, model, out):
    mets = ["js", "norm_js", "emd", "sns_f1", "covet"]
    mets = [m for m in mets if avg[f"{m}_mean"].notna().any()]
    fig, axes = plt.subplots(1, len(mets), figsize=(4.2 * len(mets), 3.8))
    for ax, met in zip(np.atleast_1d(axes), mets):
        for m, g in avg.groupby("method", sort=False):
            g = g.sort_values("k")
            style = dict(lw=2.2) if m not in CONTROLS else dict(lw=1.2, ls="--")
            ax.plot(g["k"], g[f"{met}_mean"], marker="o", ms=3, label=m, **style)
            ax.fill_between(g["k"], g[f"{met}_ci_lo"], g[f"{met}_ci_hi"], alpha=0.15)
        ax.set_xlabel("k (neighbours)"); ax.set_ylabel(LABELS[met]); ax.set_title(LABELS[met], fontsize=10)
        ax.text(0.98, 0.02, "lower is better" if met in LOWER_BETTER else "higher is better",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=8, color="grey")
    np.atleast_1d(axes)[0].legend(fontsize=7)
    fig.suptitle(f"{model}: section-weighted average with 95% CI", fontsize=11)
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def plot_by_label(lab_df, model, k, out):
    d = lab_df[lab_df.method.isin([model, "Oracle (type only)"])].pivot(index="celltype", columns="method", values="js_mean")
    d = d.sort_values(model)
    fig, ax = plt.subplots(figsize=(7, max(3, 0.3 * len(d) + 1)))
    y = np.arange(len(d))
    ax.barh(y - 0.2, d[model], 0.4, label=model)
    ax.barh(y + 0.2, d["Oracle (type only)"], 0.4, label="Oracle (type only)", alpha=0.6)
    ax.set_yticks(y); ax.set_yticklabels(d.index, fontsize=7)
    ax.set_xlabel(f"JS at k={k} (lower is better)"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


def plot_distributions(pc, model, k, out):
    mets = [m for m in ["js", "emd", "sns_f1", "covet"] if pc[m].notna().any()]
    fig, axes = plt.subplots(1, len(mets), figsize=(3.6 * len(mets), 3.8))
    order = [m for m in pc.method.unique() if m not in CONTROLS] + CONTROLS
    for ax, met in zip(np.atleast_1d(axes), mets):
        data = [pc.loc[pc.method == m, met].dropna().to_numpy() for m in order]
        ax.boxplot(data, showfliers=False)
        ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels(order, rotation=45, ha="right", fontsize=7)
        ax.set_ylabel(LABELS[met]); ax.set_title(LABELS[met], fontsize=10)
    fig.suptitle(f"{model}: per-cell scores at k={k}", fontsize=11)
    fig.tight_layout(); fig.savefig(out, dpi=150); plt.close(fig)


# ─────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────
def weighted_avg(df, keys):
    """Average over sections weighted by number of index cells (CI bounds averaged the same way)."""
    num = [c for c in df.columns if c.endswith(("_mean", "_ci_lo", "_ci_hi"))]
    out = df.groupby(keys, sort=False).apply(
        lambda g: pd.Series({c: np.average(g[c], weights=g["n_index_cells"]) for c in num} |
                            {"n_index_cells": g["n_index_cells"].sum()}), include_groups=False).reset_index()
    out.insert(0, "section", "ALL (weighted)")
    return out


def main():
    args = get_args()
    k_values = sorted(int(x) for x in args.k_values.split(","))
    if args.headline_k not in k_values:
        k_values = sorted(k_values + [args.headline_k])
    out = Path(args.out_dir); log = setup_logging(out)
    log.info(f"model={args.model} dataset={args.dataset} k={k_values} headline={args.headline_k} seed={args.seed}")

    adata = ad.read_h5ad(args.h5ad)
    adata.obs_names = adata.obs_names.astype(str)
    emb_full = np.load(args.emb).astype(np.float32)
    obs_full = np.load(args.obs, allow_pickle=True).astype(str)
    assert len(emb_full) == len(obs_full), "embedding and obs file have different lengths"
    pos = pd.Series(np.arange(len(obs_full)), index=obs_full)
    have = adata.obs_names.isin(pos.index)
    if (~have).sum():
        log.info(f"  {int((~have).sum())} cells have no embedding row and are left out")
    adata = adata[have].copy()
    Z = emb_full[pos[adata.obs_names].to_numpy()]
    log.info(f"  cells: {adata.n_obs}, embedding dim: {Z.shape[1]}")

    emb_by_method = {args.model: Z}
    if args.pca64 and Z.shape[1] > 64:
        emb_by_method[f"{args.model} (64-d)"] = PCA(64, random_state=args.seed).fit_transform(Z).astype(np.float32)

    if args.all_cells:
        query = set(adata.obs_names)
    else:
        q = json.load(open(args.query)); q = q["obs_names"] if isinstance(q, dict) else q
        query = set(map(str, q))
    qmask_all = adata.obs_names.isin(query)
    log.info(f"  index cells: {int(qmask_all.sum())}")

    Xlog_all = log_normalise(adata.X)
    types_all = adata.obs[args.celltype_col].astype(str).to_numpy()
    cost_all, type_idx = build_cost_matrix(Xlog_all, types_all)
    hvg = select_hvgs(adata, args.n_hvg_covet)
    gmean = np.asarray(Xlog_all[:, hvg].mean(0)).ravel().astype(np.float32)
    log.info(f"  EMD cost over {len(type_idx)} cell types; COVET on {int(hvg.sum())} HVGs")
    del Xlog_all

    rows, percell, moran = [], [], []
    sec_all = adata.obs[args.section_col].astype(str).to_numpy()
    for sec in sorted(set(sec_all)):
        m = sec_all == sec
        r, pc, mo = score_section(sec, adata[m].copy(), {k: v[m] for k, v in emb_by_method.items()},
                                  qmask_all[m], args, k_values, cost_all, type_idx, hvg, gmean, log)
        rows += r; percell.append(pc); moran += mo

    S = pd.DataFrame(rows)
    A = weighted_avg(S, ["method", "k"])
    summary = pd.concat([S, A], ignore_index=True)
    summary.insert(0, "dataset", args.dataset); summary.insert(0, "model", args.model)
    summary.to_csv(out / "summary_by_k.csv", index=False)

    PC = pd.concat(percell, ignore_index=True)
    PC.insert(0, "dataset", args.dataset); PC.insert(0, "model", args.model); PC.insert(2, "k", args.headline_k)
    PC.to_csv(out / "per_cell_scores.csv.gz", index=False, float_format="%.5g")

    # paired tests at the headline k: each embedding against the type-only oracle and against random
    tests = []
    for sec in list(PC.section.unique()) + ["ALL"]:
        sub = PC if sec == "ALL" else PC[PC.section == sec]
        wide = {m: g.set_index(["section", "cell_id"]) for m, g in sub.groupby("method")}
        for m in emb_by_method:
            for ref in ["Oracle (type only)", "Random"]:
                for met in METRICS:
                    a_, b_ = wide[m][met], wide[ref][met].reindex(wide[m].index)
                    if a_.isna().all():
                        continue
                    tests.append(dict(section=sec, method=m, reference=ref, metric=met, k=args.headline_k,
                                      better_direction="lower" if met in LOWER_BETTER else "higher",
                                      **paired_test(a_.to_numpy(), b_.to_numpy(), args.n_bootstrap, args.seed)))
    pd.DataFrame(tests).to_csv(out / "paired_vs_oracle.csv", index=False)

    # per cell type at the headline k (from the per-cell table, no second pass)
    g = PC.groupby(["method", "celltype"])
    lab = g[METRICS].mean().add_suffix("_mean").reset_index()
    lab["norm_js_mean"] = (1 - g["js"].mean() / g["js_null"].mean()).to_numpy()
    lab["n"] = g.size().to_numpy()
    lab.to_csv(out / "summary_k30_by_label.csv", index=False)

    MO = pd.DataFrame(moran)
    MO = pd.concat([MO, MO.groupby("method", sort=False)[["morans_i_pc1", "morans_i_pc2", "morans_i_mean"]].mean()
                    .reset_index().assign(section="ALL (mean)")], ignore_index=True)
    MO.to_csv(out / "morans_i.csv", index=False)

    plot_k_sweep(A, args.model, out / "fig_k_sweep.png")
    plot_by_label(lab, args.model, args.headline_k, out / f"fig_by_label_k{args.headline_k}.png")
    plot_distributions(PC, args.model, args.headline_k, out / f"fig_per_cell_distributions_k{args.headline_k}.png")

    h = A[A.k == args.headline_k].set_index("method")
    log.info(f"\nHEADLINE (k={args.headline_k}, all sections, weighted)  {args.model} / {args.dataset}")
    cols = ["js_mean", "kl_mean", "norm_js_mean", "emd_mean", "sns_f1_mean", "covet_mean"]
    log.info("\n" + h[cols].round(4).to_string())
    log.info("\n" + MO[MO.section == "ALL (mean)"].set_index("method")[["morans_i_mean"]].round(4).to_string())
    log.info("Done.")


if __name__ == "__main__":
    main()
