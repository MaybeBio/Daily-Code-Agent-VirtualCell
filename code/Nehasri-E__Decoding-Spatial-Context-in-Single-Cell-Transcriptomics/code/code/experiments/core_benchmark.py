"""Core benchmark (report Q1-Q2; --label subclass for the finer labels): one pass over every embedding, all cells,
one slice at a time.

For every representation (native size, and cut to 64 numbers with PCA when it is longer) we compute:

  E1  mean JS at every k with a 95% bootstrap interval; at k = 30 a paired Wilcoxon test against the
      cell-type oracle with the rank-biserial effect size; a Friedman test across the genes-only models.
  E2  other rulers at k = 30: normalised JS (1 - JS / JS of the slice-wide mix), EMD between the two
      type mixes (ground cost = cosine distance between mean expression of the types), SNS = share of
      the real neighbours that are also look-alikes (= kNN precision / recall / F1), Moran's I of the
      first two principal components of the embedding on the tissue (6 nearest cells, row-normalised).
  E3  why the scores tie: share of look-alikes with the cell's own type, look-alikes shared between
      two models, and the within-type test (look-alikes searched only among same-type cells; do they
      LIVE in a similar neighbourhood?).

Controls: "Oracle (type only)" = every look-alike has the cell's own type; "Random" = random cells;
"Positive control" = PCA numbers averaged over the 15 nearest cells on the tissue (sees positions).

Usage:
  python experiments/core_benchmark.py --h5ad data/merfish_Zhuang-ABCA-4.h5ad --label class --out results/paper_core_class \
      --emb scVI=path.npy Nicheformer=path.npy ...      (rows in h5ad order, or path_obs.npy beside it)
"""
import argparse, itertools, sys, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, ot
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from spatialbench.neighbors import spatial_knn, embedding_knn
from spatialbench.metrics import js_divergence, neighbor_props
from spatialbench.embeddings import pca_hvg

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--label", default="class")
ap.add_argument("--emb", nargs="*", default=[], help="name=path.npy")
ap.add_argument("--positional", nargs="*", default=["Novae"], help="names of embeddings that were given positions")
ap.add_argument("--out", required=True)
ap.add_argument("--sections", nargs="*", default=None)
ap.add_argument("--n-boot", type=int, default=1000)
args = ap.parse_args()
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)
KS, K, KMAX = [5, 10, 20, 30, 50, 75, 100], 30, 100
rng = np.random.default_rng(0)

full = ad.read_h5ad(args.h5ad)
if "counts" in full.layers:                                 # Xenium/CosMx files keep log-normalised values in X:
    full.X = full.layers["counts"]                           # PCA-HVG, positive control and EMD cost need RAW counts
Xd = full.X[:2000].data if hasattr(full.X, 'data') else np.asarray(full.X[:2000]).ravel()
assert np.allclose(Xd, np.round(Xd)), 'expression matrix must hold raw counts (fix the input file first)'
names_all = full.obs_names.astype(str)
loaded, have = {}, np.ones(full.n_obs, bool)
for spec in args.emb:
    name, path = spec.split("=", 1)
    M = np.load(path)
    obs_path = Path(path.replace(".npy", "_obs.npy"))
    if obs_path.exists():                                   # reorder rows to the h5ad order
        pos = pd.Series(np.arange(len(M)), index=np.load(obs_path, allow_pickle=True).astype(str))
        where = pos.reindex(names_all).to_numpy()           # NaN = this embedding has no row for the cell
        have &= ~np.isnan(where)
        M = M[np.nan_to_num(where).astype(int)]
    assert len(M) == full.n_obs, (name, M.shape)
    loaded[name] = M.astype(np.float32)
    print("loaded", name, M.shape, flush=True)
print("cells present in every embedding:", int(have.sum()), "of", full.n_obs, flush=True)
full = full[have].copy()                                    # score only cells every embedding has
loaded = {nme: M[have] for nme, M in loaded.items()}
for nme in list(loaded):                                    # protocol: PCA to 64-d, fitted on all cells
    if loaded[nme].shape[1] > 64:
        loaded[nme + " (64-d)"] = PCA(64, random_state=0).fit_transform(loaded[nme]).astype(np.float32)


def boot_ci(x):
    """95% percentile bootstrap interval of the mean over cells."""
    m = np.array([x[rng.integers(0, len(x), len(x))].mean() for _ in range(args.n_boot)])
    return np.quantile(m, 0.025), np.quantile(m, 0.975)


def overlap(a, b):
    """Per row: how many entries of a are also in b (rows hold unique ids)."""
    out = np.empty(len(a))
    for s in range(0, len(a), 4000):
        out[s:s + 4000] = (a[s:s + 4000, :, None] == b[s:s + 4000, None, :]).any(2).sum(1)
    return out


def emd_rows(P, Q, cost):
    """Earth mover's distance between rows of P and Q; identical (P, Q) pairs are solved once."""
    key = np.round(np.hstack([P, Q]) * 3000).astype(np.int32)
    _, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    vals = np.array([ot.emd2(np.ascontiguousarray(P[i], dtype=float), np.ascontiguousarray(Q[i], dtype=float), cost)
                     for i in first])
    return vals[inv.ravel()]


def morans_i(Z, W_idx):
    """Mean Moran's I of the first two principal components; weights = nearest cells on tissue, row-normalised."""
    pcs = PCA(2, random_state=0).fit_transform(Z)
    vals = []
    for j in range(2):
        z = pcs[:, j] - pcs[:, j].mean()
        vals.append(float((z * z[W_idx].mean(1)).sum() / (z * z).sum()))
    return float(np.mean(vals))


sections = args.sections or sorted(full.obs.section.astype(str).unique())
main, sweep, tests, pairs, within = [], [], [], [], []
for sec in sections:
    t0 = time.time()
    keep = (full.obs.section.astype(str) == sec).to_numpy().copy()
    vc = full.obs[args.label][keep].value_counts()
    keep &= full.obs[args.label].isin(vc[vc >= 50].index).to_numpy()   # types with < 50 cells are dropped
    rows = np.flatnonzero(keep)
    a = full[rows].copy()
    cats, lab = np.unique(a.obs[args.label].astype(str), return_inverse=True)
    C, n = len(cats), a.n_obs
    L = np.eye(C)[lab]; xy = np.asarray(a.obsm["spatial"]); q = np.arange(n)

    # ground cost for EMD: cosine distance between the mean (log-normalised) expression of two types
    b = a.copy(); sc.pp.normalize_total(b, target_sum=1e4); sc.pp.log1p(b)
    mu = np.vstack([np.asarray(b.X[lab == c].mean(0)).ravel() for c in range(C)])
    mu /= np.linalg.norm(mu, axis=1, keepdims=True)
    cost = np.clip(1 - mu @ mu.T, 0, None); np.fill_diagonal(cost, 0)

    Zp = pca_hvg(a, n_pcs=50, seed=0)
    Z = {"PCA-HVG": Zp}
    Z.update({nme: M[rows] for nme, M in loaded.items()})
    real = spatial_knn(xy, q, KMAX)
    Z["Positive control"] = Zp[real[:, :15]].mean(1)
    Z["Random"] = rng.standard_normal((n, 50))
    kind = {m: "genes only" for m in Z}
    for m in Z:
        if m.replace(" (64-d)", "") in args.positional or m == "Positive control": kind[m] = "sees positions"
    kind["Random"] = "control"
    W6 = real[:, :6]
    P = {k: neighbor_props(real[:, :k], L) for k in KS}
    js_null = js_divergence(P[K], np.tile(L.mean(0), (n, 1)))        # slice-wide mix as the prediction
    js_or = {k: js_divergence(P[k], L) for k in KS}                    # oracle: all look-alikes of own type
    percell = {"Oracle (type only)": js_or[K]}
    look = {}
    for m, z in Z.items():
        t1 = time.time()
        nb = embedding_knn(z, q, KMAX, "cosine"); look[m] = nb[:, :K]
        for k in KS:
            js = js_divergence(P[k], neighbor_props(nb[:, :k], L)); lo, hi = boot_ci(js)
            sweep.append(dict(section=sec, method=m, kind=kind[m], k=k, n=n, js_mean=js.mean(), js_lo=lo, js_hi=hi,
                              sns=overlap(nb[:, :k], real[:, :k]).mean() / k))
        Qk = neighbor_props(nb[:, :K], L); js = js_divergence(P[K], Qk); percell[m] = js
        emd = emd_rows(P[K], Qk, cost); sns = overlap(nb[:, :K], real[:, :K]) / K
        main.append(dict(section=sec, method=m, kind=kind[m], dim=z.shape[1], n=n, n_types=C,
                         js_mean=js.mean(), js_median=np.median(js), norm_js=1 - js.mean() / js_null.mean(),
                         emd_mean=emd.mean(), sns_mean=sns.mean(), f1_at_k=sns.mean(),
                         morans_i=morans_i(z, W6), same_type_share=(lab[nb[:, :K]] == lab[:, None]).mean(),
                         frac_cells_beating_oracle=(js < js_or[K]).mean()))
        print(f"  {sec} {m}: JS {js.mean():.4f} ({time.time()-t1:.0f}s)", flush=True)
    emd_or = emd_rows(P[K], L, cost)
    main.append(dict(section=sec, method="Oracle (type only)", kind="control", dim=C, n=n, n_types=C,
                     js_mean=js_or[K].mean(), js_median=np.median(js_or[K]), norm_js=1 - js_or[K].mean() / js_null.mean(),
                     emd_mean=emd_or.mean(), same_type_share=1.0))
    for k in KS:
        lo, hi = boot_ci(js_or[k])
        sweep.append(dict(section=sec, method="Oracle (type only)", kind="control", k=k, n=n, js_mean=js_or[k].mean(), js_lo=lo, js_hi=hi))

    # E1 tests at k = 30: each method against the oracle (paired over cells), and all genes-only models together
    for m, js in percell.items():
        if m == "Oracle (type only)": continue
        d = js - js_or[K]; nz = d[d != 0]
        w = stats.wilcoxon(nz)
        r = stats.rankdata(np.abs(nz)); rb = (r[nz > 0].sum() - r[nz < 0].sum()) / r.sum()   # rank-biserial
        lo, hi = boot_ci(d)
        tests.append(dict(section=sec, method=m, test="Wilcoxon vs oracle", mean_diff=d.mean(), diff_lo=lo, diff_hi=hi,
                          p_value=w.pvalue, rank_biserial=rb, cohens_d=d.mean() / d.std()))
    go = [m for m in percell if kind.get(m) == "genes only" and "(64-d)" not in m]
    if len(go) >= 3:
        fr = stats.friedmanchisquare(*[percell[m] for m in go])
        tests.append(dict(section=sec, method=" + ".join(go), test="Friedman across genes-only models",
                          p_value=fr.pvalue, kendalls_w=fr.statistic / (n * (len(go) - 1))))
    np.savez_compressed(OUT / f"percell_js_k30_{sec}.npz", **{m.replace(" ", "_"): v.astype(np.float32) for m, v in percell.items()})

    # E3: look-alikes shared between two models
    base = [m for m in look if "(64-d)" not in m and m != "Random"]
    for m1, m2 in itertools.combinations(base, 2):
        pairs.append(dict(section=sec, pair=f"{m1} & {m2}", shared_lookalikes=overlap(look[m1], look[m2]).mean() / K))
    # E3: within-type test
    res = {m: np.zeros(n) for m in base + ["Random same-type", "Nearest same-type on tissue"]}
    ok = np.zeros(n, bool)
    for c in range(C):
        idx = np.flatnonzero(lab == c)
        if len(idx) <= K + 1: continue
        ok[idx] = True
        def same_type_nn(X):
            nb = NearestNeighbors(n_neighbors=K + 1).fit(X).kneighbors(X, return_distance=False)
            return np.array([r[r != i][:K] for i, r in enumerate(nb)])
        for m in base:
            z = np.asarray(Z[m][idx], dtype=float); z /= np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-12)
            res[m][idx] = js_divergence(P[K][idx], P[K][idx[same_type_nn(z)]].mean(1))
        rnd = rng.integers(0, len(idx) - 1, (len(idx), K)); rnd += rnd >= np.arange(len(idx))[:, None]   # never itself
        res["Random same-type"][idx] = js_divergence(P[K][idx], P[K][idx[rnd]].mean(1))
        res["Nearest same-type on tissue"][idx] = js_divergence(P[K][idx], P[K][idx[same_type_nn(xy[idx])]].mean(1))
    for m, v in res.items():
        lo, hi = boot_ci(v[ok])
        within.append(dict(section=sec, method=m, n=int(ok.sum()), js_within_type=v[ok].mean(), lo=lo, hi=hi))
    print(f"{sec}: {n} cells, {C} types, {time.time()-t0:.0f}s", flush=True)
    for nme, rws in [("main_k30", main), ("k_sweep", sweep), ("tests_k30", tests), ("shared_lookalikes", pairs), ("within_type", within)]:
        pd.DataFrame(rws).to_csv(OUT / f"{nme}.csv", index=False)

M = pd.DataFrame(main)
num = [c for c in M.columns if c not in ("section", "method", "kind")]
avg = M.groupby(["method", "kind"], sort=False).apply(lambda g: pd.Series({c: np.average(g[c], weights=g["n"]) for c in num if c != "n"})).reset_index()
avg.to_csv(OUT / "main_k30_weighted_avg.csv", index=False)
pd.set_option("display.width", 250)
print(avg.round(4).to_string(index=False))
