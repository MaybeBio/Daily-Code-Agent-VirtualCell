"""Two "where is this cell?" tests (report Q2 and Q8), all cells, every embedding.

D. Look-alike distance. For each cell, take its 30 same-type look-alikes in the embedding (cosine) and measure how far
   away they sit on the tissue. Report (i) mean distance / mean distance of 30 random same-type cells (1 = no location
   information, lower = closer), (ii) share of look-alikes inside the neighbourhood circle (r = median distance to the
   30th nearest cell). Floor = random same-type cells; ceiling = the 30 nearest same-type cells on the tissue.
N. Niche prediction. Niches = KMeans(8) on every cell's k=30 neighbourhood type mix (pooled over sections) - the usual
   "spatial domain" idea. Train a logistic-regression reader on the last section, test on the others.
   Baseline = type-only (most common niche of the cell's type in the training section). Metrics: accuracy, macro-F1.

Usage: python experiments/distance_niche_tests.py --h5ad X.h5ad --out DIR --emb name=path.npy ...
"""
import argparse, sys, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from sklearn.neighbors import NearestNeighbors
from sklearn.cluster import KMeans
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import accuracy_score, f1_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from spatialbench.neighbors import spatial_knn
from spatialbench.metrics import neighbor_props
from spatialbench.embeddings import pca_hvg

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--label", default="class")
ap.add_argument("--emb", nargs="*", default=[])
ap.add_argument("--out", required=True)
ap.add_argument("--niches", type=int, default=8)
ap.add_argument("--dim", type=int, default=0, help="if >0: project every embedding to this many PCs (fit on training section) before the niche reader")
ap.add_argument("--skip_d", action="store_true")
args = ap.parse_args()
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)
K, KW = 30, 30
rng = np.random.default_rng(0)

full = ad.read_h5ad(args.h5ad)
if "counts" in full.layers:
    full.X = full.layers["counts"]
names_all = full.obs_names.astype(str)
loaded, have = {}, np.ones(full.n_obs, bool)
for spec in args.emb:                                        # same alignment as core_benchmark.py / neighbour_tests.py
    name, path = spec.split("=", 1)
    M = np.load(path)
    obs_path = Path(path.replace(".npy", "_obs.npy"))
    if obs_path.exists():
        pos = pd.Series(np.arange(len(M)), index=np.load(obs_path, allow_pickle=True).astype(str))
        where = pos.reindex(names_all).to_numpy(); have &= ~np.isnan(where)
        M = M[np.nan_to_num(where).astype(int)]
    loaded[name] = M.astype(np.float32)
full = full[have].copy()
loaded = {k: v[have] for k, v in loaded.items()}
loaded = {"PCA-HVG": pca_hvg(full, n_pcs=50, seed=0).astype(np.float32), **loaded}
genes_only = [m for m in loaded if not m.startswith(("BANKSY", "Novae"))]

secs = sorted(full.obs.section.astype(str).unique())
lab_all = full.obs[args.label].astype(str)
cats = [c for c in sorted(lab_all.unique()) if all((lab_all[full.obs.section.astype(str) == s] == c).sum() >= 50 for s in secs)]
keep = lab_all.isin(cats).to_numpy()
full = full[keep].copy(); loaded = {k: v[keep] for k, v in loaded.items()}
lab = pd.Categorical(full.obs[args.label].astype(str), categories=cats).codes
C = len(cats); L = np.eye(C)[lab]; XY = np.asarray(full.obsm["spatial"], dtype=float)
sec = full.obs.section.astype(str).to_numpy()


def unit(z):
    z = np.asarray(z, dtype=np.float64)
    return z / np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-12)


def same_type_nn(z, lab, kk, cosine=True):
    out = np.full((len(lab), kk), -1)
    for c in np.unique(lab):
        idx = np.flatnonzero(lab == c)
        if len(idx) <= kk + 1: continue
        zz = unit(z[idx]) if cosine else z[idx]
        nb = NearestNeighbors(n_neighbors=kk + 1).fit(zz).kneighbors(zz, return_distance=False)
        nb = np.array([r[r != i][:kk] for i, r in enumerate(nb)])
        out[idx] = idx[nb]
    return out


# ---- per-section: real mixes, neighbours-added embeddings, test D
P = np.zeros((full.n_obs, C)); Z = {m: v.copy() for m, v in loaded.items()}
for m in ["PCA-HVG", "scVI", "Nicheformer"]:
    if m in loaded: Z[m + " + neighbours"] = np.zeros((full.n_obs, 2 * loaded[m].shape[1]), np.float32)
rowsD = []
for s in secs:
    t0 = time.time()
    ix = np.flatnonzero(sec == s); xy = XY[ix]; lb = lab[ix]; n = len(ix)
    real = spatial_knn(xy, np.arange(n), K)
    P[ix] = neighbor_props(real, L[ix])
    for m in ["PCA-HVG", "scVI", "Nicheformer"]:
        if m not in loaded: continue
        z = loaded[m][ix]; zs = z / z.std(); zn = z[real[:, :15]].mean(1); zn = zn / zn.std()
        Z[m + " + neighbours"][ix] = np.hstack([np.sqrt(0.5) * zs, np.sqrt(0.5) * zn])
    if args.skip_d: continue
    r = float(np.median(NearestNeighbors(n_neighbors=K + 1).fit(xy).kneighbors(xy)[0][:, -1]))
    ok = np.bincount(lb, minlength=C)[lb] > KW + 1
    rnd = np.full((n, KW), -1)
    for c in np.unique(lb):
        idx = np.flatnonzero(lb == c)
        if len(idx) <= KW + 1: continue
        rr = rng.integers(0, len(idx) - 1, (len(idx), KW)); rr += rr >= np.arange(len(idx))[:, None]
        rnd[idx] = idx[rr]
    ceil = same_type_nn(xy, lb, KW, cosine=False)

    def dist(look):
        d = np.linalg.norm(xy[look[ok]] - xy[ok][:, None, :], axis=2)
        return d.mean(), (d <= r).mean()
    d_rand, in_rand = dist(rnd)
    methods = [("Random same-type", rnd), ("Nearest same-type on tissue (ceiling)", ceil)]
    methods += [(m, same_type_nn(Z[m][ix], lb, KW)) for m in Z]
    for m, look in methods:
        d, inside = dist(look)
        rowsD.append(dict(section=s, method=m, n=int(ok.sum()), radius=r, mean_dist=d, dist_ratio=d / d_rand,
                          share_inside_circle=inside))
    print(f"D {s}: {n} cells, {time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(rowsD).to_csv(OUT / "lookalike_distance.csv", index=False)

# ---- test N: niche prediction, train on last section, test on the others
km = KMeans(n_clusters=args.niches, n_init=10, random_state=0).fit(P)
niche = km.labels_
pd.DataFrame(km.cluster_centers_, columns=cats).to_csv(OUT / "niche_centres.csv")
tr = sec == secs[-1]; te = ~tr
rowsN = []
maj = np.array([np.bincount(niche[tr & (lab == c)], minlength=args.niches).argmax() for c in range(C)])
pred = maj[lab[te]]
rowsN.append(dict(method="Type-only (most common niche of the type)", acc=accuracy_score(niche[te], pred),
                  macro_f1=f1_score(niche[te], pred, average="macro")))
pred = np.full(te.sum(), np.bincount(niche[tr]).argmax())
rowsN.append(dict(method="Global majority (no info)", acc=accuracy_score(niche[te], pred),
                  macro_f1=f1_score(niche[te], pred, average="macro")))
from sklearn.decomposition import PCA as _PCA
SUF = f"_dim{args.dim}" if args.dim else ""
preds = {}
for m, z in Z.items():
    t0 = time.time()
    if args.dim and z.shape[1] > args.dim:
        pc = _PCA(n_components=args.dim, random_state=0).fit(z[tr]); z = pc.transform(z)
    sc = StandardScaler().fit(z[tr])
    clf = LogisticRegression(max_iter=300, C=1.0).fit(sc.transform(z[tr]), niche[tr])
    pred = clf.predict(sc.transform(z[te])); preds[m] = pred
    rowsN.append(dict(method=m, acc=accuracy_score(niche[te], pred), macro_f1=f1_score(niche[te], pred, average="macro")))
    print(f"N {m}: acc {rowsN[-1]['acc']:.3f} f1 {rowsN[-1]['macro_f1']:.3f} ({time.time()-t0:.0f}s)", flush=True)
    pd.DataFrame(rowsN).to_csv(OUT / f"niche_prediction{SUF}.csv", index=False)
if "scVI" in preds:                                          # paired bootstrap of accuracy difference vs scVI
    y = niche[te]; ref = (preds["scVI"] == y).astype(float); bs = rng.integers(0, len(y), (1000, len(y)))
    rows = []
    for m, pr in preds.items():
        d = (pr == y).astype(float) - ref; b = d[bs].mean(1)
        rows.append(dict(method=m, acc_minus_scVI=d.mean(), lo=np.quantile(b, .025), hi=np.quantile(b, .975)))
    pd.DataFrame(rows).to_csv(OUT / f"niche_vs_scVI{SUF}.csv", index=False)
print("done")
