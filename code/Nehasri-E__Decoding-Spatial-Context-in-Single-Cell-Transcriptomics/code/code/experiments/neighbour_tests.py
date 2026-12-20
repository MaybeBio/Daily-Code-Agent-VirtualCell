"""Three robustness tests (report Q6 and Q8), all cells.

A. "Give the embedding its neighbours": for every embedding Z, build Z+nbr = [Z_s, mean of Z over the 15
   nearest tissue cells] (both blocks scaled to unit spread, like BANKSY with lambda = 0.5).
   If Nicheformer+nbr ~ PCA+nbr ~ scVI+nbr, the missing ingredient is the neighbours (the input),
   not the model. Scores: plain JS, same-type share, real-neighbour share (k=30), within-type JS (k=30).
B. Radius neighbourhoods: the real neighbourhood = all cells within radius r of the cell (r = median distance
   to the 30th neighbour in that section) instead of exactly 30 cells. Within-type JS with this answer key.
C. Two-section test on every dataset: query = first section (positions hidden), reference = second section.
   Each query cell borrows the mean k=30 neighbourhood mix of its 10 most similar reference cells (cosine).
   Truth = its own (hidden) k=30 mix. Also type-average oracle and global average. PCA is fitted on all cells.

Usage: python experiments/neighbour_tests.py --h5ad X.h5ad --out DIR --emb name=path.npy ...
"""
import argparse, sys, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from spatialbench.neighbors import spatial_knn, embedding_knn
from spatialbench.metrics import js_divergence, neighbor_props
from spatialbench.embeddings import pca_hvg

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--label", default="class")
ap.add_argument("--emb", nargs="*", default=[])
ap.add_argument("--out", required=True)
args = ap.parse_args()
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)
K, KW, NREF = 30, 30, 10
rng = np.random.default_rng(0)

full = ad.read_h5ad(args.h5ad)
if "counts" in full.layers:
    full.X = full.layers["counts"]
names_all = full.obs_names.astype(str)
loaded, have = {}, np.ones(full.n_obs, bool)
for spec in args.emb:                                        # same alignment as core_benchmark.py / within_type_tests.py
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
loaded = {"PCA-HVG": pca_hvg(full, n_pcs=50, seed=0).astype(np.float32), **loaded}   # PCA fitted on ALL cells (needed for C)
genes_only = [m for m in loaded if not m.startswith(("BANKSY", "Novae"))]


def unit(z):
    z = np.asarray(z, dtype=np.float64)
    return z / np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-12)


def same_type_lookalikes(z, lab, C, kk):
    out = np.full((len(lab), kk), -1)
    for c in range(C):
        idx = np.flatnonzero(lab == c)
        if len(idx) <= kk + 1: continue
        zz = unit(z[idx])
        nb = NearestNeighbors(n_neighbors=kk + 1).fit(zz).kneighbors(zz, return_distance=False)
        nb = np.array([r[r != i][:kk] for i, r in enumerate(nb)])
        out[idx] = idx[nb]
    return out


def within(Pmix, look, ok):
    js = np.full(len(Pmix), np.nan)
    js[ok] = js_divergence(Pmix[ok], Pmix[look[ok]].mean(1))
    return js


rowsA, rowsB, rowsC = [], [], []
secs = sorted(full.obs.section.astype(str).unique())
for sec in secs:
    t0 = time.time()
    keep = (full.obs.section.astype(str) == sec).to_numpy().copy()
    vc = full.obs[args.label][keep].value_counts()
    keep &= full.obs[args.label].isin(vc[vc >= 50].index).to_numpy()
    ix = np.flatnonzero(keep)
    a = full[ix]
    cats, lab = np.unique(a.obs[args.label].astype(str), return_inverse=True)
    C, n = len(cats), a.n_obs
    L = np.eye(C)[lab]; xy = np.asarray(a.obsm["spatial"], dtype=float); q = np.arange(n)
    real = spatial_knn(xy, q, K)
    P = neighbor_props(real, L)
    ok = np.zeros(n, bool)
    for c in range(C): ok[lab == c] = (lab == c).sum() > KW + 1
    # ---- B: radius answer key
    nnd = NearestNeighbors(n_neighbors=K + 1).fit(xy).kneighbors(xy)[0][:, -1]
    r = float(np.median(nnd))
    rad = NearestNeighbors(radius=r).fit(xy).radius_neighbors(xy, return_distance=False)
    PR = np.zeros((n, C)); cnt = np.zeros(n)
    for i, nb in enumerate(rad):
        nb = nb[nb != i]; cnt[i] = len(nb)
        if len(nb): PR[i] = L[nb].mean(0)
    okR = ok & (cnt >= 5)
    # ---- A + B for every embedding
    Z = {m: v[ix] for m, v in loaded.items()}
    for m in genes_only:
        z = Z[m]; zs = z / z.std(); zn = z[real[:, :15]].mean(1); zn = zn / zn.std()
        Z[m + " + neighbours"] = np.hstack([np.sqrt(0.5) * zs, np.sqrt(0.5) * zn]).astype(np.float32)
    rndw = np.full((n, KW), -1)
    for c in range(C):
        idx = np.flatnonzero(lab == c)
        if len(idx) <= KW + 1: continue
        rr = rng.integers(0, len(idx) - 1, (len(idx), KW)); rr += rr >= np.arange(len(idx))[:, None]
        rndw[idx] = idx[rr]
    for m, z in list(Z.items()) + [("Random same-type", None)]:
        if z is None:
            look = rndw; row = dict(js=np.nan, same_type=np.nan, real_nbr=np.nan)
        else:
            nb = embedding_knn(z, q, K, "cosine")
            row = dict(js=js_divergence(P, neighbor_props(nb, L)).mean(), same_type=(lab[nb] == lab[:, None]).mean(),
                       real_nbr=(nb[:, :, None] == real[:, None, :]).any(2).mean())
            look = same_type_lookalikes(z, lab, C, KW)
        rowsA.append(dict(section=sec, method=m, n=int(ok.sum()), within_js=np.nanmean(within(P, look, ok)), **row))
        jsr = within(PR, look, okR)
        rowsB.append(dict(section=sec, method=m, n=int(okR.sum()), radius=r, median_cells_in_radius=float(np.median(cnt)),
                          within_js_radius=np.nanmean(jsr)))
        print(f"  {sec} {m}", flush=True)
    print(f"{sec}: {n} cells, r={r:.1f}, {time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(rowsA).to_csv(OUT / "neighbours_added.csv", index=False)
    pd.DataFrame(rowsB).to_csv(OUT / "radius_within.csv", index=False)

# ---- C: two-section test, query = secs[0], reference = secs[1]
qs, rs = secs[0], secs[1]
mk = {}
for s_ in (qs, rs):
    keep = (full.obs.section.astype(str) == s_).to_numpy()
    mk[s_] = np.flatnonzero(keep)
cats = sorted(set(full.obs[args.label].astype(str)))
vcq = full.obs[args.label].iloc[mk[qs]].value_counts(); vcr = full.obs[args.label].iloc[mk[rs]].value_counts()
cats = [c for c in cats if vcq.get(c, 0) >= 50 and vcr.get(c, 0) >= 50]
mix, labs = {}, {}
for s_ in (qs, rs):
    ii = mk[s_][full.obs[args.label].iloc[mk[s_]].astype(str).isin(cats).to_numpy()]
    mk[s_] = ii
    lab = pd.Categorical(full.obs[args.label].iloc[ii].astype(str), categories=cats).codes
    L = np.eye(len(cats))[lab]; xy = np.asarray(full.obsm["spatial"])[ii]
    mix[s_] = neighbor_props(spatial_knn(xy, np.arange(len(ii)), K), L); labs[s_] = lab
Pq, Rr = mix[qs], mix[rs]
res = {"Global average (no info)": np.repeat(Rr.mean(0, keepdims=True), len(Pq), 0)}
ta = np.stack([Rr[labs[rs] == c].mean(0) for c in range(len(cats))])
res["Type-average oracle"] = ta[labs[qs]]
res["Random reference cells"] = Rr[rng.integers(0, len(Rr), (len(Pq), NREF))].mean(1)
for m, z in loaded.items():
    zq, zr = unit(z[mk[qs]]), unit(z[mk[rs]])
    nb = NearestNeighbors(n_neighbors=NREF).fit(zr).kneighbors(zq, return_distance=False)
    res[m] = Rr[nb].mean(1)
for m, Q in res.items():
    js = js_divergence(Pq, Q)
    b = [js[rng.integers(0, len(js), len(js))].mean() for _ in range(200)]
    rowsC.append(dict(query=qs, reference=rs, method=m, n=len(js), js=js.mean(), lo=np.quantile(b, .025), hi=np.quantile(b, .975)))
pd.DataFrame(rowsC).to_csv(OUT / "two_section.csv", index=False)
print("done")
