"""Within-type tests (report Q3 and Q7), all cells, one section at a time.

1. Sensitivity ("spike-in"): how much position information must an embedding carry before the tests see it?
   We build PCA + a known amount of neighbour information:
       Z_a = [ sqrt(1-a) * PCA ,  sqrt(a) * (PCA averaged over the 15 nearest cells on the tissue) ]
   (both blocks scaled to unit spread), for a = 0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5.
   a = share of the embedding's spread that comes from the neighbours.
   For each a: plain JS, same-type share, real-neighbour share (k = 30) and within-type JS.
2. Within-type test for every embedding at k = 10, 30 and 50, with per-cell values saved, so that
   3. paired equivalence tests (model minus scVI, 95% bootstrap CI vs the 0.01 margin) and
   4. a per-cell-type breakdown can be computed afterwards (within_type_summary.py).

Usage: python experiments/within_type_tests.py --h5ad X.h5ad --out DIR --emb name=path.npy ...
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
KS, KMAX = [10, 30, 50], 50
ALPHAS = [0.0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
rng = np.random.default_rng(0)

full = ad.read_h5ad(args.h5ad)
if "counts" in full.layers:
    full.X = full.layers["counts"]
names_all = full.obs_names.astype(str)
loaded, have = {}, np.ones(full.n_obs, bool)
for spec in args.emb:                                        # same alignment as core_benchmark.py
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


def unit(z):
    z = np.asarray(z, dtype=np.float64)
    return z / np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-12)


def same_type_lookalikes(z, lab, C, cosine=True):
    """For every cell: its KMAX nearest cells among cells of its own type, itself excluded (cosine for embeddings, plain distance for x/y)."""
    out = np.full((len(lab), KMAX), -1)
    for c in range(C):
        idx = np.flatnonzero(lab == c)
        if len(idx) <= KMAX + 1: continue
        zz = unit(z[idx]) if cosine else np.asarray(z[idx], dtype=float)
        nb = NearestNeighbors(n_neighbors=KMAX + 1).fit(zz).kneighbors(zz, return_distance=False)
        nb = np.array([r[r != i][:KMAX] for i, r in enumerate(nb)])
        out[idx] = idx[nb]
    return out


rows_w, rows_s, percell = [], [], {}
for sec in sorted(full.obs.section.astype(str).unique()):
    t0 = time.time()
    keep = (full.obs.section.astype(str) == sec).to_numpy().copy()
    vc = full.obs[args.label][keep].value_counts()
    keep &= full.obs[args.label].isin(vc[vc >= 50].index).to_numpy()
    a = full[np.flatnonzero(keep)].copy()
    cats, lab = np.unique(a.obs[args.label].astype(str), return_inverse=True)
    C, n = len(cats), a.n_obs
    L = np.eye(C)[lab]; xy = np.asarray(a.obsm["spatial"]); q = np.arange(n)
    real = spatial_knn(xy, q, KMAX)
    P = {k: neighbor_props(real[:, :k], L) for k in KS}
    Zp = pca_hvg(a, n_pcs=50, seed=0)
    Z = {"PCA-HVG": Zp}
    Z.update({m: v[np.flatnonzero(keep)] for m, v in loaded.items()})
    Zp_s = Zp / Zp.std()
    Zn = Zp[real[:, :15]].mean(1); Zn_s = Zn / Zn.std()
    for al in ALPHAS:
        Z[f"PCA + {int(al*100)}% neighbours"] = np.hstack([np.sqrt(1 - al) * Zp_s, np.sqrt(al) * Zn_s]).astype(np.float32)
    ok = np.zeros(n, bool)
    for c in range(C): ok[lab == c] = (lab == c).sum() > KMAX + 1
    # floor and ceiling of the within-type test
    stl_xy = same_type_lookalikes(xy, lab, C, cosine=False)
    rnd = np.full((n, KMAX), -1)
    for c in range(C):
        idx = np.flatnonzero(lab == c)
        if len(idx) <= KMAX + 1: continue
        r = rng.integers(0, len(idx) - 1, (len(idx), KMAX)); r += r >= np.arange(len(idx))[:, None]
        rnd[idx] = idx[r]
    look = {"Random same-type": rnd, "Nearest same-type on tissue": stl_xy}
    for m, z in Z.items():
        t1 = time.time()
        look[m] = same_type_lookalikes(z, lab, C)
        if m.startswith("PCA + "):                           # sensitivity: also the plain test
            nb = embedding_knn(z, q, 30, "cosine")
            rows_s.append(dict(section=sec, method=m, n=n, alpha=float(m.split("+ ")[1].split("%")[0]) / 100,
                               js=js_divergence(P[30], neighbor_props(nb, L)).mean(),
                               same_type=(lab[nb] == lab[:, None]).mean(),
                               real_nbr=(nb[:, :, None] == real[:, None, :30]).any(2).mean()))
        print(f"  {sec} {m} ({time.time()-t1:.0f}s)", flush=True)
    for m, nb in look.items():
        for k in KS:
            js = np.full(n, np.nan)
            js[ok] = js_divergence(P[k][ok], P[k][nb[ok, :k]].mean(1))
            rows_w.append(dict(section=sec, method=m, k=k, n=int(ok.sum()), js_within_type=np.nanmean(js)))
            if k == 30:
                percell.setdefault("section", {}); percell.setdefault("label", {})
                percell[m] = percell.get(m, {}); percell[m][sec] = js[ok].astype(np.float32)
        if "label" not in percell or sec not in percell["label"]:
            percell["label"][sec] = cats[lab[ok]]
    print(f"{sec}: {n} cells, {C} types, {time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(rows_w).to_csv(OUT / "within_type_k.csv", index=False)
    pd.DataFrame(rows_s).to_csv(OUT / "sensitivity.csv", index=False)

secs = sorted(percell["label"])
np.savez_compressed(OUT / "percell_within_k30.npz",
                    **{"__label": np.concatenate([percell["label"][s] for s in secs]).astype(str),
                       "__section": np.concatenate([[s] * len(percell["label"][s]) for s in secs]).astype(str)},
                    **{m.replace(" ", "_").replace("%", "pct").replace("+", "plus"): np.concatenate([percell[m][s] for s in secs])
                       for m in percell if m not in ("section", "label")})
print("done")
