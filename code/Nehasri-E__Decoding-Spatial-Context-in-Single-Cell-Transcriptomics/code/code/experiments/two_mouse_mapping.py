"""Two-mouse mapping test (the practical use case on fully independent data).

Query = every cell of one mouse (Zhuang-ABCA-4), positions hidden. Reference = matched sections of a second mouse
(Zhuang-ABCA-3), positions known. Each query cell borrows the mean k=30 neighbourhood class mix of its 10 most
similar reference cells (cosine on the embedding). Truth = the query cell's own (hidden) k=30 mix. Score = JS.
  plain:      look-alikes may be any reference cell
  same-type:  look-alikes must share the query cell's class (so cell type gives no advantage; vs the type-average)
Controls: global average, type-average oracle, random reference cells (same type for the same-type version).
PCA (50 PCs on 2,000 HVGs) is fitted on both mice together.

Usage: python experiments/two_mouse_mapping.py --q A4.h5ad --r A3.h5ad --out DIR --emb name=q.npy:r.npy ...
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from spatialbench.neighbors import spatial_knn
from spatialbench.metrics import js_divergence, neighbor_props
from spatialbench.embeddings import pca_hvg

ap = argparse.ArgumentParser()
ap.add_argument("--q", required=True); ap.add_argument("--r", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--emb", nargs="*", default=[]); ap.add_argument("--label", default="class")
args = ap.parse_args()
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)
K, NREF = 30, 10
rng = np.random.default_rng(0)

Q, R = ad.read_h5ad(args.q), ad.read_h5ad(args.r)
genes = Q.var_names.intersection(R.var_names)
Q, R = Q[:, genes].copy(), R[:, genes].copy()


def aligned(path, a):
    M = np.load(path); op = Path(path.replace(".npy", "_obs.npy"))
    if op.exists():
        pos = pd.Series(np.arange(len(M)), index=np.load(op, allow_pickle=True).astype(str))
        w = pos.reindex(a.obs_names.astype(str)).to_numpy()
        assert not np.isnan(w).any(), f"{path}: missing cells"
        M = M[w.astype(int)]
    assert len(M) == a.n_obs, path
    return M.astype(np.float32)


both = ad.concat([Q, R], join="inner"); both.obs_names_make_unique()
Zb = pca_hvg(both, n_pcs=50, seed=0)
emb = {"PCA-HVG": (Zb[:Q.n_obs], Zb[Q.n_obs:])}
for spec in args.emb:
    name, paths = spec.split("=", 1); qp, rp = paths.split(":")
    emb[name] = (aligned(qp, Q), aligned(rp, R))

cats = sorted(set(Q.obs[args.label].astype(str)) & set(R.obs[args.label].astype(str)))
pairs = {v: k for k, v in R.uns["matched_to"].items()}         # ABCA-4 section -> ABCA-3 section
rows = []
for qs, rs in pairs.items():
    qi = np.flatnonzero((Q.obs.section.astype(str) == qs).to_numpy() & Q.obs[args.label].astype(str).isin(cats).to_numpy())
    ri = np.flatnonzero((R.obs.section.astype(str) == rs).to_numpy() & R.obs[args.label].astype(str).isin(cats).to_numpy())
    lq = pd.Categorical(Q.obs[args.label].astype(str).to_numpy()[qi], categories=cats).codes
    lr = pd.Categorical(R.obs[args.label].astype(str).to_numpy()[ri], categories=cats).codes
    # truth uses ALL cells of the section as possible neighbours (labels restricted to shared classes)
    def mixes(a, idx, lab):
        xy = np.asarray(a.obsm["spatial"])[idx]
        return neighbor_props(spatial_knn(xy, np.arange(len(idx)), K), np.eye(len(cats))[lab])
    Pq, Pr = mixes(Q, qi, lq), mixes(R, ri, lr)
    ok = np.isin(lq, [c for c in range(len(cats)) if (lr == c).sum() >= NREF])
    res = {"Global average (no info)": (np.repeat(Pr.mean(0, keepdims=True), len(qi), 0), None)}
    ta = np.stack([Pr[lr == c].mean(0) if (lr == c).any() else Pr.mean(0) for c in range(len(cats))])
    res["Type-average oracle"] = (ta[lq], ta[lq])
    rnd = Pr[rng.integers(0, len(ri), (len(qi), NREF))].mean(1)
    rnd_t = np.zeros_like(Pq)
    for c in np.unique(lq):
        m = lq == c; pool = np.flatnonzero(lr == c)
        if len(pool): rnd_t[m] = Pr[pool[rng.integers(0, len(pool), (m.sum(), NREF))]].mean(1)
    res["Random reference cells"] = (rnd, rnd_t)
    for name, (zq, zr) in emb.items():
        zq_, zr_ = zq[qi], zr[ri]
        zq_ = zq_ / np.maximum(np.linalg.norm(zq_, axis=1, keepdims=True), 1e-12)
        zr_ = zr_ / np.maximum(np.linalg.norm(zr_, axis=1, keepdims=True), 1e-12)
        nb = NearestNeighbors(n_neighbors=NREF).fit(zr_).kneighbors(zq_, return_distance=False)
        plain = Pr[nb].mean(1)
        st = np.zeros_like(Pq)
        for c in np.unique(lq):
            m = lq == c; pool = np.flatnonzero(lr == c)
            if len(pool) < NREF: continue
            nb2 = NearestNeighbors(n_neighbors=NREF).fit(zr_[pool]).kneighbors(zq_[m], return_distance=False)
            st[m] = Pr[pool[nb2]].mean(1)
        res[name] = (plain, st)
    for name, (plain, st) in res.items():
        for kind, Qhat in (("plain", plain), ("same-type", st)):
            if Qhat is None: continue
            js = js_divergence(Pq[ok], Qhat[ok])
            b = [js[rng.integers(0, len(js), len(js))].mean() for _ in range(200)]
            rows.append(dict(query=qs, reference=rs, kind=kind, method=name, n=len(js), js=js.mean(),
                             lo=np.quantile(b, .025), hi=np.quantile(b, .975)))
    print(qs, "->", rs, len(qi), "query cells", flush=True)
    pd.DataFrame(rows).to_csv(OUT / "two_mouse.csv", index=False)
print("done")
