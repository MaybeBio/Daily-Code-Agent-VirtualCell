"""Two-section mapping experiment on MERFISH Zhuang-ABCA-4 (report Q6).

Query section (.001): coordinates HIDDEN. Reference section (.002, 180 um away): coordinates known.
For each query index cell, every method predicts its neighbourhood type mix Q_k using only the
reference; the truth P_k comes from the query section's own (hidden) coordinates. Score: JS(P_k, Q_k).

Readouts (same for every method where possible)
  embedding methods (PCA, scVI, gimVI, any embeddings/<Model>_<dataset>.npy such as Nicheformer):
      the query cell's n_ref nearest reference cells in embedding space (cosine);
      Q_k = mean of those reference cells' true spatial neighbourhood mixes R_k.
  Tangram: mapping matrix M (query cells x reference cells); Q_k = sum_j M_ij R_k[j] / sum_j M_ij.
  Type-average oracle: Q_k = mean R_k over ALL reference cells of the query cell's true type
      (best possible prediction from cell type alone).
  Global null: Q_k = mean R_k over all reference cells.   Random: n_ref random reference cells.

Usage:  python experiments/two_section_mapping.py [--scvi] [--gimvi] [--tangram] [--label class]
"""
import argparse, json, time
from pathlib import Path

import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import spatialbench as sb
from spatialbench.embeddings import pca_hvg, scvi_latent
from spatialbench.metrics import js_divergence, bootstrap_ci
from spatialbench.neighbors import spatial_knn

ap = argparse.ArgumentParser()
ap.add_argument("--dataset", default="Zhuang-ABCA-4")
ap.add_argument("--label", default="class", choices=["class", "subclass"])
ap.add_argument("--query-section", default="Zhuang-ABCA-4.001")
ap.add_argument("--ref-section", default="Zhuang-ABCA-4.002")
ap.add_argument("--min-type", type=int, default=50)
ap.add_argument("--n-ref", type=int, default=10, help="reference cells averaged per query cell")
ap.add_argument("--ks", default="5,10,20,30,50,75,100")
ap.add_argument("--scvi", action="store_true")
ap.add_argument("--gimvi", action="store_true")
ap.add_argument("--tangram", action="store_true")
ap.add_argument("--tangram-ref", type=int, default=15000, help="reference cells Tangram maps onto")
ap.add_argument("--epochs", type=int, default=50)
ap.add_argument("--emb-dir", default="emb")
ap.add_argument("--seed", type=int, default=0)
args = ap.parse_args()

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / f"two_section_{args.dataset}_{args.label}"; OUT.mkdir(parents=True, exist_ok=True)
KS = [int(k) for k in args.ks.split(",")]; KMAX = max(KS)
rng = np.random.default_rng(args.seed)
log = open(OUT / "run_log.txt", "w")


def say(*a):
    m = " ".join(str(x) for x in a); print(m, flush=True); log.write(m + "\n"); log.flush()


import anndata as ad
adata = ad.read_h5ad(ROOT / "data" / f"merfish_{args.dataset}.h5ad")
vc = adata.obs[args.label].value_counts()
adata = adata[adata.obs[args.label].isin(vc[vc >= args.min_type].index)].copy()
adata = adata[adata.obs.section.isin([args.query_section, args.ref_section])].copy()
adata.obs[args.label] = adata.obs[args.label].cat.remove_unused_categories()
sec = adata.obs.section.astype(str).to_numpy()
A = np.flatnonzero(sec == args.query_section); B = np.flatnonzero(sec == args.ref_section)
data = sb.from_anndata(adata, label_key=args.label, section_key="section")
L = data.label_matrix()
say(f"query section {args.query_section}: {len(A)} cells (coordinates hidden); "
    f"reference {args.ref_section}: {len(B)} cells; {L.shape[1]} {args.label} labels")

# index cells: the same ones the main benchmark used, if available
qfile = ROOT / "results" / f"merfish_{args.dataset}_{args.label}" / "query_ids.json"
if qfile.exists():
    ids = set(json.load(open(qfile))["obs_names"])
    query = np.array([i for i in A if data.obs_names[i] in ids])
else:
    query = np.sort(rng.choice(A, 2000, replace=False))
say(f"{len(query)} query index cells")

# truth (hidden coordinates of the query section) and reference neighbourhood mixes
P_idx = spatial_knn(data.coords, query, KMAX, section=sec)
R_idx = spatial_knn(data.coords, B, KMAX, section=sec)
P = {k: L[P_idx[:, :k]].mean(1) for k in KS}
R = {k: L[R_idx[:, :k]].mean(1) for k in KS}          # rows aligned to B
labB = data.labels[B]; labQ = data.labels[query]


def readout_from_ref(idx):  # idx: (n_query, m) positions into B
    return {k: R[k][idx].mean(1) for k in KS}


def nn_readout(Z):
    from sklearn.neighbors import NearestNeighbors
    Z = Z / np.maximum(np.linalg.norm(Z, axis=1, keepdims=True), 1e-12)
    nn = NearestNeighbors(n_neighbors=args.n_ref).fit(Z[B])
    return readout_from_ref(nn.kneighbors(Z[query], return_distance=False))


preds = {}
# ---- identity-only and null controls
oracle = {k: np.vstack([R[k][labB == l].mean(0) for l in labQ]) for k in KS}
preds["Type-average oracle"] = oracle
preds["Global null"] = {k: np.repeat(R[k].mean(0, keepdims=True), len(query), 0) for k in KS}
preds["Random"] = readout_from_ref(rng.integers(0, len(B), (len(query), args.n_ref)))

# ---- expression-only embeddings, fitted on both sections jointly (no coordinates)
t = time.time(); preds["PCA"] = nn_readout(pca_hvg(adata, n_pcs=50, seed=args.seed)); say(f"PCA ({time.time()-t:.0f}s)")
if args.scvi:
    t = time.time()
    import scvi
    cache = OUT / "latent_scvi.npy"
    if cache.exists():
        Zs = np.load(cache)
    else:
        a2 = adata.copy(); scvi.model.SCVI.setup_anndata(a2, batch_key="section")
        m = scvi.model.SCVI(a2, n_latent=30); m.train(max_epochs=args.epochs, accelerator="cpu", enable_progress_bar=False)
        Zs = m.get_latent_representation(); np.save(cache, Zs)
    preds["scVI (section as batch)"] = nn_readout(Zs); say(f"scVI ({time.time()-t:.0f}s)")

# ---- foundation-model embeddings computed elsewhere (e.g. Nicheformer from Colab)
EMB = ROOT / args.emb_dir
for f in sorted(EMB.glob(f"*_{args.dataset}.npy")):
    name = f.name[: -len(f"_{args.dataset}.npy")]
    if name in ("PCA-HVG", "scVI") or "TEST" in name:
        continue
    names = np.load(EMB / f"{name}_{args.dataset}_obs.npy", allow_pickle=True).astype(str)
    pos = pd.Index(names).get_indexer(data.obs_names)
    if (pos < 0).any():
        say(f"SKIPPED {name}: {int((pos < 0).sum())} cells missing"); continue
    preds[name] = nn_readout(np.load(f)[pos]); say(f"loaded {name}")

# ---- gimVI: joint model of the two sections ("seq" = query, "spatial" = reference)
if args.gimvi:
    t = time.time()
    cache = OUT / "latent_gimvi.npy"
    if cache.exists():
        Z = np.load(cache)
    else:
        from scvi.external import GIMVI
        aq, ar = adata[A].copy(), adata[B].copy()
        GIMVI.setup_anndata(aq); GIMVI.setup_anndata(ar)
        g = GIMVI(aq, ar, n_latent=10); g.train(max_epochs=args.epochs, accelerator="cpu", enable_progress_bar=False)
        zq, zr = g.get_latent_representation()
        Z = np.zeros((adata.n_obs, zq.shape[1])); Z[A] = zq; Z[B] = zr; np.save(cache, Z)
    preds["gimVI"] = nn_readout(Z); say(f"gimVI ({time.time()-t:.0f}s)")

# ---- Tangram: map query index cells onto a random subset of reference cells
if args.tangram:
    t = time.time()
    import scanpy as sc, tangram as tg
    sub = np.sort(rng.choice(len(B), min(args.tangram_ref, len(B)), replace=False))
    cache = OUT / "tangram_map.npy"
    if cache.exists():
        M = np.load(cache)
    else:
        a_sc = adata[query].copy(); a_sp = adata[B[sub]].copy()
        for x in (a_sc, a_sp):
            sc.pp.normalize_total(x, 1e4); sc.pp.log1p(x)
        tg.pp_adatas(a_sc, a_sp, genes=None)
        # density_prior=None: tangram 1.0.4 breaks on its own "uniform" option; the density term is off by default in cells mode
        amap = tg.map_cells_to_space(a_sc, a_sp, mode="cells", density_prior=None, num_epochs=500, device="cpu", verbose=False)
        M = np.asarray(amap.X, dtype=np.float32); np.save(cache, M)   # (n_query, n_sub)
    top = np.argsort(-M, axis=1)[:, :args.n_ref]                         # the n_ref most likely locations
    preds["Tangram (top-10 locations)"] = {k: R[k][sub][top].mean(1) for k in KS}
    M = M / M.sum(1, keepdims=True)
    preds["Tangram (all locations, weighted)"] = {k: M @ R[k][sub] for k in KS}; say(f"Tangram ({time.time()-t:.0f}s, {len(sub)} reference cells)")

# ---- score
rows = []
for name, Q in preds.items():
    for k in KS:
        js = js_divergence(P[k], Q[k])
        lo, hi = bootstrap_ci(js, n_boot=500)
        rows.append({"method": name, "k": k, "n": len(js), "js_mean": js.mean(), "js_ci_lo": lo, "js_ci_hi": hi})
        np.save(OUT / f"js_{name.replace(' ', '_').replace('(', '').replace(')', '')}_k{k}.npy", js)
df = pd.DataFrame(rows); df.to_csv(OUT / "summary_by_k.csv", index=False)
say(df.pivot(index="k", columns="method", values="js_mean").round(3).to_string())

from scipy.stats import wilcoxon
paired = []
for name in preds:
    if name == "Type-average oracle":
        continue
    for k in KS:
        d = js_divergence(P[k], preds[name][k]) - js_divergence(P[k], oracle[k])
        paired.append({"method": name, "k": k, "mean_js_minus_oracle": d.mean(),
                       "frac_cells_better": (d < 0).mean(), "wilcoxon_p": wilcoxon(d).pvalue})
pd.DataFrame(paired).to_csv(OUT / "paired_vs_oracle.csv", index=False)
say(f"results written to {OUT}")
