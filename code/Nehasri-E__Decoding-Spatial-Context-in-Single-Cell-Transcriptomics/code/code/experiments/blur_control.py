"""Blur control (report Q4): can a model get a BETTER JS score just by mixing up cell types?

Per slice, all cells, k = 30, class labels (types with >= 50 cells in the slice).
1. Spoiled oracle: start from the type-only oracle (all 30 look-alikes have the cell's own type) and
   replace a share p of the look-alikes with random cells of the slice, p = 0 ... 0.5.
2. Noisy PCA: add Gaussian noise of growing size to the PCA embedding, then take cosine look-alikes.
For each we record JS (lower = better) and same-type share. If JS improves while same-type share
falls, the score rewards blur. The real models (from core_benchmark.py results) are then placed on the
same plot: if they sit on the blur curve, their JS edge is explained by blur alone.

Outputs: results/a6_blur/{blur_curve.csv, fig_blur_control.png}
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from spatialbench.neighbors import spatial_knn, embedding_knn
from spatialbench.metrics import js_divergence, neighbor_props
from spatialbench.embeddings import pca_hvg

import argparse
ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", default=str(ROOT / "data/merfish_Zhuang-ABCA-4.h5ad"))
ap.add_argument("--core", default=str(ROOT / "results/core_class"), help="core_benchmark output with the real models")
ap.add_argument("--out", default=str(ROOT / "results/a6_blur"))
args = ap.parse_args()
K = 30
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)
full = ad.read_h5ad(args.h5ad)
if "counts" in full.layers:
    full.X = full.layers["counts"].copy()
rng = np.random.default_rng(0)
rows = []
for sec in sorted(full.obs.section.astype(str).unique()):
    a = full[full.obs.section.astype(str) == sec].copy()
    vc = a.obs["class"].value_counts(); a = a[a.obs["class"].isin(vc[vc >= 50].index)].copy()
    cats, lab = np.unique(a.obs["class"].astype(str), return_inverse=True); C, n = len(cats), a.n_obs
    L = np.eye(C)[lab]; q = np.arange(n)
    P = neighbor_props(spatial_knn(np.asarray(a.obsm["spatial"]), q, K), L)
    for p in [0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5]:          # spoiled oracle, in expectation
        m = int(round(p * K))                              # m of the 30 look-alikes become random cells
        rnd = rng.integers(0, n, size=(n, m))
        Q = ((K - m) * L + (L[rnd].sum(1) if m else 0)) / K
        same = ((K - m) + (lab[rnd] == lab[:, None]).sum(1)) / K
        rows.append(dict(section=sec, n=n, curve="Spoiled type-only oracle", level=p,
                         js=js_divergence(P, Q).mean(), same_type=same.mean()))
    Z = pca_hvg(a, n_pcs=50, seed=0); sd = Z.std()
    for s in [0, 0.5, 1, 1.5, 2, 3, 4]:                    # noisy PCA
        nb = embedding_knn(Z + s * sd * rng.standard_normal(Z.shape), q, K)
        rows.append(dict(section=sec, n=n, curve="PCA + noise", level=s,
                         js=js_divergence(P, neighbor_props(nb, L)).mean(), same_type=(lab[nb] == lab[:, None]).mean()))
    print(sec, "done", flush=True)

D = pd.DataFrame(rows); D.to_csv(OUT / "blur_curve.csv", index=False)
W = D.groupby(["curve", "level"]).apply(lambda g: pd.Series({c: np.average(g[c], weights=g.n) for c in ["js", "same_type"]}),
                                        include_groups=False).reset_index()
M = pd.read_csv(Path(args.core) / "main_k30_weighted_avg.csv")
M = M[M.kind == "genes only"][~M.method.str.contains("64-d")]
fig, ax = plt.subplots(figsize=(6.4, 4.4))
for c, g in W.groupby("curve"):
    ax.plot(g.same_type * 100, g.js, marker="o", ms=4, lw=1.5, ls="--", label=c)
for _, r in M.iterrows():
    ax.scatter(r.same_type_share * 100, r.js_mean, s=40, zorder=3)
    ax.annotate(r.method, (r.same_type_share * 100, r.js_mean), textcoords="offset points", xytext=(5, 4), fontsize=8)
ax.invert_xaxis()
ax.set_xlabel("Look-alikes with the cell's own type (%)"); ax.set_ylabel("JS at k = 30 (lower is better)")
ax.set_title("Mixing up cell types alone improves JS", fontsize=11); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(OUT / "fig_blur_control.png", dpi=200)
pd.set_option("display.width", 200); print(W.round(4).to_string(index=False))
