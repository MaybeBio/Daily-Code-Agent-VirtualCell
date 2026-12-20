"""Histogram of per-gene r (spatially blocked vs random CV) and observed vs predicted maps for the two best genes."""
from pathlib import Path
import json, numpy as np, pandas as pd, anndata as ad, scanpy as sc, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
r = pd.read_csv(ROOT / "results" / "per_gene_r.csv")
summ = json.load(open(ROOT / "results" / "predict_summary.json"))
genes = summ["genes"]
P = np.load(ROOT / "cache" / "pred_blocked.npy")
a = ad.read_h5ad(ROOT / "_raw" / "visium_hne_adata.h5ad")
b = a[:, genes].copy()
Y = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X)
xy = np.asarray(a.obsm["spatial"])
best = r.gene.head(2).tolist()

fig = plt.figure(figsize=(11, 4.6))
ax = fig.add_subplot(1, 4, (1, 2))
bins = np.linspace(-0.1, 0.6, 22)
ax.hist(r.r_random, bins, color="#c6dbef", label=f"random 5-fold CV (median {summ['random']['median_r']:.2f})")
ax.hist(r.r_blocked, bins, color="#2171b5", alpha=0.85, label=f"spatially blocked CV (median {summ['blocked']['median_r']:.2f})")
ax.axvline(0.3, color="#555", ls=":", lw=1)
ax.set_xlabel("Pearson r, predicted vs measured expression"); ax.set_ylabel("genes (of 50)")
ax.set_title("Top-50 variable genes predicted from H&E patches", fontsize=10); ax.legend(fontsize=7.5)
axes = [fig.add_subplot(2, 4, c) for c in (3, 4, 7, 8)]
for k, g in enumerate(best):
    j = genes.index(g)
    for m, (vals, lab) in enumerate(((Y[:, j], "measured"), (P[:, j], "predicted"))):
        axm = axes[k * 2 + m]
        axm.scatter(xy[:, 0], -xy[:, 1], c=vals, s=2, cmap="viridis")
        axm.set_title(f"{g}, {lab}" + (f" (r = {r.set_index('gene').r_blocked[g]:.2f})" if m else ""), fontsize=8)
        axm.set_xticks([]); axm.set_yticks([]); axm.set_aspect("equal")
fig.tight_layout(); fig.savefig(ROOT / "results" / "gene_prediction.png", dpi=150)
print(best)
