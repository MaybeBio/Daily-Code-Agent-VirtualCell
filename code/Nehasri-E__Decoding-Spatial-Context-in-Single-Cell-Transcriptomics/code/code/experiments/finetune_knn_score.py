"""Rerun the k-NN neighbourhood test on any embeddings (used for the fine-tuned Nicheformer, report Q5), all cells, per slice.

For every cell: k nearest cells on the tissue (real) vs k most similar cells in the embedding
(cosine), cell-type mix of each group, JS between them. Same cells (types >= 50 cells), same
code (spatialbench) as core_benchmark.py.

Usage: python experiments/finetune_knn_score.py --emb Zero-shot=embeddings/Nicheformer_Zhuang-ABCA-4.npy \
          Fine-tuned=finetune_full/Nicheformer-FT-full_Zhuang-ABCA-4.npy --out knn_rerun
Each X.npy needs X_obs.npy (cell names) next to it.
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from spatialbench.neighbors import spatial_knn, embedding_knn
from spatialbench.metrics import js_divergence, neighbor_props

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", default="data/merfish_Zhuang-ABCA-4.h5ad")
ap.add_argument("--emb", nargs="+", required=True, help="name=path.npy")
ap.add_argument("--k", type=int, nargs="+", default=[10, 30, 100])
ap.add_argument("--out", default="results/knn_rerun")
args = ap.parse_args()
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)

a = ad.read_h5ad(args.h5ad)
vc = a.obs["class"].value_counts(); a = a[a.obs["class"].isin(vc[vc >= 50].index)].copy()
cats = sorted(a.obs["class"].astype(str).unique())
L = np.eye(len(cats))[pd.Categorical(a.obs["class"].astype(str), categories=cats).codes]
sec = a.obs["section"].astype(str).to_numpy(); xy = np.asarray(a.obsm["spatial"])
q = np.arange(a.n_obs); kmax = max(args.k)
real = spatial_knn(xy, q, kmax, sec)
rows = []
for spec in args.emb:
    name, path = spec.split("=", 1)
    Z = np.load(path); o = np.load(path.replace(".npy", "_obs.npy"), allow_pickle=True).astype(str)
    Z = Z[pd.Series(np.arange(len(o)), index=o)[a.obs_names.astype(str)].to_numpy()]
    look = embedding_knn(Z, q, kmax, "cosine", sec)
    for k in args.k:
        js = js_divergence(neighbor_props(real[:, :k], L), neighbor_props(look[:, :k], L))
        for s in sorted(set(sec)):
            rows.append({"method": name, "k": k, "section": s, "js_mean": float(js[sec == s].mean())})
    print(name, "done", flush=True)
df = pd.DataFrame(rows); df.to_csv(OUT / "knn_rerun_per_slice.csv", index=False)
print(df.pivot_table(index=["k", "method"], columns="section", values="js_mean").round(3).to_string())
