"""Step 4: benchmark embeddings (PCA, Harmony, Geneformer zero-shot, Geneformer+Harmony).

Metrics (marker-gated silver labels, 'ambiguous' excluded):
  * Leave-one-study-out kNN label transfer: macro-F1 / balanced accuracy (lineage; epithelial subtype).
  * Integration: per-lineage iLISI-like study mixing (0..1) and bio conservation
    (label silhouette, Leiden ARI/NMI vs lineage).
Usage: python -m src.s4_benchmark [max_len=512]
"""
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from harmony import harmonize
from sklearn.metrics import adjusted_rand_score, balanced_accuracy_score, f1_score, normalized_mutual_info_score, silhouette_score
from sklearn.neighbors import NearestNeighbors

from .common import H5AD, OUT

K_TRANSFER, K_MIX, MIN_CLASS_N = 15, 30, 30
rng = np.random.default_rng(0)


def pca_embedding(a: ad.AnnData, n=50):
    b = a.copy()
    sc.pp.highly_variable_genes(b, n_top_genes=3000, batch_key="study", flavor="seurat")
    b = b[:, b.var.highly_variable].copy()
    sc.pp.scale(b, max_value=10)
    sc.pp.pca(b, n_comps=n, random_state=0)
    return b.obsm["X_pca"]


def scvi_embedding(a: ad.AnnData, epochs: int = 40):
    """scVI latent (batch = library) on 3000 HVGs; cached because CPU training is slow."""
    cache = OUT / "scvi_emb.npy"
    if cache.exists() and np.load(cache).shape[0] == a.n_obs:
        return np.load(cache)
    import scvi
    b = a.copy()
    sc.pp.highly_variable_genes(b, n_top_genes=3000, batch_key="study", flavor="seurat")
    b = b[:, b.var.highly_variable].copy()
    b.X = b.layers["counts"].copy()
    scvi.model.SCVI.setup_anndata(b, batch_key="library")
    m = scvi.model.SCVI(b, n_latent=30)
    m.train(max_epochs=epochs, batch_size=512, early_stopping=False, accelerator="cpu", enable_progress_bar=False)
    z = m.get_latent_representation().astype(np.float32)
    np.save(cache, z)
    return z


def knn_predict(Xtr, ytr, Xte, k=K_TRANSFER):
    nn = NearestNeighbors(n_neighbors=k, metric="cosine").fit(Xtr)
    idx = nn.kneighbors(Xte, return_distance=False)
    codes, uniq = pd.factorize(ytr)
    votes = np.apply_along_axis(lambda r: np.bincount(r, minlength=len(uniq)).argmax(), 1, codes[idx])
    return uniq[votes]


def loso(X, obs, label_col):
    rows = []
    for st in sorted(obs.study.unique()):
        te = (obs.study == st).values & obs[label_col].isin(valid_labels(obs, label_col)).values
        tr = (obs.study != st).values & obs[label_col].isin(valid_labels(obs, label_col)).values
        if te.sum() < 100 or tr.sum() < 100:
            continue
        # evaluate only on classes present in the held-out study with enough cells
        vc = obs.loc[te, label_col].value_counts()
        keep_cls = vc[vc >= MIN_CLASS_N].index
        te &= obs[label_col].isin(keep_cls).values
        pred = knn_predict(X[tr], obs.loc[tr, label_col].values, X[te])
        y = obs.loc[te, label_col].values
        rows.append(dict(heldout=st, n=int(te.sum()), macro_f1=f1_score(y, pred, average="macro"),
                         bal_acc=balanced_accuracy_score(y, pred)))
    return pd.DataFrame(rows)


def valid_labels(obs, col):
    bad = {"ambiguous", "NA"}
    return [x for x in obs[col].unique() if x not in bad]


def mixing(X, obs):
    """Per-lineage iLISI-like score of study mixing, scaled to 0..1 (1 = perfectly mixed)."""
    scores = []
    for lin, idx in obs.groupby("lineage", observed=True).indices.items():
        if lin == "ambiguous" or len(idx) < 300:
            continue
        studies = obs.study.values[idx]
        ns = len(np.unique(studies))
        if ns < 2:
            continue
        nn = NearestNeighbors(n_neighbors=K_MIX, metric="cosine").fit(X[idx])
        nb = nn.kneighbors(X[idx], return_distance=False)
        codes = pd.factorize(studies)[0]
        simpson = np.array([(np.bincount(codes[r], minlength=ns) / K_MIX) ** 2 for r in nb]).sum(1)
        ilisi = 1.0 / simpson
        scores.append((ilisi.mean() - 1) / (ns - 1))
    return float(np.mean(scores))


def bio_conservation(X, obs, name):
    keep = np.flatnonzero(obs.lineage.values != "ambiguous")
    sub = rng.choice(keep, size=min(8000, len(keep)), replace=False)
    sil = (silhouette_score(X[sub], obs.lineage.values[sub], metric="cosine") + 1) / 2
    b = ad.AnnData(X=X.astype(np.float32), obs=obs[["lineage"]].copy())
    b.obsm["X_emb"] = X
    sc.pp.neighbors(b, use_rep="X_emb", n_neighbors=15, metric="cosine", random_state=0)
    sc.tl.leiden(b, resolution=0.6, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    m = (b.obs.lineage != "ambiguous").values
    return sil, adjusted_rand_score(b.obs.lineage[m], b.obs.leiden[m]), normalized_mutual_info_score(b.obs.lineage[m], b.obs.leiden[m])


def main(max_len: int = 512) -> None:
    a = ad.read_h5ad(H5AD / "combined.h5ad")
    emb_gf = np.load(OUT / f"gf_emb_L{max_len}.npy")
    if emb_gf.shape[0] != a.n_obs:
        a = a[: emb_gf.shape[0]].copy()
    obs = a.obs.copy()
    pca = pca_embedding(a)
    methods = {"PCA (HVG)": pca, "Harmony (PCA)": harmonize(pca, obs, batch_key="library", verbose=False, random_state=0),
               f"Geneformer-10M zero-shot (L{max_len})": emb_gf}
    methods[f"Geneformer + Harmony"] = harmonize(emb_gf, obs, batch_key="library", verbose=False, random_state=0)
    methods["scVI (batch=library)"] = scvi_embedding(a)
    np.savez(OUT / "embeddings_all.npz", **{k.replace(" ", "_"): v for k, v in methods.items()})

    rows, loso_rows = [], []
    for name, X in methods.items():
        print("evaluating", name, flush=True)
        for lab in ("lineage", "epi_subtype"):
            d = loso(X, obs, lab)
            d["method"], d["label"] = name, lab
            loso_rows.append(d)
        mix = mixing(X, obs)
        sil, ari, nmi = bio_conservation(X, obs, name)
        rows.append(dict(method=name, study_mixing=mix, label_silhouette=sil, leiden_ARI=ari, leiden_NMI=nmi))
    loso_df = pd.concat(loso_rows)
    loso_df.to_csv(OUT / "loso_per_study.csv", index=False)
    summ = loso_df.groupby(["method", "label"])[["macro_f1", "bal_acc"]].mean().unstack("label")
    summ.columns = [f"{m}_{l}" for m, l in summ.columns]
    final = pd.DataFrame(rows).set_index("method").join(summ)
    final.round(3).to_csv(OUT / "benchmark_summary.csv")
    print(final.round(3).to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 512)
