"""Batch-integration metrics (scib-metrics), computed the way its ``Benchmarker`` does.

One exact Euclidean kNN graph (k = 90, faiss) per embedding is subset to the neighbour counts
the metrics expect: 15 for graph connectivity, 50 for kBET, 90 for iLISI / cLISI.

Metrics (all scaled so that higher is better, as in scib-metrics):

* batch:     kBET (per label), iLISI, batch ASW, graph connectivity
* cell type: NMI and ARI (k-means clustering vs labels), cell-type ASW, cLISI
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd

BATCH_METRICS = ["kBET", "iLISI", "Batch ASW", "Graph connectivity"]
BIO_METRICS = ["NMI", "ARI", "Cell-type ASW", "cLISI"]


def knn(x: np.ndarray, k: int):
    """Exact Euclidean kNN (self included) as scib-metrics ``NeighborsResults``."""
    import faiss
    from scib_metrics.nearest_neighbors import NeighborsResults

    x = np.ascontiguousarray(x, dtype=np.float32)
    index = faiss.IndexFlatL2(x.shape[1])
    index.add(x)
    d2, idx = index.search(x, k)
    return NeighborsResults(indices=idx.astype(np.int64), distances=np.sqrt(np.maximum(d2, 0)))


def neighbours(x: np.ndarray, k: int = 90) -> dict:
    """Exact kNN graph, subset (as contiguous copies) to the 15 / 50 / 90 neighbours the
    metrics use. Returns {15: ..., 50: ..., 90: ..., "seconds": ...}."""
    from scib_metrics.nearest_neighbors import NeighborsResults

    t = time.time()
    nn = knn(x, k)

    def sub(n):  # umap's numba code rejects the strided views of subset_neighbors
        return NeighborsResults(indices=np.ascontiguousarray(nn.indices[:, :n]),
                                distances=np.ascontiguousarray(nn.distances[:, :n]))

    return {15: sub(15), 50: sub(50), 90: sub(min(90, k)), "seconds": round(time.time() - t, 1)}


def _run(out, name, cat, fn):
    t = time.time()
    val = fn()
    vals = val if isinstance(val, dict) else {name: val}
    for n, v in vals.items():
        out.append({"metric": n, "category": cat, "value": float(v), "seconds": round(time.time() - t, 1)})


# -- fast CPU versions of the two O(n^2 d) / clustering metrics -----------------------------
# scib-metrics computes them with JAX, which is close to single-threaded on Windows CPU (cell-type
# ASW took 10 min for 33k cells x 1280 dims). These give the same definitions on multithreaded BLAS:
#   silhouette: scikit-learn's silhouette_samples (Euclidean), as scib-metrics follows it
#   k-means:    k-means++ init, 1 init, max 300 iterations, tol 1e-4, k = number of labels, as in
#               scib-metrics (random draws differ, so NMI/ARI can differ in the 2nd-3rd decimal)
def silhouette_samples(x, labels, chunk_size: int = 1024) -> np.ndarray:
    # centring does not change distances but keeps the float32 expansion |a|^2+|b|^2-2ab accurate
    x = np.ascontiguousarray(x - x.mean(0, dtype=np.float64), dtype=np.float32)
    lab = pd.factorize(np.asarray(labels))[0]
    n, n_lab = len(lab), lab.max() + 1
    onehot = np.zeros((n, n_lab), dtype=np.float32)
    onehot[np.arange(n), lab] = 1
    freq = onehot.sum(0).astype(np.float64)
    sq = np.einsum("ij,ij->i", x, x)
    sums = np.empty((n, n_lab), dtype=np.float64)
    for s in range(0, n, chunk_size):
        e = min(s + chunk_size, n)
        d = x[s:e] @ x.T                                  # (chunk, n) float32, BLAS
        d *= -2.0
        d += sq[s:e, None]
        d += sq[None, :]
        np.maximum(d, 0.0, out=d)
        np.sqrt(d, out=d)
        d[np.arange(e - s), np.arange(s, e)] = 0.0      # exact zero self-distance
        sums[s:e] = d @ onehot
    own = freq[lab]
    a = sums[np.arange(n), lab] / np.maximum(own - 1, 1)
    mean_other = sums / freq[None, :]
    mean_other[np.arange(n), lab] = np.inf
    b = mean_other.min(1)
    sil = (b - a) / np.maximum(np.maximum(a, b), 1e-12)
    sil[own == 1] = 0.0
    return np.nan_to_num(sil)


def silhouette_label(x, labels, chunk_size: int = 1024) -> float:
    """Cell-type ASW, rescaled to [0, 1] (scib-metrics ``silhouette_label``)."""
    return float((np.mean(silhouette_samples(x, labels, chunk_size)) + 1) / 2)


def silhouette_batch(x, labels, batch, chunk_size: int = 1024) -> float:
    """Batch ASW (scib-metrics ``silhouette_batch``): within each cell type, silhouette of the batch
    labels; score = mean over cells of 1 - |s|, then mean over cell types (types in one batch skipped)."""
    labels, batch = np.asarray(labels), np.asarray(batch)
    per = []
    for g in np.unique(labels):
        m = labels == g
        if len(np.unique(batch[m])) < 2:
            continue
        s = silhouette_samples(x[m], batch[m], chunk_size)
        per.append(np.mean(1 - np.abs(s)))
    return float(np.mean(per))


def nmi_ari_kmeans(x, labels, seed: int = 0) -> dict:
    from sklearn.cluster import KMeans
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

    lab = pd.factorize(np.asarray(labels))[0]
    km = KMeans(n_clusters=len(np.unique(lab)), init="k-means++", n_init=1, max_iter=300, tol=1e-4,
                random_state=seed).fit(np.asarray(x, dtype=np.float32))
    return {"NMI": normalized_mutual_info_score(lab, km.labels_, average_method="arithmetic"),
            "ARI": adjusted_rand_score(lab, km.labels_)}


def batch_metrics(x, nn, batch, labels, chunk_size: int = 1024) -> list[dict]:
    import scib_metrics as sm

    b, lab = pd.factorize(np.asarray(batch))[0], pd.factorize(np.asarray(labels))[0]
    out = []
    _run(out, "kBET", "batch", lambda: sm.kbet_per_label(nn[50], b, lab))
    _run(out, "iLISI", "batch", lambda: sm.ilisi_knn(nn[90], b))
    _run(out, "Batch ASW", "batch", lambda: silhouette_batch(x, lab, b, chunk_size=chunk_size))
    _run(out, "Graph connectivity", "batch", lambda: sm.graph_connectivity(nn[15], lab))
    return out


def bio_metrics(x, nn, labels, chunk_size: int = 1024) -> list[dict]:
    import scib_metrics as sm

    lab = pd.factorize(np.asarray(labels))[0]
    out = []
    _run(out, "NMI/ARI", "bio", lambda: nmi_ari_kmeans(x, lab))
    _run(out, "Cell-type ASW", "bio", lambda: silhouette_label(x, lab, chunk_size=chunk_size))
    _run(out, "cLISI", "bio", lambda: sm.clisi_knn(nn[90], lab))
    return out


def integration_metrics(x: np.ndarray, batch, labels, k: int = 90, chunk_size: int = 1024) -> list[dict]:
    """All 8 metrics: one dict per metric (metric, category 'batch'/'bio', value, seconds)."""
    nn = neighbours(x, k)
    out = batch_metrics(x, nn, batch, labels, chunk_size) + bio_metrics(x, nn, labels, chunk_size)
    for r in out:
        r["knn_seconds"] = nn["seconds"]
    return out


def summarise(df: pd.DataFrame, bio_weight: float = 0.6) -> pd.DataFrame:
    """Per (dataset, variant): mean of batch metrics, mean of cell-type metrics, and the overall
    score = bio_weight * cell-type + (1 - bio_weight) * batch (scIB weighting)."""
    keys = [c for c in ["dataset", "variant", "model", "version", "kind", "group", "uses_batch"]
            if c in df.columns]
    wide = df.pivot_table(index=keys, columns="category", values="value", aggfunc="mean")
    wide = wide.rename(columns={"batch": "Batch correction", "bio": "Cell-type conservation"})
    wide["Overall"] = (bio_weight * wide["Cell-type conservation"]
                       + (1 - bio_weight) * wide["Batch correction"])
    return wide.reset_index()
