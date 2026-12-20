"""K-nearest-neighbour search in physical space and in embedding space.

Both functions return an ``(n_query, k_max)`` integer array of pool positions,
sorted from nearest to farthest, with the query itself excluded. Because the
rows are sorted, the k-NN for any k <= k_max is just ``idx[:, :k]``, so one
search serves the whole k-sweep.

Ties: on a Visium hexagonal grid the 6 first-ring spots are exactly
equidistant, so "the 10 nearest" cuts through a ring of ties. Ties are broken
deterministically by pool position (stable sort), and this is documented in
the Methods.
"""
from __future__ import annotations

import numpy as np
from sklearn.neighbors import NearestNeighbors


def _knn(X: np.ndarray, query: np.ndarray, k_max: int, groups=None) -> np.ndarray:
    X = np.asarray(X, dtype=float)
    query = np.asarray(query)
    out = np.full((len(query), k_max), -1, dtype=np.int64)
    if groups is None:
        groups = np.zeros(len(X), dtype=int)
    groups = np.asarray(groups)
    for g in np.unique(groups[query]):
        pool = np.flatnonzero(groups == g)
        qmask = groups[query] == g
        q = query[qmask]
        if len(pool) <= k_max:
            raise ValueError(f"group {g!r}: pool of {len(pool)} too small for k={k_max}")
        extra = min(len(pool), k_max + 1 + 24)  # head-room for ties and self
        nn = NearestNeighbors(n_neighbors=extra).fit(X[pool])
        dist, ind = nn.kneighbors(X[q])
        ind = pool[ind]
        rows = []
        for i, qi in enumerate(q):
            d, j = dist[i], ind[i]
            keep = j != qi
            d, j = d[keep], j[keep]
            order = np.lexsort((j, np.round(d, 9)))  # by distance, then by position
            rows.append(j[order][:k_max])
        out[qmask] = np.vstack(rows)
    assert (out >= 0).all()
    return out


def spatial_knn(coords, query, k_max: int, section=None) -> np.ndarray:
    """Ground-truth neighbours from physical (x, y) coordinates.

    Neighbours are restricted to the query's own tissue section.
    """
    return _knn(coords, query, k_max, section)


def embedding_knn(Z, query, k_max: int, metric: str = "cosine", section=None) -> np.ndarray:
    """Inferred neighbours from a representation.

    ``metric='cosine'`` is implemented as Euclidean distance on L2-normalised
    rows, which gives the identical neighbour ranking. Neighbours are searched
    in the same section as the spatial ground truth so both sides use the same
    candidate pool.
    """
    Z = np.asarray(Z, dtype=float)
    if metric == "cosine":
        Z = Z / np.maximum(np.linalg.norm(Z, axis=1, keepdims=True), 1e-12)
    elif metric != "euclidean":
        raise ValueError(metric)
    return _knn(Z, query, k_max, section)
