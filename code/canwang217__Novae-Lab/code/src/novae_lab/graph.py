"""Spatial graphs. Edges never cross a slide boundary."""
from __future__ import annotations
import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix, eye, csr_matrix


def spatial_edges(xy: np.ndarray, slide: np.ndarray, radius: float) -> np.ndarray:
    """Undirected Delaunay edges truncated by physical distance, returned both ways.

    Coordinates must share a meaningful distance unit within each slide. This
    function deliberately does not infer or convert pixel / micron units.
    """
    xy, slide = np.asarray(xy), np.asarray(slide)
    if xy.ndim != 2 or xy.shape[1] != 2 or len(xy) != len(slide):
        raise ValueError("xy must have shape (N,2) and slide shape (N,)")
    if radius <= 0 or not np.isfinite(xy).all():
        raise ValueError("radius must be positive and coordinates finite")
    blocks = []
    for s in np.unique(slide):
        ids = np.flatnonzero(slide == s)
        if len(ids) < 3:
            if len(ids) == 2 and np.linalg.norm(xy[ids[0]]-xy[ids[1]]) <= radius:
                blocks.append(ids.reshape(1, 2))
            continue
        tri = Delaunay(xy[ids])
        pairs = np.concatenate([tri.simplices[:, [0, 1]], tri.simplices[:, [1, 2]], tri.simplices[:, [0, 2]]])
        pairs = np.unique(np.sort(pairs, axis=1), axis=0)
        pairs = pairs[np.linalg.norm(xy[ids[pairs[:, 0]]] - xy[ids[pairs[:, 1]]], axis=1) <= radius]
        blocks.append(ids[pairs])
    if not blocks:
        return np.empty((2, 0), dtype=np.int64)
    edges = np.concatenate(blocks).astype(np.int64)
    return np.concatenate([edges, edges[:, ::-1]], axis=0).T


def mean_operator(n: int, edge_index: np.ndarray, self_weight: float = 1.) -> csr_matrix:
    """Row stochastic adjacency (including self): useful as a nonlearned control."""
    edge_index = np.asarray(edge_index, dtype=np.int64)
    a = coo_matrix((np.ones(edge_index.shape[1]), (edge_index[0], edge_index[1])), shape=(n, n)).tocsr()
    a.data[:] = 1.
    a = a + self_weight * eye(n, format="csr")
    degree = np.asarray(a.sum(axis=1)).ravel()
    degree[degree == 0] = 1.
    return a.multiply((1 / degree)[:, None]).tocsr()


def boundary_mask(y: np.ndarray, edge_index: np.ndarray) -> np.ndarray:
    """Ground-truth boundary cells, for evaluation only; never a model feature."""
    a, b = edge_index
    out = np.zeros(len(y), dtype=bool)
    different = y[a] != y[b]
    out[a[different]] = True
    out[b[different]] = True
    return out

