"""Cross-batch cell retrieval.

For each batch in turn, its cells are the queries and all cells of the *other* batches are the
database. Neighbours are found by cosine similarity (exact, faiss). A hit is a retrieved cell with
the same cell-type label as the query.

* P@1, P@10           share of hits among the top 1 / 10
* mAP@10              mean over queries of AP@10 = (1 / min(10, R)) * sum_i P@i * hit_i,
                      R = number of database cells with the query's label
* all three are macro-averaged over cell types (each type counts equally), then over batches;
  queries whose type is absent from the database are skipped
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def _normalise(x):
    x = np.ascontiguousarray(x, dtype=np.float32)
    n = np.linalg.norm(x, axis=1, keepdims=True)
    return x / np.maximum(n, 1e-12)


def retrieval_scores(x, labels, batches, k: int = 10, min_query_cells: int = 1) -> pd.DataFrame:
    """One row per query batch with P@1, P@k, mAP@k (macro over cell types) and counts."""
    import faiss

    x = _normalise(x)
    labels = np.asarray(labels).astype(str)
    batches = np.asarray(batches).astype(str)
    rows = []
    for b in np.unique(batches):
        q = np.flatnonzero(batches == b)
        db = np.flatnonzero(batches != b)
        db_counts = pd.Series(labels[db]).value_counts()
        q = q[np.isin(labels[q], db_counts.index)]
        if len(q) < min_query_cells:
            continue
        index = faiss.IndexFlatIP(x.shape[1])
        index.add(x[db])
        _, nn = index.search(x[q], k)
        hits = labels[db][nn] == labels[q][:, None]             # (n_q, k)
        prec_at = np.cumsum(hits, 1) / np.arange(1, k + 1)
        R = np.minimum(db_counts.reindex(labels[q]).to_numpy(), k)
        ap = (prec_at * hits).sum(1) / R
        per = pd.DataFrame({"label": labels[q], "p1": hits[:, 0], "pk": hits.mean(1), "ap": ap})
        by = per.groupby("label")[["p1", "pk", "ap"]].mean()
        rows.append({"query_batch": b, "n_query": len(q), "n_types": len(by),
                     "P@1": by["p1"].mean(), f"P@{k}": by["pk"].mean(), f"mAP@{k}": by["ap"].mean()})
    return pd.DataFrame(rows)
