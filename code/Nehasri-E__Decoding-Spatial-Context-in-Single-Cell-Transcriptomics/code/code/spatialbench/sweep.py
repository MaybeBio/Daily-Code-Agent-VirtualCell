"""k-sweep driver: one call scores every representation at every k."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .data import EvalData
from .metrics import neighbor_props, js_divergence, kl_divergence, bootstrap_ci
from .neighbors import spatial_knn, embedding_knn

DEFAULT_KS = (10, 20, 30, 50, 75, 100)


def run_k_sweep(data: EvalData, embeddings: dict[str, np.ndarray], query: np.ndarray,
                ks=DEFAULT_KS, metric: str = "cosine",
                include_global_null: bool = True) -> pd.DataFrame:
    """Score each embedding against spatial ground truth for every k.

    Returns a long table: one row per (method, k, index observation) with
    columns js, kl, overlap (fraction of shared neighbours) and index label.

    ``global`` null: Q_i = composition of the whole section, i.e. what you
    would predict with no information about i at all. Any useful
    representation must beat it, and every curve converges to it as k -> n.
    """
    ks = sorted(ks)
    k_max = ks[-1]
    L = data.label_matrix()
    sp = spatial_knn(data.coords, query, k_max, data.section)

    nbrs = {name: embedding_knn(Z, query, k_max, metric, data.section)
            for name, Z in embeddings.items()}

    if include_global_null:
        sec = data.section if data.section is not None else np.zeros(data.n, int)
        glob = np.vstack([L[sec == s].mean(0) for s in sec[query]])

    rows = []
    for k in ks:
        P = neighbor_props(sp[:, :k], L)
        cand = {name: (neighbor_props(idx[:, :k], L), idx[:, :k]) for name, idx in nbrs.items()}
        if include_global_null:
            cand["global (null)"] = (glob, None)
        for name, (Q, idx) in cand.items():
            ov = (np.array([len(np.intersect1d(a, b)) for a, b in zip(sp[:, :k], idx)]) / k
                  if idx is not None else np.full(len(query), np.nan))
            rows.append(pd.DataFrame({
                "method": name, "k": k, "obs": data.obs_names[query],
                "label": data.labels[query],
                "js": js_divergence(P, Q), "kl": kl_divergence(P, Q), "overlap": ov}))
    return pd.concat(rows, ignore_index=True)


def summarize(df: pd.DataFrame, by=("method", "k"), n_boot: int = 1000) -> pd.DataFrame:
    """Mean / median per group with 95% bootstrap CI of the mean JS."""
    out = []
    for key, g in df.groupby(list(by), sort=False):
        lo, hi = bootstrap_ci(g["js"].to_numpy(), n_boot=n_boot)
        out.append({**dict(zip(by, key if isinstance(key, tuple) else (key,))),
                    "n": len(g), "js_mean": g.js.mean(), "js_ci_lo": lo, "js_ci_hi": hi,
                    "js_median": g.js.median(), "kl_mean": g.kl.mean(),
                    "kl_median": g.kl.median(), "overlap_mean": g.overlap.mean()})
    return pd.DataFrame(out)
