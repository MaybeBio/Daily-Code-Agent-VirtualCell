"""Few-shot evaluation with the paper's protocol.

A task is a labelled reference (support pool) and an unlabelled query from another study, donor or species. For each
support budget B (labelled cells per class) and draw, B reference cells per class are sampled, up to ``max_query``
query cells are sampled at their natural class frequencies, every model predicts the query cells, and the score is the
balanced accuracy (mean recall over classes).

Inputs follow the paper: CellPFN reads raw counts of all genes measured in both arms (count mode; log1p-CP10k values
only when no counts exist, processed mode). Tabular models read log1p-CP10k values of 2,000 highly variable genes
selected on the support cells only.
"""
from __future__ import annotations

import hashlib
import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

HVG_GENES = 2000
HVG_MEAN_BINS = 20


# ----------------------------------------------------------------------------------------------------------------------
# Expression views (numerics identical to the paper's evaluation)

def log1p_cp10k(values, *, source: str = "counts"):
    """log1p(counts per 10,000) as a float32 CSR matrix; ``source="processed"`` passes log values through."""
    from scipy import sparse

    matrix = sparse.csr_matrix(values, dtype=np.float32).copy()
    if not np.isfinite(matrix.data).all() or np.any(matrix.data < 0):
        raise ValueError("expression must be finite and non-negative")
    if source == "counts":
        if not np.equal(matrix.data, np.floor(matrix.data)).all():
            raise ValueError("count input contains non-integer values")
        row_sums = np.asarray(matrix.sum(axis=1), dtype=np.float64).ravel()
        scale = np.zeros_like(row_sums, dtype=np.float32)
        positive = row_sums > 0
        scale[positive] = np.asarray(10_000.0 / row_sums[positive], dtype=np.float32)
        matrix.data *= np.repeat(scale, np.diff(matrix.indptr))
        np.log1p(matrix.data, out=matrix.data)
    elif source != "processed":
        raise ValueError(f"unknown expression source {source!r}")
    matrix.eliminate_zeros()
    return matrix


def _column_digest(columns, gene: int) -> bytes:
    start, stop = int(columns.indptr[gene]), int(columns.indptr[gene + 1])
    digest = hashlib.sha256()
    digest.update(np.asarray(stop - start, dtype="<u8").tobytes())
    digest.update(np.asarray(columns.indices[start:stop], dtype="<i8").tobytes())
    digest.update(np.asarray(columns.data[start:stop], dtype="<f4").tobytes())
    return digest.digest()


def select_hvg(support_log, n_top: int = HVG_GENES, mean_bins: int = HVG_MEAN_BINS) -> np.ndarray:
    """Seurat-flavour dispersion ranking on the support cells only (exactly ``min(n_top, eligible)`` genes).

    Same statistics as scanpy's ``flavor="seurat"``; ties at the cutoff are broken by a digest of each gene's support
    values, so the selection does not depend on gene order.
    """
    import pandas as pd
    from scipy import sparse

    support = sparse.csr_matrix(support_log, dtype=np.float64)
    if support.shape[0] < 2:
        raise ValueError("highly variable genes need at least two support cells")
    linear = support.copy()
    np.expm1(linear.data, out=linear.data)
    rows = support.shape[0]
    mean = np.asarray(linear.mean(axis=0), dtype=np.float64).ravel()
    second = np.asarray(linear.multiply(linear).sum(axis=0), dtype=np.float64).ravel() / rows
    variance = np.maximum(second - mean * mean, 0.0) * rows / (rows - 1)
    dispersion = variance / np.where(mean == 0.0, 1e-12, mean)
    dispersion[dispersion == 0.0] = np.nan
    frame = pd.DataFrame({"mean": np.log1p(mean), "dispersion": np.log(dispersion)})
    frame["bin"] = pd.cut(frame["mean"], bins=mean_bins)
    grouped = frame.groupby("bin", observed=False)["dispersion"]
    bin_mean, bin_std = grouped.mean(), grouped.std(ddof=1)
    single = bin_std.isnull()
    bin_std[single] = bin_mean[single]
    bin_mean[single] = 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        normalized = ((frame["dispersion"].to_numpy() - bin_mean.loc[frame["bin"]].to_numpy())
                      / bin_std.loc[frame["bin"]].to_numpy())
    eligible = np.flatnonzero(np.isfinite(normalized))
    if eligible.size < 1:
        raise ValueError("no variable genes in the support cells")
    columns = sparse.csc_matrix(support_log, dtype=np.float32)
    columns.sort_indices()
    order = sorted(eligible.tolist(), key=lambda g: (-float(normalized[g]), _column_digest(columns, g)))
    return np.asarray(order[: min(int(n_top), len(order))], dtype=np.int64)


def dense_columns(matrix, columns: np.ndarray, batch: int = 4096) -> np.ndarray:
    from scipy import sparse

    values = sparse.csr_matrix(matrix)
    pieces = [values[start:start + batch][:, columns].toarray() for start in range(0, values.shape[0], batch)]
    return np.ascontiguousarray(np.concatenate(pieces, axis=0), dtype=np.float32)


def balanced_accuracy(y_true: Sequence, y_pred: Sequence) -> float:
    """Mean recall over the classes present in ``y_true``."""
    y_true, y_pred = np.asarray(y_true), np.asarray(y_pred)
    return float(np.mean([np.mean(y_pred[y_true == c] == c) for c in np.unique(y_true)]))


# ----------------------------------------------------------------------------------------------------------------------
# Cases

@dataclass
class Case:
    budget: int
    draw: int
    classes: list
    support: np.ndarray  # row indices into the reference
    query: np.ndarray    # row indices into the query


def _rng(seed: int, *keys: int) -> np.random.Generator:
    return np.random.default_rng(np.random.SeedSequence([int(seed), *[int(k) for k in keys]]))


def sample_cases(reference_labels, query_labels, budgets=(1, 10, 100), draws: int = 5, max_query: int = 1000,
                 seed: int = 0, min_classes: int = 2, classes: Sequence | None = None) -> list[Case]:
    """Support and query cells per budget and draw.

    Classes: ``classes`` if given, else every label with at least B reference cells and at least one query cell.
    Support: B cells per class without replacement. Query: every query cell of these classes, or ``max_query`` of them
    at natural class frequencies. A budget is skipped when fewer than ``min_classes`` classes qualify.
    """
    reference_labels = np.asarray(reference_labels, dtype=object)
    query_labels = np.asarray(query_labels, dtype=object)
    ref_counts = {c: int(n) for c, n in zip(*np.unique(reference_labels, return_counts=True))}
    query_present = set(np.unique(query_labels).tolist())
    allowed = None if classes is None else {str(c) for c in classes}
    cases = []
    for budget in budgets:
        classes_b = sorted(c for c, n in ref_counts.items() if n >= budget and c in query_present
                           and (allowed is None or c in allowed))
        if allowed is not None and len(classes_b) < len(allowed):
            continue  # a fixed class set needs every class at this budget
        classes = classes_b
        if len(classes) < min_classes:
            continue
        query_pool = np.flatnonzero(np.isin(query_labels, classes))
        for draw in range(draws):
            rng = _rng(seed, budget, draw)
            support = np.concatenate([rng.choice(np.flatnonzero(reference_labels == c), budget, replace=False)
                                      for c in classes])
            qrng = _rng(seed, budget, draw, 1)
            query = (np.sort(qrng.choice(query_pool, max_query, replace=False)) if len(query_pool) > max_query
                     else query_pool)
            cases.append(Case(int(budget), draw, classes, support, query))
    return cases


# ----------------------------------------------------------------------------------------------------------------------
# Data

@dataclass
class Arm:
    matrix: Any           # cells x genes (CSR), counts or log1p-CP10k values
    source: str           # "counts" or "processed"
    labels: np.ndarray
    genes: np.ndarray


def read_arm(path, label_key: str | None, layer: str | None = "auto", gene_key: str | None = None,
             obs_filter: dict | None = None, label_map: dict | None = None) -> Arm:
    """Read an .h5ad file. ``layer``: "auto" (raw.X if present, else X), "X", "raw" or a layer name.
    ``label_map`` renames labels (e.g. a subtype to its parent class)."""
    import anndata as ad
    from scipy import sparse

    adata = ad.read_h5ad(path)
    if obs_filter:
        keep = np.ones(adata.n_obs, dtype=bool)
        for key, value in obs_filter.items():
            values = value if isinstance(value, (list, tuple)) else [value]
            keep &= adata.obs[key].astype(str).isin([str(v) for v in values]).to_numpy()
        adata = adata[keep].copy()
    if layer == "auto":
        layer = "raw" if adata.raw is not None else "X"
    if layer == "raw":
        matrix, var = adata.raw.X, adata.raw.var
    elif layer == "X":
        matrix, var = adata.X, adata.var
    else:
        matrix, var = adata.layers[layer], adata.var
    matrix = sparse.csr_matrix(matrix, dtype=np.float32)
    integer = bool(np.equal(matrix.data, np.floor(matrix.data)).all())
    genes = np.asarray(var[gene_key] if gene_key else var.index, dtype=str)
    labels = np.asarray(adata.obs[label_key].astype(str)) if label_key else np.full(adata.n_obs, "", dtype=object)
    if label_map:
        labels = np.asarray([label_map.get(label, label) for label in labels], dtype=object)
    return Arm(matrix, "counts" if integer else "processed", labels, genes)


def shared_genes(reference: Arm, query: Arm) -> tuple[np.ndarray, np.ndarray]:
    """Column indices of the genes measured in both arms, in the reference's order."""
    position = {g: i for i, g in enumerate(query.genes)}
    ref_idx = np.array([i for i, g in enumerate(reference.genes) if g in position], dtype=np.int64)
    if ref_idx.size == 0:
        raise ValueError("reference and query share no genes; set gene_key to a common identifier column")
    return ref_idx, np.array([position[reference.genes[i]] for i in ref_idx], dtype=np.int64)


# ----------------------------------------------------------------------------------------------------------------------
# Models

class _CellPFN:
    def __init__(self, weights, device=None, query_batch_size: int = 32, **_):
        import torch

        from scpfn.model import load_checkpoint

        self.device = device or ("cuda" if torch.cuda.is_available() else "cpu")
        self.model = load_checkpoint(weights, device=self.device)
        self.query_batch_size = int(query_batch_size)

    def predict(self, support_x, support_y, query_x, source):
        from scpfn.classifier import CellPFNClassifier

        mode = "count" if source == "counts" else "processed"
        clf = CellPFNClassifier(self.model, device=self.device, observation_mode=mode,
                                query_batch_size=self.query_batch_size)
        return clf.fit(support_x, support_y).predict(query_x)


def _tabular(kind):
    def build(weights, device=None, **options):
        if kind == "tabicl":
            from scpfn.adapt.tabicl import TabICLPredictor as Predictor
        else:
            from scpfn.adapt.kumo import KumoPredictor as Predictor
        model = Predictor(weights, device=device, **options)

        class _Wrapped:
            def predict(self, support_x, support_y, query_x, source):
                support_log = log1p_cp10k(support_x, source=source)
                query_log = log1p_cp10k(query_x, source=source)
                genes = select_hvg(support_log)
                return model.predict(dense_columns(support_log, genes), np.asarray(support_y),
                                     dense_columns(query_log, genes))
        return _Wrapped()
    return build


MODEL_KINDS = {"cellpfn": _CellPFN, "tabicl": _tabular("tabicl"), "kumo": _tabular("kumo")}


# ----------------------------------------------------------------------------------------------------------------------
# Runner

def evaluate(config: dict) -> list[dict]:
    """Run every model on every case of the configured task; return one row per model, budget and draw."""
    label_map = config.get("label_map")
    reference = read_arm(config["reference"], config["label_key"], config.get("layer", "auto"),
                         config.get("gene_key"), config.get("reference_filter"), label_map)
    query = read_arm(config["query"], config.get("query_label_key", config["label_key"]), config.get("layer", "auto"),
                     config.get("gene_key"), config.get("query_filter"), label_map)
    if reference.source != query.source:
        raise ValueError("reference and query must both be counts or both be processed values")
    ref_cols, query_cols = shared_genes(reference, query)
    cases = sample_cases(reference.labels, query.labels, config.get("budgets", (1, 10, 100)),
                         int(config.get("draws", 5)), int(config.get("max_query", 1000)), int(config.get("seed", 0)),
                         classes=config.get("classes"))
    rows = []
    for spec in config["models"]:
        options = {k: v for k, v in spec.items() if k not in ("name", "kind")}
        model = MODEL_KINDS[spec["kind"]](**options)
        for case in cases:
            support_x = reference.matrix[case.support][:, ref_cols]
            query_x = query.matrix[case.query][:, query_cols]
            support_y = reference.labels[case.support]
            prediction = np.asarray(model.predict(support_x, support_y, query_x, reference.source))
            rows.append({"model": spec["name"], "budget": case.budget, "draw": case.draw,
                         "classes": len(case.classes), "support_cells": len(case.support),
                         "query_cells": len(case.query), "genes": len(ref_cols),
                         "balanced_accuracy": balanced_accuracy(query.labels[case.query], prediction)})
    return rows


def summarize(rows: list[dict]) -> list[dict]:
    """Mean and standard deviation of the balanced accuracy over draws, per model and budget."""
    out = {}
    for row in rows:
        out.setdefault((row["model"], row["budget"]), []).append(row["balanced_accuracy"])
    return [{"model": m, "budget": b, "draws": len(v), "mean": float(np.mean(v)),
             "sd": float(np.std(v, ddof=1)) if len(v) > 1 else math.nan} for (m, b), v in out.items()]


def write_rows(rows: list[dict], path) -> None:
    import csv

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
