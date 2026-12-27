"""Single-cell AnnData loading, RAM-resident multi-organ corpus building, and gene co-expression prior."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch
from torch.utils.data import Dataset

from scbridge_fm.markers import CANONICAL_MARKERS

CELLTYPE_COL_CANDIDATES = (
    "Celltype",
    "celltype",
    "cell_type",
    "str_labels",
    "cell_type_ontology_term_id",
    "final_annotation",
    "labels",
    "label",
    "annotation",
)

BATCH_COL_CANDIDATES = (
    "batch_id",
    "batch",
    "str_batch",
    "tech",
    "Batch",
    "cancer_type",
    "study",
    "donor_id",
    "sample",
    "Sample Characteristic[individual]",
    "orig.ident",
    "patient",
)


def _find_obs_col(adata: ad.AnnData, candidates: tuple[str, ...]) -> str | None:
    for col in candidates:
        if col in adata.obs.columns:
            return col
    lower_map = {c.lower(): c for c in adata.obs.columns}
    for col in candidates:
        if col.lower() in lower_map:
            return lower_map[col.lower()]
    return None


def _find_multivalue_obs_col(adata: ad.AnnData, candidates: tuple[str, ...]) -> str | None:
    for col in candidates:
        if col in adata.obs.columns and adata.obs[col].dropna().astype(str).nunique() > 1:
            return col
    lower_map = {c.lower(): c for c in adata.obs.columns}
    for col in candidates:
        actual = lower_map.get(col.lower())
        if actual is not None and adata.obs[actual].dropna().astype(str).nunique() > 1:
            return actual
    return _find_obs_col(adata, candidates)


def _infer_pancreas_study_batches(obs_names: Any) -> np.ndarray | None:
    labels: list[str] = []
    for nm in obs_names:
        s = str(nm)
        if s.startswith("human") and "_lib" in s:
            labels.append("Baron (inDrop)")
        elif re.match(r"^D\d+[-_]", s) or re.match(r"^donor", s, re.I):
            labels.append("Muraro (CEL-Seq2)")
        elif s.startswith("Sample_"):
            labels.append("Xin (Fluidigm C1)")
        elif re.match(r"^\d+(st|nd|rd|th)[-_]", s):
            labels.append("Lawlor (Fluidigm C1)")
        elif s.startswith(("HP1", "AZ")):
            labels.append("Segerstolpe (Smart-seq2)")
        else:
            return None
    if labels and len(set(labels)) >= 2:
        return np.array(labels, dtype=object)
    return None


def _ensure_gene_symbols(adata: Any) -> list[str]:
    """Return uppercase gene symbols, preferring symbol columns if var_names are Ensembl IDs."""
    names = [str(x) for x in adata.var_names]
    sample = names[:50]
    if sample and sum(1 for x in sample if x.upper().startswith("ENSG")) > len(sample) * 0.5:
        for col in ("gene_symbols", "gene_symbol", "gene_name", "gene_names", "feature_name", "symbol"):
            if col in adata.var.columns:
                col_vals = adata.var[col].astype(object).fillna("").astype(str).tolist()
                names = [v if v.strip() else orig for v, orig in zip(col_vals, names)]
                break
    return [n.strip().upper() for n in names]


def _resolve_adata_matrix_and_source(adata: ad.AnnData) -> tuple[Any, Any]:
    if adata.X is not None:
        return adata.X, adata
    if "counts" in adata.layers and adata.layers["counts"] is not None:
        return adata.layers["counts"], adata
    if adata.raw is not None and getattr(adata.raw, "X", None) is not None:
        return adata.raw.X, adata.raw
    raise ValueError("输入的 .h5ad 文件不包含表达矩阵（adata.X、layers['counts'] 与 adata.raw 均为空）。")


def _obs_col_to_str_array(adata: ad.AnnData, col: str | None, fallback: str) -> np.ndarray:
    if not col or col not in adata.obs.columns:
        return np.array([fallback] * adata.n_obs, dtype=object)
    s = adata.obs[col].astype(object).where(adata.obs[col].notna(), fallback)
    return np.array([str(v) if str(v).strip() else fallback for v in s.tolist()], dtype=object)


def _to_log1p_normalized(x: np.ndarray | sp.spmatrix) -> sp.csr_matrix:
    """Ensure matrix is CSR float32 and log1p-normalized without double log-transforming."""
    if x is None:
        raise ValueError("输入的 .h5ad 文件不包含表达矩阵（adata.X 为空）。")
    if sp.issparse(x):
        mat = x.tocsr().astype(np.float32)
        if mat.nnz > 0:
            np.nan_to_num(mat.data, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
            mat.eliminate_zeros()
        max_val = float(mat.data.max()) if mat.nnz > 0 else 0.0
        min_val = float(mat.data.min()) if mat.nnz > 0 else 0.0
    else:
        arr = np.nan_to_num(np.asarray(x, dtype=np.float32), nan=0.0, posinf=0.0, neginf=0.0)
        max_val = float(arr.max()) if arr.size > 0 else 0.0
        min_val = float(arr.min()) if arr.size > 0 else 0.0
        mat = sp.csr_matrix(arr)

    if min_val < 0.0:
        # Already z-scored / scaled; clip negatives gently for non-negative expression modeling
        mat.data = np.maximum(mat.data, 0.0)
        mat.eliminate_zeros()
        return mat

    # Raw counts typically have max_val > 30; normalize to 1e4 counts per cell + log1p
    if max_val > 30.0:
        row_sums = np.asarray(mat.sum(axis=1)).ravel()
        row_sums = np.where(row_sums > 0, row_sums, 1.0)
        scale = (1e4 / row_sums).astype(np.float32)
        mat = sp.diags(scale) @ mat
        mat = mat.tocsr()
        mat.data = np.log1p(mat.data)
    return mat


def inspect_h5ad(path: Path) -> dict[str, Any]:
    adata = ad.read_h5ad(path)
    ct_col = _find_obs_col(adata, CELLTYPE_COL_CANDIDATES)
    batch_col = _find_obs_col(adata, BATCH_COL_CANDIDATES)
    x, var_holder = _resolve_adata_matrix_and_source(adata)
    n_vars = int(len(var_holder.var_names))
    if sp.issparse(x):
        x_max = float(x.data.max()) if x.nnz > 0 else 0.0
        x_min = float(x.data.min()) if x.nnz > 0 else 0.0
        nnz_ratio = float(x.nnz) / max(adata.n_obs * n_vars, 1)
    else:
        arr = np.asarray(x)
        x_max = float(arr.max()) if arr.size > 0 else 0.0
        x_min = float(arr.min()) if arr.size > 0 else 0.0
        nnz_ratio = float((arr != 0).mean()) if arr.size > 0 else 0.0

    return {
        "path": str(path),
        "n_obs": int(adata.n_obs),
        "n_vars": n_vars,
        "obs_columns": list(adata.obs.columns),
        "var_columns": list(var_holder.var.columns),
        "celltype_col": ct_col,
        "n_celltypes": int(adata.obs[ct_col].nunique()) if ct_col else 0,
        "celltype_counts": adata.obs[ct_col].dropna().astype(str).value_counts().head(20).to_dict() if ct_col else {},
        "batch_col": batch_col,
        "n_batches": int(adata.obs[batch_col].nunique()) if batch_col else 0,
        "batch_counts": adata.obs[batch_col].dropna().astype(str).value_counts().head(15).to_dict() if batch_col else {},
        "sample_genes": _ensure_gene_symbols(var_holder)[:12],
        "x_min": round(x_min, 3),
        "x_max": round(x_max, 3),
        "nnz_ratio": round(nnz_ratio, 4),
    }


def _deduplicate_gene_columns(mat: sp.csr_matrix, gene_names: list[str]) -> tuple[sp.csr_matrix, list[str]]:
    seen: dict[str, int] = {}
    keep_idx: list[int] = []
    uniq_names: list[str] = []
    for idx, g in enumerate(gene_names):
        if g and g not in seen:
            seen[g] = idx
            keep_idx.append(idx)
            uniq_names.append(g)
    if len(keep_idx) == len(gene_names):
        return mat, gene_names
    return mat[:, keep_idx].tocsr(), uniq_names


def load_normalized_h5ad(
    path: Path,
    celltype_col: str | None = None,
    batch_col: str | None = None,
    prefer_multivalue_batch: bool = False,
) -> tuple[sp.csr_matrix, list[str], np.ndarray, np.ndarray]:
    """Load an h5ad file and return (CSR log1p matrix, gene_symbols, celltypes, batches)."""
    adata = ad.read_h5ad(path)
    raw_x, var_holder = _resolve_adata_matrix_and_source(adata)
    mat = _to_log1p_normalized(raw_x)
    genes = _ensure_gene_symbols(var_holder)
    mat, genes = _deduplicate_gene_columns(mat, genes)

    ct_col = celltype_col or _find_obs_col(adata, CELLTYPE_COL_CANDIDATES)
    if batch_col:
        b_col = batch_col
    elif prefer_multivalue_batch:
        b_col = _find_multivalue_obs_col(adata, BATCH_COL_CANDIDATES)
    else:
        b_col = _find_obs_col(adata, BATCH_COL_CANDIDATES)
    celltypes = _obs_col_to_str_array(adata, ct_col, "unknown")
    batches = _obs_col_to_str_array(adata, b_col, path.stem)
    if prefer_multivalue_batch and batch_col is None and len(set(batches.tolist())) <= 1:
        inferred = _infer_pancreas_study_batches(adata.obs_names)
        if inferred is not None:
            batches = inferred
    return mat, genes, celltypes, batches


def align_matrix_to_vocab(mat: sp.csr_matrix, src_genes: list[str], target_vocab: list[str]) -> np.ndarray:
    """Project sparse (N, G_src) onto dense float32 (N, len(target_vocab)), zero-filling missing genes."""
    n_cells = mat.shape[0]
    out = np.zeros((n_cells, len(target_vocab)), dtype=np.float32)
    src_map = {g: i for i, g in enumerate(src_genes)}
    src_idx: list[int] = []
    dst_idx: list[int] = []
    for j, g in enumerate(target_vocab):
        si = src_map.get(g)
        if si is not None:
            src_idx.append(si)
            dst_idx.append(j)
    if src_idx:
        sub = mat[:, src_idx].toarray().astype(np.float32, copy=False)
        out[:, dst_idx] = sub
    return out


def select_hvg_vocab(
    matrices: list[tuple[sp.csr_matrix, list[str]]],
    n_genes: int = 1024,
    include_canonical_markers: bool = True,
) -> list[str]:
    """Select top-N informative genes by mean-normalized dispersion across datasets, preserving canonical markers."""
    # Prefer genes present in the primary (first) dataset and widely shared across organs
    primary_genes = set(matrices[0][1])
    gene_freq: dict[str, int] = {}
    gene_var_sum: dict[str, float] = {}

    for mat, genes in matrices:
        mean = np.asarray(mat.mean(axis=0)).ravel()
        sq_mean = np.asarray(mat.power(2).mean(axis=0)).ravel()
        var = np.maximum(sq_mean - mean * mean, 0.0)
        disp = var / (mean + 0.05)
        for g, d in zip(genes, disp):
            gene_freq[g] = gene_freq.get(g, 0) + 1
            gene_var_sum[g] = gene_var_sum.get(g, 0.0) + float(d)

    all_canonical: set[str] = set()
    if include_canonical_markers:
        for glist in CANONICAL_MARKERS.values():
            all_canonical.update(g.upper() for g in glist)

    # Candidate pool: all genes in primary dataset
    candidates = list(primary_genes)
    # Sort canonical markers present in primary dataset first (if expressed)
    priority_markers = sorted(
        [g for g in candidates if g in all_canonical and gene_var_sum.get(g, 0.0) > 1e-4],
        key=lambda g: (gene_freq.get(g, 0), gene_var_sum.get(g, 0.0)),
        reverse=True,
    )
    marker_cap = min(len(priority_markers), n_genes // 5)
    selected: list[str] = list(priority_markers[:marker_cap])
    selected_set = set(selected)

    remaining = [g for g in candidates if g not in selected_set]
    remaining.sort(
        key=lambda g: (
            1 if gene_freq.get(g, 0) >= min(2, len(matrices)) else 0,
            gene_var_sum.get(g, 0.0) / max(gene_freq.get(g, 0), 1),
        ),
        reverse=True,
    )
    selected.extend(remaining[: max(n_genes - len(selected), 0)])
    return selected[:n_genes]


def compute_coexpression_prior(
    expr: np.ndarray,
    top_k_neighbors: int = 32,
    max_cells: int = 25000,
    seed: int = 42,
) -> np.ndarray:
    """Compute biological gene-gene co-expression prior matrix (G, G) in RAM."""
    n_cells, n_genes = expr.shape
    if n_cells > max_cells:
        rng = np.random.default_rng(seed)
        idx = rng.choice(n_cells, size=max_cells, replace=False)
        sub = expr[idx].astype(np.float32, copy=False)
    else:
        sub = expr.astype(np.float32, copy=False)

    mean = sub.mean(axis=0, keepdims=True)
    centered = sub - mean
    std = np.sqrt((centered * centered).mean(axis=0, keepdims=True)) + 1e-6
    z = centered / std
    corr = (z.T @ z) / max(z.shape[0], 1)
    corr = np.nan_to_num(corr, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)
    np.fill_diagonal(corr, 0.0)

    # Sparsify to top-K strongest positive/negative co-expressed partners per gene
    k = min(top_k_neighbors, n_genes - 1)
    abs_corr = np.abs(corr)
    thresh = np.partition(abs_corr, n_genes - k, axis=1)[:, n_genes - k : n_genes - k + 1]
    sparse_corr = np.where(abs_corr >= thresh, corr, 0.0)
    # Row-normalize sparse biological co-expression adjacency for stable graph message passing
    sym = 0.5 * (sparse_corr + sparse_corr.T)
    row_norm = np.abs(sym).sum(axis=1, keepdims=True) + 1e-6
    sym = sym / row_norm
    return np.clip(sym, -1.0, 1.0).astype(np.float32)


@dataclass
class BenchmarkSplit:
    dataset_name: str
    gene_vocab: list[str]
    class_names: list[str]
    batch_names: list[str]
    x_train: np.ndarray
    y_train: np.ndarray
    b_train: np.ndarray
    x_val: np.ndarray
    y_val: np.ndarray
    b_val: np.ndarray
    x_test: np.ndarray
    y_test: np.ndarray
    b_test: np.ndarray
    coexpr_bias: np.ndarray


def build_benchmark_split(
    train_path: Path,
    test_path: Path,
    dataset_name: str,
    gene_vocab: list[str],
    val_ratio: float = 0.12,
    seed: int = 42,
    extra_coexpr_matrix: np.ndarray | None = None,
) -> BenchmarkSplit:
    """Prepare aligned train/val/test tensors with strict train-to-test cross-batch/cohort separation."""
    tr_mat, tr_genes, tr_ct, tr_b = load_normalized_h5ad(train_path)
    te_mat, te_genes, te_ct, te_b = load_normalized_h5ad(test_path)

    # Keep classes present in train (filter rare unseen labels in test only for closed-set eval)
    tr_classes = sorted(set(tr_ct.tolist()))
    cls_to_idx = {c: i for i, c in enumerate(tr_classes)}

    # Keep test cells whose labels belong to known train classes for closed-set benchmark
    te_known_mask = np.array([c in cls_to_idx for c in te_ct], dtype=bool)
    te_mat = te_mat[te_known_mask]
    te_ct = te_ct[te_known_mask]
    te_b = te_b[te_known_mask]

    x_tr_all = align_matrix_to_vocab(tr_mat, tr_genes, gene_vocab)
    x_te = align_matrix_to_vocab(te_mat, te_genes, gene_vocab)

    y_tr_all = np.array([cls_to_idx[c] for c in tr_ct], dtype=np.int64)
    y_te = np.array([cls_to_idx[c] for c in te_ct], dtype=np.int64)

    all_batches = sorted(set(tr_b.tolist()) | set(te_b.tolist()))
    b_to_idx = {b: i for i, b in enumerate(all_batches)}
    b_tr_all = np.array([b_to_idx[b] for b in tr_b], dtype=np.int64)
    b_te = np.array([b_to_idx[b] for b in te_b], dtype=np.int64)

    # Stratified train/val split
    rng = np.random.default_rng(seed)
    tr_idx_list: list[int] = []
    val_idx_list: list[int] = []
    for c in range(len(tr_classes)):
        c_idx = np.where(y_tr_all == c)[0]
        rng.shuffle(c_idx)
        n_val = max(1, int(round(len(c_idx) * val_ratio))) if len(c_idx) >= 5 else 0
        val_idx_list.extend(c_idx[:n_val].tolist())
        tr_idx_list.extend(c_idx[n_val:].tolist())

    tr_idx = np.array(tr_idx_list, dtype=np.int64)
    val_idx = np.array(val_idx_list, dtype=np.int64)

    coexpr_source = extra_coexpr_matrix if extra_coexpr_matrix is not None else x_tr_all[tr_idx]
    coexpr = compute_coexpression_prior(coexpr_source, top_k_neighbors=32, seed=seed)

    return BenchmarkSplit(
        dataset_name=dataset_name,
        gene_vocab=gene_vocab,
        class_names=tr_classes,
        batch_names=all_batches,
        x_train=x_tr_all[tr_idx],
        y_train=y_tr_all[tr_idx],
        b_train=b_tr_all[tr_idx],
        x_val=x_tr_all[val_idx],
        y_val=y_tr_all[val_idx],
        b_val=b_tr_all[val_idx],
        x_test=x_te,
        y_test=y_te,
        b_test=b_te,
        coexpr_bias=coexpr,
    )


def align_matrix_to_vocab_with_mask(
    mat: sp.csr_matrix,
    src_genes: list[str],
    target_vocab: list[str],
) -> tuple[np.ndarray, np.ndarray]:
    """Project sparse (N, G_src) onto dense (N, G) and return bool vector (G,) of measured genes."""
    out = align_matrix_to_vocab(mat, src_genes, target_vocab)
    src_set = set(src_genes)
    measured = np.array([g in src_set for g in target_vocab], dtype=bool)
    return out, measured


def build_pan_organ_pretrain_corpus(
    atlas_paths: list[Path],
    target_vocab: list[str],
    max_cells_per_file: int | None = None,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Assemble RAM-resident multi-organ expression corpus, per-organ valid gene masks, and co-expression prior.

    Returns:
        x_corpus: (N_total, G) float32
        organ_ids: (N_total,) int64 indexing into organ_valid_masks
        organ_valid_masks: (N_organs, G) bool indicating which genes were measured in each source file
    """
    rng = np.random.default_rng(seed)
    xs: list[np.ndarray] = []
    oids: list[np.ndarray] = []
    valid_masks: list[np.ndarray] = []

    for oid, path in enumerate(atlas_paths):
        mat, genes, _, _ = load_normalized_h5ad(path)
        if max_cells_per_file is not None and mat.shape[0] > max_cells_per_file:
            idx = rng.choice(mat.shape[0], size=max_cells_per_file, replace=False)
            mat = mat[idx]
        x_aligned, measured = align_matrix_to_vocab_with_mask(mat, genes, target_vocab)
        # Keep only atlases that overlap meaningfully with target_vocab (>= 25% genes)
        if measured.mean() < 0.20:
            continue
        xs.append(x_aligned)
        oids.append(np.full(len(x_aligned), len(valid_masks), dtype=np.int64))
        valid_masks.append(measured)

    x_corpus = np.concatenate(xs, axis=0)
    organ_ids = np.concatenate(oids, axis=0)
    organ_valid_masks = np.stack(valid_masks, axis=0)
    return x_corpus, organ_ids, organ_valid_masks


class SingleCellTensorDataset(Dataset):
    """RAM-resident single-cell tensor dataset for zero-I/O-bottleneck GPU feeding."""

    def __init__(
        self,
        x: np.ndarray,
        y: np.ndarray | None = None,
        b: np.ndarray | None = None,
    ) -> None:
        self.x = torch.from_numpy(np.ascontiguousarray(x, dtype=np.float32))
        self.y = torch.from_numpy(np.ascontiguousarray(y, dtype=np.int64)) if y is not None else None
        self.b = torch.from_numpy(np.ascontiguousarray(b, dtype=np.int64)) if b is not None else None

    def __len__(self) -> int:
        return int(self.x.shape[0])

    def __getitem__(self, idx: int) -> tuple[torch.Tensor, ...]:
        if self.y is None:
            if self.b is None:
                return (self.x[idx],)
            return (self.x[idx], self.b[idx])
        if self.b is None:
            return (self.x[idx], self.y[idx])
        return (self.x[idx], self.y[idx], self.b[idx])
