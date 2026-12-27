#!/usr/bin/env python3
"""Shared exact v1.0.0 harmonization, lineage assignment, Ensembl mapping, and QC verification."""
from __future__ import annotations

import json
import pickle
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse, stats

BROAD_LINEAGES = ["T_NK", "B_cell", "Plasma", "Myeloid", "Non_immune"]
IMMUNE_LINEAGES = {"T_NK", "B_cell", "Plasma", "Myeloid"}


def load_signatures(ref_dir: Path) -> dict:
    with open(ref_dir / "data" / "signatures.json") as f:
        return json.load(f)


def harmonize_gene_matrix(
    X: sparse.csr_matrix,
    genes: List[str],
    gene_aliases: Dict[str, str],
) -> Tuple[sparse.csr_matrix, List[str]]:
    """Map HGNC aliases verbatim from v1.0.0 signatures.json, summing duplicate symbols."""
    mapped = [gene_aliases.get(str(g).strip(), str(g).strip()) for g in genes]
    # Fast path if already unique
    if len(set(mapped)) == len(mapped):
        return X.tocsr(), mapped

    # Build sparse indicator matrix G (n_old x n_new) and multiply X @ G to sum duplicates
    uniq: List[str] = []
    g2new: Dict[str, int] = {}
    rows, cols = [], []
    for old_i, g in enumerate(mapped):
        if g not in g2new:
            g2new[g] = len(uniq)
            uniq.append(g)
        rows.append(old_i)
        cols.append(g2new[g])
    G = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.float32), (rows, cols)),
        shape=(len(mapped), len(uniq)),
    )
    X_new = (X.tocsr().astype(np.float32) @ G).tocsr()
    return X_new, uniq


def assign_broad_lineages(
    X_raw: sparse.csr_matrix,
    genes: List[str],
    lineage_markers: Dict[str, List[str]],
    threshold: float = 0.15,
) -> np.ndarray:
    """Exact v1.0.0 broad lineage assignment via mean log1p(CP10k) marker panels (threshold >= 0.15)."""
    X = X_raw.tocsr()
    g2i = {g: i for i, g in enumerate(genes)}
    lib = np.asarray(X.sum(axis=1)).ravel().astype(np.float64)
    scale = 1e4 / np.maximum(lib, 1e-12)

    n_cells = X.shape[0]
    scores = np.full((n_cells, len(BROAD_LINEAGES)), -1.0, dtype=np.float32)
    for li, lin in enumerate(BROAD_LINEAGES):
        idxs = [g2i[g] for g in lineage_markers[lin] if g in g2i]
        if not idxs:
            continue
        sub = X[:, idxs].toarray().astype(np.float64)
        sub = np.log1p(sub * scale[:, None])
        scores[:, li] = sub.mean(axis=1).astype(np.float32)

    best_idx = scores.argmax(axis=1)
    best_val = scores[np.arange(n_cells), best_idx]
    labels = np.array([BROAD_LINEAGES[i] for i in best_idx], dtype=object)
    labels[best_val < threshold] = "Unassigned"
    return labels


def load_geneformer_symbol_to_ensembl(gf_dir: Path) -> Dict[str, str]:
    """Load official Geneformer V2 gene_name_id_dict_gc104M.pkl (symbol -> ENSG)."""
    p = gf_dir / "geneformer" / "gene_name_id_dict_gc104M.pkl"
    if not p.exists():
        return {}
    with open(p, "rb") as f:
        d = pickle.load(f)
    out = {str(k).strip(): str(v).strip() for k, v in d.items() if str(v).startswith("ENSG")}
    # Ensure canonical IO markers are always mapped accurately
    out.setdefault("CXCL13", "ENSG00000156234")
    out.setdefault("CD274", "ENSG00000120217")
    out.setdefault("IFNG", "ENSG00000111537")
    out.setdefault("CD8A", "ENSG00000153563")
    out.setdefault("PDCD1", "ENSG00000188389")
    out.setdefault("MS4A1", "ENSG00000156738")
    return out


def compute_cxcl13_auroc(X_raw: sparse.csr_matrix, genes: List[str], patients: np.ndarray, y_map: Dict[str, int]) -> Tuple[float, Dict[str, float]]:
    """Compute exact v1.0.0 donor pseudobulk log1p(CP10k) CXCL13 AUROC."""
    g2i = {g: i for i, g in enumerate(genes)}
    if "CXCL13" not in g2i:
        return float("nan"), {}
    cx_i = g2i["CXCL13"]
    X = X_raw.tocsr()
    donors = sorted(y_map.keys())
    vals, ys = [], []
    per_donor = {}
    for d in donors:
        mask = (patients == d)
        if not np.any(mask):
            continue
        sub = X[mask]
        tot = float(sub.sum())
        cx = float(sub[:, cx_i].sum())
        v = float(np.log1p(cx / max(tot, 1e-12) * 1e4))
        vals.append(v)
        ys.append(int(y_map[d]))
        per_donor[d] = v
    y = np.asarray(ys, dtype=int)
    s = np.asarray(vals, dtype=np.float64)
    n1 = int((y == 1).sum())
    n0 = int((y == 0).sum())
    if n1 == 0 or n0 == 0:
        return float("nan"), per_donor
    ranks = stats.rankdata(s)
    auc = float((ranks[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))
    return auc, per_donor


def save_harmonized_h5ad(
    out_path: Path,
    X_raw: sparse.csr_matrix,
    genes: List[str],
    obs: pd.DataFrame,
    sym2ens: Dict[str, str],
    matrix_type: str = "raw_integer_umi",
) -> dict:
    """Save clean harmonized AnnData with raw integer counts in .X and ensembl_id in .var."""
    var = pd.DataFrame(index=pd.Index(genes, name="gene_symbol"))
    var["gene_symbol"] = genes
    var["ensembl_id"] = [sym2ens.get(g, "") for g in genes]
    n_mapped = int((var["ensembl_id"] != "").sum())
    adata = ad.AnnData(X=X_raw.tocsr().astype(np.float32), obs=obs.copy(), var=var)
    adata.uns["matrix_type"] = matrix_type
    out_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out_path)
    return {
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "n_ensembl_mapped": n_mapped,
        "ensembl_frac": round(n_mapped / max(len(genes), 1), 4),
        "cxcl13_present": bool("CXCL13" in var.index),
        "cxcl13_ensembl": sym2ens.get("CXCL13", ""),
    }
