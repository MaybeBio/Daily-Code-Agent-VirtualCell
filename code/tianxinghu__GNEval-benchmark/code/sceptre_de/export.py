"""Shared export layer for the sceptre DE pipeline."""

import os
import re
import json
from dataclasses import dataclass
from typing import List

import numpy as np
import pandas as pd
import scanpy as sc
from anndata.utils import make_index_unique
from scipy.sparse import csr_matrix, csc_matrix, issparse
from scipy.io import mmwrite

DATA_DIR = "data"
N_TOP_HVG = 1000
MIN_CELLS = 20
P_MITO_THRESHOLD = 0.1
P_MITO_OVERRIDES = {
    "replogle_k562_essential": 0.2,
    "Schmidt2022_CRISPRa_Perturbseq": 0.25,
}


def p_mito_threshold_for(dataset) -> float:
    return P_MITO_OVERRIDES.get(dataset, P_MITO_THRESHOLD)
DEPTH_QUANTILE_RANGE = (0.01, 0.99)
NON_TARGETING = "non-targeting"
MAX_FORCE_TARGETS = 500
COARSEN_BATCH_TO_CONDITION = {"endothelial"}


@dataclass
class AdapterOutput:
    response_counts: csr_matrix      # cells x genes, raw integer counts
    gene_symbols: List[str]
    cell_ids: List[str]
    grna_counts: csr_matrix          # cells x grnas, integer (binary ok)
    grna_ids: List[str]
    grna_target: List[str]           # per grna_id; NON_TARGETING for controls
    moi: str                         # "low" | "high"


def _gene_variances(X):
    if issparse(X):
        mean = np.asarray(X.mean(axis=0)).ravel()
        mean_sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
        return mean_sq - mean ** 2
    return np.var(X, axis=0)


def hvg_adata_from_adapter(ao: "AdapterOutput", dataset=None):
    """GEARS-style AnnData from an AdapterOutput."""
    funnel = [("raw", int(ao.response_counts.shape[0]))]
    adata = sc.AnnData(X=ao.response_counts.astype(np.float32))
    symbols = np.asarray(ao.gene_symbols, dtype=str)
    adata.var["gene_name"] = symbols
    adata.var_names = symbols
    adata.obs_names = np.asarray(ao.cell_ids, dtype=str)
    dup_mask = np.asarray(pd.Index(symbols).duplicated(keep=False))
    if dup_mask.any():
        adata = adata[:, ~dup_mask].copy()
    # GEARS-style QC on raw counts
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.filter_cells(adata, min_genes=200)
    funnel.append(("filter_cells_min_genes_200", int(adata.n_obs)))
    counts = adata.X
    adata.obs["response_depth_user"] = np.asarray(counts.sum(axis=1)).ravel()
    adata.obs["detected_genes_user"] = np.asarray((counts > 0).sum(axis=1)).ravel()
    p_mito_thresh = p_mito_threshold_for(dataset)
    mt_mask = np.asarray(adata.var_names.str.match(r"(?i)^MT-"))
    if mt_mask.any():
        total = np.asarray(counts.sum(axis=1)).ravel()
        mt = np.asarray(counts[:, mt_mask].sum(axis=1)).ravel()
        p_mito = np.divide(mt, total, out=np.zeros_like(mt, dtype=np.float64), where=total > 0)
        adata.obs["p_mito"] = p_mito
        adata = adata[p_mito <= p_mito_thresh].copy()
    funnel.append((f"p_mito_le_{p_mito_thresh}", int(adata.n_obs)))
    keep_depth = np.ones(adata.n_obs, dtype=bool)
    for col in ("response_depth_user", "detected_genes_user"):
        v = adata.obs[col].to_numpy()
        lo, hi = np.quantile(v, DEPTH_QUANTILE_RANGE)
        keep_depth &= (v >= lo) & (v <= hi)
    adata = adata[keep_depth].copy()
    funnel.append((f"depth_quantile_clip_{DEPTH_QUANTILE_RANGE[0]}_{DEPTH_QUANTILE_RANGE[1]}",
                   int(adata.n_obs)))
    # normalise + log
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    # mean-corrected HVG (top-N by normalised dispersion), GEARS-style
    sc.pp.highly_variable_genes(adata, n_top_genes=N_TOP_HVG, flavor="seurat")
    targets = {t for t in ao.grna_target if t != NON_TARGETING}
    if len(targets) <= MAX_FORCE_TARGETS:
        forced = adata.var_names.isin(targets)
        adata.var["highly_variable"] = adata.var["highly_variable"].to_numpy() | np.asarray(forced)
    adata.uns["qc_funnel"] = funnel
    return adata


def top_hvg_symbols(ao: "AdapterOutput", n: int = N_TOP_HVG, dataset=None) -> List[str]:
    """GEARS-style top-HVG symbols (mean-corrected highly_variable_genes on QC'd data)."""
    adata = hvg_adata_from_adapter(ao, dataset)
    return [str(g) for g in adata.var_names[adata.var["highly_variable"].to_numpy()]]


def write_sceptre_input(dataset: str, ao: AdapterOutput) -> bool:
    outdir = os.path.join(DATA_DIR, dataset, "sceptre_input")
    os.makedirs(outdir, exist_ok=True)

    adata_hvg = hvg_adata_from_adapter(ao, dataset)   # GEARS-style QC + HVG flag; obs = post-QC cells
    hvg = [str(g) for g in adata_hvg.var_names[adata_hvg.var["highly_variable"].to_numpy()]]
    hvg_set = set(hvg)

    full_names = list(make_index_unique(pd.Index(np.asarray(ao.gene_symbols, dtype=str))))
    gene_index = {g: i for i, g in enumerate(full_names)}
    responses = [g for g in hvg if g in gene_index]
    if not responses:
        print(f"  [skip] {dataset}: no top-{N_TOP_HVG} HVGs found in raw gene symbols")
        return False

    # QC-surviving cells (post filter_cells) -> adapter cell indices
    cell_pos = {str(c): i for i, c in enumerate(ao.cell_ids)}
    qc_idx = np.array([cell_pos[str(c)] for c in adata_hvg.obs_names], dtype=int)

    grna_counts = ao.grna_counts.tocsr()[qc_idx].tocsc()
    target_arr = np.array(ao.grna_target)
    cells_per_target = {}
    for t in set(ao.grna_target):
        if t == NON_TARGETING:
            continue
        cols = np.where(target_arr == t)[0]
        sub = grna_counts[:, cols]
        n_cells = int((np.asarray(sub.sum(axis=1)).ravel() > 0).sum())
        cells_per_target[t] = n_cells

    regulators = sorted(
        t for t, nc in cells_per_target.items()
        if t in hvg_set and nc >= MIN_CELLS
    )
    if not regulators:
        print(f"  [skip] {dataset}: no testable regulators "
              f"(targets in top-{N_TOP_HVG} HVG with >= {MIN_CELLS} cells)")
        return False

    # ── response matrix (responses x cells), raw counts on the QC'd cells ─────
    resp_cols = [gene_index[g] for g in responses]
    resp_cells = ao.response_counts.tocsc()[:, resp_cols].tocsr()[qc_idx]   # QC cells x responses

    keep = np.asarray((resp_cells > 0).sum(axis=1)).ravel() > 0
    n_dropped = int((~keep).sum())
    if n_dropped:
        print(f"    dropping {n_dropped} cells with zero response-gene counts")
    resp_mat = resp_cells[keep].T.tocoo()                          # responses x cells

    # absolute adapter indices of the finally-kept cells (QC ∩ nonzero-response)
    final_idx = qc_idx[keep]

    # ── grna matrix (grnas x cells) ──────────────────────────────────────────
    grna_mat = ao.grna_counts.tocsr()[final_idx].T.tocoo()        # grnas x cells

    kept_cell_ids = [str(ao.cell_ids[i]) for i in final_idx]

    cov = pd.DataFrame({
        c: adata_hvg.obs[c].to_numpy()[keep]
        for c in ("response_depth_user", "detected_genes_user")
    })
    assert (cov > 0).all().all(), "non-positive depth covariate would break log() in the sceptre formula"

    batches = [c.split(":")[0] if ":" in c else "b0" for c in kept_cell_ids]
    if dataset in COARSEN_BATCH_TO_CONDITION:
        batches = [re.sub(r"_\d+$", "", b) for b in batches]
    n_batches = len(set(batches))
    if n_batches > 1:
        cov["batch"] = batches
    cov.to_csv(os.path.join(outdir, "cell_covariates.csv"), index=False)

    grna_tdf = pd.DataFrame({"grna_id": ao.grna_ids, "grna_target": ao.grna_target})
    discovery_pairs = pd.DataFrame(
        [(r, g) for r in regulators for g in responses],
        columns=["grna_target", "response_id"],
    )

    # ── write ────────────────────────────────────────────────────────────────
    mmwrite(os.path.join(outdir, "response_matrix.mtx"), resp_mat, field="integer")
    mmwrite(os.path.join(outdir, "grna_matrix.mtx"), grna_mat, field="integer")
    pd.Series(responses).to_csv(
        os.path.join(outdir, "response_ids.txt"), index=False, header=False)
    pd.Series(ao.grna_ids).to_csv(
        os.path.join(outdir, "grna_ids.txt"), index=False, header=False)
    pd.Series(kept_cell_ids).to_csv(
        os.path.join(outdir, "cell_ids.txt"), index=False, header=False)
    grna_tdf.to_csv(os.path.join(outdir, "grna_target_data_frame.csv"), index=False)
    discovery_pairs.to_csv(os.path.join(outdir, "discovery_pairs.csv"), index=False)
    funnel = list(adata_hvg.uns["qc_funnel"]) + [("nonzero_response_genes", len(kept_cell_ids))]
    pd.DataFrame(funnel, columns=["stage", "n_cells"]).to_csv(
        os.path.join(outdir, "qc_funnel.csv"), index=False)
    n_nt = int((target_arr == NON_TARGETING).sum())
    with open(os.path.join(outdir, "metadata.json"), "w") as f:
        json.dump({
            "dataset": dataset, "moi": ao.moi,
            "n_cells": len(kept_cell_ids), "n_responses": len(responses),
            "n_regulators": len(regulators), "n_grnas": len(ao.grna_ids),
            "n_nt_grnas": n_nt,
            "has_nt": n_nt > 0,
            "n_batches": n_batches,
        }, f, indent=2)

    print(f"  exported -> {outdir}")
    print(f"    cells={len(kept_cell_ids)} (of {len(ao.cell_ids)} raw)  responses={len(responses)}  "
          f"regulators={len(regulators)}  grnas={len(ao.grna_ids)} "
          f"(NT grnas={n_nt})  moi={ao.moi}")
    print(f"    discovery pairs={len(discovery_pairs):,}")
    return True
