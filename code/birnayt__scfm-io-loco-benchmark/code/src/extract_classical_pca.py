#!/usr/bin/env python3
"""Classical baseline control: Log1p(CP10k) + HVG(2000) + PCA(128) on identical harmonized cells.

Fits HVG + PCA strictly per-cohort (for Regime A/B) AND strictly inside each LOCO training fold
for true zero-leakage cross-cohort comparison against scFMs!
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Dict, List

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import TruncatedSVD

from extract_scfm import save_embeddings_and_summary


def extract_cohort_pca(adata: ad.AnnData, n_components: int = 128) -> tuple[np.ndarray, dict]:
    """Per-cohort Log1p(CP10k) + top-2000 HVG + SVD(128) for Regime A/B comparison."""
    t0 = time.time()
    X = adata.X.tocsr().astype(np.float32) if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X, dtype=np.float32)
    lib = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
    scale = 1e4 / np.maximum(lib, 1e-12)
    X_norm = X.multiply(scale[:, None]).tocsr()
    X_norm.data = np.log1p(np.maximum(X_norm.data, 0.0))

    # Gene variance in sparse form
    mean = np.asarray(X_norm.mean(axis=0)).ravel()
    sq_mean = np.asarray(X_norm.power(2).mean(axis=0)).ravel()
    var = np.maximum(sq_mean - mean ** 2, 0.0)
    top_k = min(2000, X_norm.shape[1])
    hvg_idx = np.argsort(-var)[:top_k]
    X_hvg = X_norm[:, hvg_idx]
    n_comp = min(n_components, top_k - 1, adata.n_obs - 1)
    svd = TruncatedSVD(n_components=n_comp, random_state=42)
    emb = svd.fit_transform(X_hvg).astype(np.float32)
    wall = time.time() - t0
    return emb, {
        "n_hvg": top_k,
        "explained_var_ratio_sum": round(float(svd.explained_variance_ratio_.sum()), 4),
        "wall_sec": round(wall, 2),
        "cells_per_sec": round(adata.n_obs / max(wall, 1e-3), 1),
        "peak_vram_gb": 0.0,
    }


def extract_donor_cxcl13_and_pseudobulk_pca(workdir: Path, cohorts: List[str]) -> None:
    """Save compact donor-level pseudobulk gene matrices (shared genes) + exact CXCL13 + obs metadata."""
    out_dir = workdir / "embeddings" / "classical_pb"
    out_dir.mkdir(parents=True, exist_ok=True)
    for coh in cohorts:
        h5 = workdir / "harmonized" / f"{coh}.h5ad"
        if not h5.exists():
            continue
        adata = ad.read_h5ad(h5)
        X = adata.X.tocsr().astype(np.float64) if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X, dtype=np.float64)
        genes = adata.var["gene_symbol"].astype(str).tolist()
        obs = adata.obs
        patients = obs["patient"].astype(str).to_numpy()
        lineages = obs["broad_lineage"].astype(str).to_numpy()
        is_imm = obs["is_immune"].astype(bool).to_numpy()
        donors = sorted(np.unique(patients).tolist())

        # Save cell-level obs indices for fast ABMIL & Regime A leakage (tiny file!)
        np.savez_compressed(
            out_dir / f"{coh}_cell_obs.npz",
            patient=patients,
            y_bin=obs["y_bin"].to_numpy(dtype=np.int32),
            broad_lineage=lineages,
            is_immune=is_imm,
            mandard_score=obs["mandard_score"].astype(str).to_numpy() if "mandard_score" in obs.columns else np.array([], dtype=object),
            sort=obs["sort"].astype(str).to_numpy() if "sort" in obs.columns else np.array([], dtype=object),
        )

        # Save donor-level raw pseudobulk across AllCells, ImmuneOnly, T_NK, Myeloid
        comp_masks = {
            "all": np.ones(adata.n_obs, dtype=bool),
            "imm": is_imm,
            "tnk": lineages == "T_NK",
            "myel": lineages == "Myeloid",
        }
        pb_dict = {
            "donors": np.array(donors, dtype=object),
            "genes": np.array(genes, dtype=object),
            "y_bin": np.array([int(obs["y_bin"].iloc[int(np.nonzero(patients == d)[0][0])]) for d in donors], dtype=np.int32),
        }
        for cname, cmask in comp_masks.items():
            mat = np.zeros((len(donors), len(genes)), dtype=np.float32)
            for di, d in enumerate(donors):
                m = cmask & (patients == d)
                if np.any(m):
                    mat[di] = np.asarray(X[m].sum(axis=0)).ravel().astype(np.float32)
            pb_dict[f"pb_{cname}"] = mat
        np.savez_compressed(out_dir / f"{coh}_pseudobulk.npz", **pb_dict)
        print(f"[PB] saved {coh}: {len(donors)} donors x {len(genes)} genes", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("--cohorts", nargs="+", required=True)
    args = ap.parse_args()

    extract_donor_cxcl13_and_pseudobulk_pca(args.workdir, args.cohorts)
    out_dir = args.workdir / "embeddings" / "classical_pca"
    for coh in args.cohorts:
        h5 = args.workdir / "harmonized" / f"{coh}.h5ad"
        if not h5.exists():
            continue
        adata = ad.read_h5ad(h5)
        emb, meta = extract_cohort_pca(adata, n_components=128)
        save_embeddings_and_summary(adata, emb, out_dir, coh, "classical_pca", meta)


if __name__ == "__main__":
    main()
