"""
    Mask 50 of the 400 panel genes in the human_liver h5ads for a gene-expression
    prediction eval (RMSE / PCC) on contexst & baselines.

    conda activate contexst_env
    python ft_dataset/mask_liver_genes.py
"""
from __future__ import annotations

import json
import os
from typing import List

import anndata as ad
import scanpy as sc
import numpy as np
from scipy.sparse import csr_matrix, diags


ST_VOCAB_FILTER_DIR = "ft_dataset/st_vocab_filter"
ST_IS_DIR = "ft_dataset/st_is"

LIVER_STEMS = [
    "human_liver_hepatocellular_carcinoma_1012_0",
    "human_liver_hepatocellular_carcinoma_1014_0",
    "human_liver_hepatocellular_carcinoma_122_0",
]

N_MASK_GENES = 50

PANEL_SOURCE = os.path.join(
    ST_IS_DIR, "geneformer_processed", LIVER_STEMS[0], f"{LIVER_STEMS[0]}.h5ad"
)


def load_panel_gene_ids() -> List[str]:
    a = ad.read_h5ad(PANEL_SOURCE)
    panel = list(a.var.index.astype(str))
    if len(panel) != 400:
        print(f"panel has {len(panel)} genes, not 400")
    return panel


def pick_hvg_heg_gene_ids(panel: List[str]) -> dict:
    sub_list, panel_in_vocab = [], None
    for s in LIVER_STEMS:
        a = ad.read_h5ad(os.path.join(ST_VOCAB_FILTER_DIR, f"{s}.h5ad"))
        pos = {g: i for i, g in enumerate(a.var.index.astype(str))}
        present = [g for g in panel if g in pos]      # panel order, vocab-present
        cols = [pos[g] for g in present]
        if panel_in_vocab is None:
            panel_in_vocab = present
        else:
            assert present == panel_in_vocab, f"panel∩vocab mismatch for {s}"
        sub_list.append(a[:, cols].copy())
    n_drop = len(panel) - len(panel_in_vocab)
    if n_drop:
        print(f"{n_drop}/{len(panel)} panel genes absent from vocab "
              f"-> eligible universe = {len(panel_in_vocab)}")
    A = ad.concat(sub_list, join="inner")      
    mean_expr = np.asarray(A.X.mean(0)).ravel() 
    heg_local = np.argsort(-mean_expr)[:N_MASK_GENES] 
    sc.pp.highly_variable_genes(A, n_top_genes=N_MASK_GENES, flavor="seurat")
    hvg_local = np.where(A.var["highly_variable"].values)[0]
    order = {g: i for i, g in enumerate(panel)}   
    heg_ids = sorted((panel_in_vocab[i] for i in heg_local), key=order.get)
    hvg_ids = sorted((panel_in_vocab[i] for i in hvg_local), key=order.get)
    return {"hvg": hvg_ids, "heg": heg_ids}


def mask_columns_inplace(adata: ad.AnnData, mask_gene_ids: List[str]) -> int:
    var_idx = adata.var.index.astype(str)
    hit_pos = np.where(var_idx.isin(mask_gene_ids))[0]
    if len(hit_pos) == 0:
        return 0
    X = adata.X
    if hasattr(X, "toarray"):
        n_genes = X.shape[1]
        diag = np.ones(n_genes, dtype=X.dtype)
        diag[hit_pos] = 0.0
        D = diags(diag, format="csr", dtype=X.dtype)
        adata.X = (X @ D).tocsr() if hasattr(X, "tocsr") else X @ D
    else:
        X = np.asarray(X).copy()
        X[:, hit_pos] = 0.0
        adata.X = X
    return int(len(hit_pos))


def extract_targets(adata: ad.AnnData, mask_gene_ids: List[str]) -> np.ndarray:
    var_idx = adata.var.index.astype(str)
    pos_lookup = {g: i for i, g in enumerate(var_idx)}
    cols = []
    for g in mask_gene_ids:
        cols.append(pos_lookup.get(g, -1))
    X = adata.X
    if hasattr(X, "toarray"):
        sub = np.zeros((X.shape[0], len(mask_gene_ids)), dtype=np.float32)
        for k, c in enumerate(cols):
            if c < 0:
                sub[:, k] = np.nan
            else:
                col = X[:, c].toarray().ravel()
                sub[:, k] = col.astype(np.float32)
        return sub
    arr = np.asarray(X)
    sub = np.zeros((arr.shape[0], len(mask_gene_ids)), dtype=np.float32)
    for k, c in enumerate(cols):
        if c < 0:
            sub[:, k] = np.nan
        else:
            sub[:, k] = arr[:, c].astype(np.float32)
    return sub


def process_one(stem: str, tag: str, mask_gene_ids: List[str]):
    suffix = f"__{tag}"

    src_vf = os.path.join(ST_VOCAB_FILTER_DIR, f"{stem}.h5ad")
    dst_vf = os.path.join(ST_VOCAB_FILTER_DIR, f"{stem}{suffix}.h5ad")
    tgt_path = os.path.join(ST_VOCAB_FILTER_DIR, f"{stem}{suffix}.targets.npz")
    if os.path.exists(dst_vf) and os.path.exists(tgt_path):
        print(f"[{stem}] st_vocab_filter: skip (exists)")
    else:
        print(f"\n[{stem}] st_vocab_filter:")
        a = ad.read_h5ad(src_vf)
        print(f"shape={a.shape}")
        target = extract_targets(a, mask_gene_ids)
        n_missing = int(np.isnan(target).any(axis=0).sum())
        print(f"target: shape={target.shape} cols_missing_in_vocab={n_missing}")
        n_masked = mask_columns_inplace(a, mask_gene_ids)
        print(f"masked {n_masked} columns")
        a.write_h5ad(dst_vf, compression="gzip")
        print(f"saved: {dst_vf}")
        np.savez(
            tgt_path,
            target=target.astype(np.float32),
            gene_ids=np.asarray(mask_gene_ids, dtype=object),
        )
        print(f"targets: {tgt_path}")

    src_flat = os.path.join(ST_IS_DIR, f"{stem}.h5ad")
    dst_flat = os.path.join(ST_IS_DIR, f"{stem}{suffix}.h5ad")
    if os.path.exists(src_flat) and not os.path.exists(dst_flat):
        a = ad.read_h5ad(src_flat)
        n_masked = mask_columns_inplace(a, mask_gene_ids)
        a.write_h5ad(dst_flat, compression="gzip")
        print(f"[{stem}] st_is (flat): masked {n_masked} cols -> {dst_flat}")
    elif os.path.exists(dst_flat):
        print(f"[{stem}] st_is (flat): skip (exists)")

    src_gp = os.path.join(ST_IS_DIR, "geneformer_processed", stem, f"{stem}.h5ad")
    dst_dir = os.path.join(ST_IS_DIR, "geneformer_processed", f"{stem}{suffix}")
    dst_gp = os.path.join(dst_dir, f"{stem}{suffix}.h5ad")
    if os.path.exists(src_gp) and not os.path.exists(dst_gp):
        a = ad.read_h5ad(src_gp)
        n_masked = mask_columns_inplace(a, mask_gene_ids)
        os.makedirs(dst_dir, exist_ok=True)
        a.write_h5ad(dst_gp, compression="gzip")
        print(f"[{stem}] geneformer_processed: masked {n_masked} cols -> {dst_gp}")
    elif os.path.exists(dst_gp):
        print(f"[{stem}] geneformer_processed: skip (exists)")

    src_nt = os.path.join(ST_IS_DIR, "nicheformer_tokenized", f"{stem}.h5ad")
    dst_nt = os.path.join(ST_IS_DIR, "nicheformer_tokenized", f"{stem}{suffix}.h5ad")
    if os.path.exists(src_nt) and not os.path.exists(dst_nt):
        a = ad.read_h5ad(src_nt)
        n_masked = mask_columns_inplace(a, mask_gene_ids)
        a.write_h5ad(dst_nt, compression="gzip")
        print(f"[{stem}] nicheformer_tokenized: masked {n_masked} cols -> {dst_nt}")
    elif os.path.exists(dst_nt):
        print(f"[{stem}] nicheformer_tokenized: skip (exists)")


def main():
    panel = load_panel_gene_ids()
    print(f"panel size: {len(panel)}")

    log_dir = os.path.join(ST_VOCAB_FILTER_DIR, "_liver_mask_log")
    os.makedirs(log_dir, exist_ok=True)

    sets = pick_hvg_heg_gene_ids(panel)
    overlap = len(set(sets["hvg"]) & set(sets["heg"]))
    print(f"HVG/HEG: 50 each | HVG and HEG overlap = {overlap}")
    groups = [("hvg", sets["hvg"]), ("heg", sets["heg"])]

    for gi, (tag, mask_gene_ids) in enumerate(groups):
        log_path = os.path.join(log_dir, f"{tag}.json")
        with open(log_path, "w") as f:
            json.dump({"hvg_heg": gi, "tag": tag, "selection": "hvg_heg",
                       "gene_ids": mask_gene_ids}, f, indent=2)
        print(f"\n=== {tag} (50 genes -> {log_path}) ===")
        for stem in LIVER_STEMS:
            process_one(stem, tag, mask_gene_ids)


if __name__ == "__main__":
    main()
