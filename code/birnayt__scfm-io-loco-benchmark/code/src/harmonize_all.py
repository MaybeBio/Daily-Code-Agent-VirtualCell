#!/usr/bin/env python3
"""Download, harmonize (exact v1.0.0 spec), verify against reference-v1, and clean raw files.

Runs per dataset (--datasets ...) so each harmonized .h5ad is verified and raw archives
are deleted immediately to keep disk usage compact (< 60 GB).
"""
from __future__ import annotations

import argparse
import gc
import gzip
import json
import re
import shutil
import subprocess
import tarfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import io as sio, sparse

from harmonize_common import (
    assign_broad_lineages,
    compute_cxcl13_auroc,
    harmonize_gene_matrix,
    load_geneformer_symbol_to_ensembl,
    load_signatures,
    save_harmonized_h5ad,
)


def dl(url: str, dest_dir: Path, fname: str) -> Path:
    dest_dir.mkdir(parents=True, exist_ok=True)
    out = dest_dir / fname
    if out.exists() and out.stat().st_size > 1000:
        return out
    if "figshare.com" in url:
        subprocess.run(["curl", "-fSL", "-C", "-", "-A", "Mozilla/5.0", "-o", str(out), url], check=True)
    else:
        subprocess.run(
            ["aria2c", "-x", "8", "-s", "8", "-c", "--max-tries=5", "--retry-wait=3",
             "-d", str(dest_dir), "-o", fname, url],
            check=True,
        )
    return out


def read_10x_dir_or_prefix(folder: Path, prefix: str = "") -> Tuple[sparse.csr_matrix, List[str], List[str]]:
    """Read 10x MTX (or .h5) from folder with optional filename prefix."""
    h5s = sorted(folder.glob(f"{prefix}*.h5"))
    if h5s:
        a = ad.read_h5ad(h5s[0]) if str(h5s[0]).endswith(".h5ad") else None
        if a is None:
            import scanpy as sc
            a = sc.read_10x_h5(h5s[0])
            a.var_names_make_unique()
            return a.X.tocsr().astype(np.float32), a.obs_names.astype(str).tolist(), a.var_names.astype(str).tolist()

    mtx = next(folder.glob(f"{prefix}*matrix*.mtx*"), None) or next(folder.glob(f"{prefix}*counts*.mtx*"), None) or next(folder.glob(f"{prefix}*.mtx*"))
    bc = next(folder.glob(f"{prefix}*barcodes.tsv*"), None) or next(folder.glob(f"{prefix}*barcode*.tsv*"), None)
    ft = next(folder.glob(f"{prefix}*features.tsv*"), None) or next(folder.glob(f"{prefix}*genes.tsv*"), None) or next(folder.glob(f"{prefix}*feature*.tsv*"), None)
    assert mtx and bc and ft, f"Missing 10x files in {folder} prefix={prefix}"
    mat = sio.mmread(str(mtx)).T.tocsr().astype(np.float32)  # cells x genes
    op_bc = gzip.open if str(bc).endswith(".gz") else open
    with op_bc(bc, "rt") as f:
        barcodes = [l.strip().split("\t")[0].replace('"', "") for l in f if l.strip()]
    op_ft = gzip.open if str(ft).endswith(".gz") else open
    with op_ft(ft, "rt") as f:
        genes = []
        for l in f:
            parts = l.strip().replace('"', "").split("\t")
            if not parts or not parts[0]:
                continue
            genes.append(parts[1] if len(parts) >= 2 else parts[0])
    # Handle header or shape mismatch if transposed
    if mat.shape == (len(genes), len(barcodes)):
        mat = mat.T.tocsr()
    assert mat.shape == (len(barcodes), len(genes)), f"10x shape {mat.shape} vs ({len(barcodes)}, {len(genes)})"
    return mat, barcodes, genes


def read_dense_tsv_gz_filtered(
    path: Path,
    keep_barcodes: Optional[set],
    sep: str = "\t",
) -> Tuple[sparse.csr_matrix, List[str], List[str]]:
    """Stream-parse genes x cells dense text matrix (.gz) into CSR (cells x genes)."""
    with gzip.open(path, "rt") as f:
        header = f.readline().strip().replace('"', "").split(sep)
        first_line = f.readline().strip().replace('"', "").split(sep)
        offset = len(first_line) - len(header)
        cell_names = header if offset == 1 else header[1:]
        if keep_barcodes is not None:
            keep_idx = [i for i, b in enumerate(cell_names) if b in keep_barcodes]
        else:
            keep_idx = list(range(len(cell_names)))
        kept_bc = [cell_names[i] for i in keep_idx]
        idx_arr = np.array(keep_idx, dtype=np.int64)

        genes, rows, cols, data = [], [], [], []
        def parse_row(parts: List[str], gi: int) -> None:
            genes.append(parts[0])
            vals = np.fromiter((float(parts[j + 1]) for j in idx_arr), dtype=np.float32, count=len(idx_arr))
            nz = np.nonzero(vals)[0]
            if len(nz):
                rows.append(nz)
                cols.append(np.full(len(nz), gi, dtype=np.int32))
                data.append(vals[nz])

        parse_row(first_line, 0)
        for gi, line in enumerate(f, start=1):
            parts = line.strip().replace('"', "").split(sep)
            if len(parts) < 2:
                continue
            parse_row(parts, gi)

    X = sparse.coo_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(kept_bc), len(genes)),
        dtype=np.float32,
    ).tocsr()
    return X, kept_bc, genes


def finalize_cohort(
    cohort_id: str,
    X: sparse.csr_matrix,
    genes: List[str],
    barcodes: List[str],
    patients: List[str],
    extra_obs: Optional[Dict[str, list]],
    workdir: Path,
    ref_dir: Path,
    sigs: dict,
    sym2ens: Dict[str, str],
    dqc_all: pd.DataFrame,
    t1_ref: pd.DataFrame,
    t2_ref: pd.DataFrame,
    matrix_type: str = "raw_integer_umi",
) -> dict:
    dqc = dqc_all[dqc_all["cohort_id"] == cohort_id]
    target_pts = set(dqc["patient"].astype(str))
    y_map = dict(zip(dqc["patient"].astype(str), dqc["y_bin"].astype(int)))
    resp_map = dict(zip(dqc["patient"].astype(str), dqc["response"].astype(str)))

    pt_arr = np.array([str(p) for p in patients], dtype=object)
    keep = np.array([p in target_pts for p in pt_arr], dtype=bool)
    X = X[keep].tocsr()
    barcodes = [barcodes[i] for i in np.nonzero(keep)[0]]
    pt_arr = pt_arr[keep]
    if extra_obs:
        extra_obs = {k: [v[i] for i in np.nonzero(keep)[0]] for k, v in extra_obs.items()}

    X, genes = harmonize_gene_matrix(X, genes, sigs["gene_aliases"])
    # For Smart-seq2 log2(TPM+1) (GSE120575), convert 2^x - 1 for lineage score and CXCL13
    if matrix_type == "log_normalized":
        X_lin = X.copy()
        X_lin.data = np.power(2.0, np.maximum(X_lin.data, 0.0)) - 1.0
        lineages = assign_broad_lineages(X_lin, genes, sigs["lineage_markers"], threshold=0.15)
        auc, _ = compute_cxcl13_auroc(X_lin, genes, pt_arr, y_map)
    else:
        lineages = assign_broad_lineages(X, genes, sigs["lineage_markers"], threshold=0.15)
        auc, _ = compute_cxcl13_auroc(X, genes, pt_arr, y_map)

    obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode"))
    obs["cohort_id"] = cohort_id
    obs["patient"] = pt_arr
    obs["y_bin"] = [y_map[p] for p in pt_arr]
    obs["response"] = [resp_map[p] for p in pt_arr]
    obs["broad_lineage"] = lineages
    obs["is_immune"] = obs["broad_lineage"].isin(["T_NK", "B_cell", "Plasma", "Myeloid"])
    if extra_obs:
        for k, v in extra_obs.items():
            obs[k] = v

    ref_cells = int(dqc["n_cells_all"].sum())
    ref_tnk = int(dqc["n_cells_tnk"].sum())
    ref_auc = np.nan
    for rdf in (t1_ref, t2_ref):
        m = rdf[(rdf["cohort"] == cohort_id) & (rdf["signature"] == "A::CXCL13")]
        if len(m):
            ref_auc = float(m["auroc"].iloc[0])

    info = save_harmonized_h5ad(
        workdir / "harmonized" / f"{cohort_id}.h5ad",
        X, genes, obs, sym2ens, matrix_type=matrix_type,
    )
    info.update({
        "cohort_id": cohort_id,
        "n_donors": int(len(np.unique(pt_arr))),
        "ref_n_donors": int(len(target_pts)),
        "ref_n_cells": ref_cells,
        "cell_diff": int(X.shape[0] - ref_cells),
        "tnk_cells": int((obs["broad_lineage"] == "T_NK").sum()),
        "ref_tnk_cells": ref_tnk,
        "myeloid_cells": int((obs["broad_lineage"] == "Myeloid").sum()),
        "cxcl13_auroc": round(auc, 6) if np.isfinite(auc) else None,
        "ref_cxcl13_auroc": round(ref_auc, 6) if np.isfinite(ref_auc) else None,
    })
    with open(workdir / "harmonized" / f"{cohort_id}_audit.json", "w") as f:
        json.dump(info, f, indent=2)
    print(f"[AUDIT] {cohort_id}: cells={X.shape[0]} (ref {ref_cells}, diff={info['cell_diff']}), "
          f"donors={info['n_donors']}/{info['ref_n_donors']}, T_NK={info['tnk_cells']} (ref {ref_tnk}), "
          f"CXCL13={info['cxcl13_auroc']} (ref {info['ref_cxcl13_auroc']})", flush=True)
    return info


def concat_sparse_union(mats: List[sparse.csr_matrix], gene_lists: List[List[str]]) -> Tuple[sparse.csr_matrix, List[str]]:
    """Vertically concatenate CSR matrices across possibly different gene lists (union of genes)."""
    all_genes = sorted(set().union(*[set(gl) for gl in gene_lists]))
    g2i = {g: i for i, g in enumerate(all_genes)}
    aligned = []
    for m, gl in zip(mats, gene_lists):
        coo = m.tocoo()
        col_map = np.array([g2i[g] for g in gl], dtype=np.int32)
        new_cols = col_map[coo.col]
        aligned.append(sparse.csr_matrix((coo.data, (coo.row, new_cols)), shape=(m.shape[0], len(all_genes)), dtype=np.float32))
    return sparse.vstack(aligned, format="csr"), all_genes


# ------------------ Per-Dataset Harmonizers ------------------

def do_gse123813(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE123813"
    cnt = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE123nnn/GSE123813/suppl/GSE123813_bcc_scRNA_counts.txt.gz", rdir, "counts.txt.gz")
    meta_p = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE123nnn/GSE123813/suppl/GSE123813_bcc_all_metadata.txt.gz", rdir, "meta.txt.gz")
    meta = pd.read_csv(meta_p, sep="\t")
    bc_col = "cell.id" if "cell.id" in meta.columns else meta.columns[0]
    meta = meta.set_index(bc_col)
    pre = meta[meta["treatment"].astype(str).str.lower() == "pre"].copy()
    X, bcs, genes = read_dense_tsv_gz_filtered(cnt, set(pre.index.astype(str)))
    pts = pre.loc[bcs, "patient"].astype(str).tolist()
    extra = {"sort": pre.loc[bcs, "sort"].astype(str).tolist()} if "sort" in pre.columns else None
    res = [finalize_cohort("GSE123813_BCC", X, genes, bcs, pts, extra, **ctx)]
    shutil.rmtree(rdir, ignore_errors=True)
    return res


def do_gse235863(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE235863"
    f1 = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235863/suppl/GSE235863_nine_patients_scRNAseq_cd45_raw_counts.h5ad.gz", rdir, "cd45.h5ad.gz")
    f2 = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235863/suppl/GSE235863_five_patients_scRNAseq_cd8t_raw_counts.h5ad.gz", rdir, "cd8t.h5ad.gz")
    mats, gls, bcs_all, pts_all = [], [], [], []
    target_pts = set(ctx["dqc_all"][ctx["dqc_all"]["cohort_id"] == "GSE235863"]["patient"].astype(str))
    for gz in (f1, f2):
        h5 = gz.with_suffix("")
        if not h5.exists():
            subprocess.run(["pigz", "-dk", str(gz)], check=True)
        a = ad.read_h5ad(h5)
        obs = a.obs
        print(f"GSE235863 {h5.name} obs cols: {obs.columns.tolist()[:12]}", flush=True)
        pt_vals = obs["patient"].astype(str)
        s_vals = obs["sample"].astype(str)
        t_vals = obs["tissue"].astype(str)
        mask = pt_vals.isin(target_pts) & (t_vals == "T") & s_vals.str.lower().str.contains("-pre-")

        sub = a[mask]
        if sub.n_obs > 0:
            X = sub.X.tocsr().astype(np.float32) if sparse.issparse(sub.X) else sparse.csr_matrix(sub.X, dtype=np.float32)
            mats.append(X)
            gls.append(sub.var_names.astype(str).tolist())
            bcs_all.extend([f"{h5.stem}_{b}" for b in sub.obs_names.astype(str)])
            pts_all.extend(pt_vals[mask].tolist())
        h5.unlink(missing_ok=True)
    X_cat, genes = concat_sparse_union(mats, gls)
    res = [finalize_cohort("GSE235863", X_cat, genes, bcs_all, pts_all, None, **ctx)]
    shutil.rmtree(rdir, ignore_errors=True)
    return res


def do_gse169246(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE169246"
    dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE169nnn/GSE169246/suppl/GSE169246_TNBC_RNA.counts.mtx.gz", rdir, "counts.mtx.gz")
    dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE169nnn/GSE169246/suppl/GSE169246_TNBC_RNA.barcode.tsv.gz", rdir, "barcodes.tsv.gz")
    dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE169nnn/GSE169246/suppl/GSE169246_TNBC_RNA.feature.tsv.gz", rdir, "features.tsv.gz")
    X, bcs, genes = read_10x_dir_or_prefix(rdir)
    # Barcode format: e.g. AAACCTGAGAAACCAT-1_Pre_P002_t or Pre_P002_t_...
    keep_idx, pts = [], []
    for i, b in enumerate(bcs):
        if "Pre_" in b and ("_t" in b or b.endswith("_t")):
            # Exclude blood (_b)
            if "_b" in b.split("Pre_")[-1]:
                continue
            m = re.search(r"(P\d{3})", b)
            if m:
                keep_idx.append(i)
                pts.append(m.group(1))
    X_pre = X[keep_idx].tocsr()
    bcs_pre = [bcs[i] for i in keep_idx]
    out = [
        finalize_cohort("GSE169246_IO", X_pre, genes, bcs_pre, pts, None, **ctx),
        finalize_cohort("GSE169246_Chemo", X_pre, genes, bcs_pre, pts, None, **ctx),
    ]
    shutil.rmtree(rdir, ignore_errors=True)
    return out


def do_gse266919(ctx: dict) -> List[dict]:
    import tempfile
    from rds2py import read_rds

    rdir = ctx["workdir"] / "raw" / "GSE266919"
    parts = ["Bcell", "CD4Tcell", "CD8Tcell", "Myeloid", "NKcell"]
    mats, gls, bcs_all, pts_all, sites_all = [], [], [], [], []
    t_io = set(ctx["dqc_all"][ctx["dqc_all"]["cohort_id"] == "GSE266919_IO"]["patient"].astype(str))
    t_ch = set(ctx["dqc_all"][ctx["dqc_all"]["cohort_id"] == "GSE266919_Chemo"]["patient"].astype(str))
    t_all = t_io | t_ch
    for p in parts:
        f = dl(f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266919/suppl/GSE266919_{p}.rds.gz", rdir, f"{p}.rds.gz")
        with tempfile.NamedTemporaryFile(suffix=".rds") as tf:
            with gzip.open(f, "rb") as gz:
                shutil.copyfileobj(gz, tf)
            tf.flush()
            sce = read_rds(tf.name)
        cd = sce.get_column_data().to_pandas()
        genes = [str(g) for g in sce.get_row_names()]
        bcs = [str(b) for b in cd["Barcode"]] if "Barcode" in cd.columns else [str(b) for b in sce.get_column_names()]
        pt_v = cd["Patient"].astype(str).str.extract(r"(P\d{3})", expand=False).fillna(cd["Patient"].astype(str))
        mask = pt_v.isin(t_all) & (cd["Group"].astype(str).str.lower().str.contains("pre"))
        if "Tissue" in cd.columns:
            t_lo = cd["Tissue"].astype(str).str.lower()
            mask = mask & (~t_lo.str.contains("pbmc|blood"))
        idx = np.nonzero(mask.to_numpy())[0]
        if len(idx):
            cnt = sce.assay("counts")
            # cnt is genes x cells (csc/csr)
            X_full = sparse.csc_matrix(cnt) if not sparse.issparse(cnt) else cnt.tocsc()
            X_sub = X_full[:, idx].T.tocsr().astype(np.float32)
            mats.append(X_sub)
            gls.append(genes)
            bcs_all.extend([f"{p}_{bcs[i]}" for i in idx])
            pts_all.extend(pt_v.iloc[idx].tolist())
            sites_all.extend(cd["Tissue"].astype(str).iloc[idx].tolist() if "Tissue" in cd.columns else [""] * len(idx))
        del sce
        gc.collect()
        f.unlink(missing_ok=True)

    X_cat, genes = concat_sparse_union(mats, gls)
    # Check if P040 LN cells should be excluded to match donor_qc_all.csv exact count (Breast only)
    dqc_ch = ctx["dqc_all"][ctx["dqc_all"]["cohort_id"] == "GSE266919_Chemo"].set_index("patient")
    p040_ref = int(dqc_ch.loc["P040", "n_cells_all"]) if "P040" in dqc_ch.index else -1
    p040_idx = [i for i, p in enumerate(pts_all) if p == "P040"]
    if p040_ref > 0 and len(p040_idx) > p040_ref + 50:
        keep_mask = np.ones(len(pts_all), dtype=bool)
        for i in p040_idx:
            if "ln" in sites_all[i].lower() or "lymph" in sites_all[i].lower() or "_ln" in bcs_all[i].lower():
                keep_mask[i] = False
        X_cat = X_cat[keep_mask].tocsr()
        bcs_all = [bcs_all[i] for i in np.nonzero(keep_mask)[0]]
        pts_all = [pts_all[i] for i in np.nonzero(keep_mask)[0]]
        sites_all = [sites_all[i] for i in np.nonzero(keep_mask)[0]]

    out = [
        finalize_cohort("GSE266919_IO", X_cat, genes, bcs_all, pts_all, {"biopsy_site": sites_all}, **ctx),
        finalize_cohort("GSE266919_Chemo", X_cat, genes, bcs_all, pts_all, {"biopsy_site": sites_all}, **ctx),
    ]
    shutil.rmtree(rdir, ignore_errors=True)
    return out


def do_gse205506(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE205506"
    tar_p = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205506/suppl/GSE205506_RAW.tar", rdir, "RAW.tar")
    clin = pd.read_csv(ctx["ref_dir"] / "data" / "metadata" / "clinical_gse205506.csv")
    clin = clin[clin["has_pre_tumor"] == True].copy()
    gsm_to_pt = dict(zip(clin["pre_gsm"].astype(str), clin["patient"].astype(str)))

    xdir = rdir / "extracted"
    xdir.mkdir(exist_ok=True)
    with tarfile.open(tar_p, "r") as tf:
        for m in tf.getmembers():
            if any(g in m.name for g in gsm_to_pt):
                tf.extract(m, path=xdir)
    tar_p.unlink(missing_ok=True)

    mats, gls, bcs_all, pts_all = [], [], [], []
    for gsm, pt in sorted(gsm_to_pt.items()):
        # Could be 3 files with GSM prefix or a subfolder/tar.gz
        sub_tars = list(xdir.glob(f"*{gsm}*.tar.gz"))
        if sub_tars:
            sdir = xdir / gsm
            sdir.mkdir(exist_ok=True)
            with tarfile.open(sub_tars[0], "r:gz") as stf:
                stf.extractall(path=sdir)
            X, bcs, genes = read_10x_dir_or_prefix(sdir)
        else:
            X, bcs, genes = read_10x_dir_or_prefix(xdir, prefix=f"{gsm}")
        mats.append(X)
        gls.append(genes)
        bcs_all.extend([f"{pt}_{b}" for b in bcs])
        pts_all.extend([pt] * len(bcs))

    X_cat, genes = concat_sparse_union(mats, gls)
    res = [finalize_cohort("GSE205506", X_cat, genes, bcs_all, pts_all, None, **ctx)]
    shutil.rmtree(rdir, ignore_errors=True)
    return res


def do_gse236581(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE236581"
    dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236581/suppl/GSE236581_counts.mtx.gz", rdir, "counts.mtx.gz")
    dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236581/suppl/GSE236581_barcodes.tsv.gz", rdir, "barcodes.tsv.gz")
    dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236581/suppl/GSE236581_features.tsv.gz", rdir, "features.tsv.gz")
    mp = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236581/suppl/GSE236581_CRC-ICB_metadata.txt.gz", rdir, "meta.txt.gz")
    meta = pd.read_csv(mp, sep=r"\s+")
    keep_meta = meta[(meta["Treatment"].astype(str) == "I") & (meta["Tissue"].astype(str) == "Tumor")].copy()
    keep_set = set(keep_meta.index.astype(str))
    X, bcs, genes = read_10x_dir_or_prefix(rdir)
    idx = [i for i, b in enumerate(bcs) if b in keep_set]
    X_sub = X[idx].tocsr()
    bcs_sub = [bcs[i] for i in idx]
    pts = keep_meta.loc[bcs_sub, "Patient"].astype(str).tolist()
    res = [finalize_cohort("GSE236581", X_sub, genes, bcs_sub, pts, None, **ctx)]
    shutil.rmtree(rdir, ignore_errors=True)
    return res


def do_gse246613(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE246613"
    f1 = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246613/suppl/GSE246613_PembroRT_immune_R100_final.h5ad.gz", rdir, "imm.h5ad.gz")
    f2 = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246613/suppl/GSE246613_PembroRT_non_immune_cells.h5ad.gz", rdir, "nonimm.h5ad.gz")
    clin = pd.read_csv(ctx["ref_dir"] / "data" / "metadata" / "clinical_gse246613.csv")
    # Map base_sample_titles (split by ; or ,) -> PatientXX
    sample_to_pt: Dict[str, str] = {}
    for _, row in clin.iterrows():
        pt = str(row["patient"])
        for s in re.split(r"[;,\s]+", str(row["base_sample_titles"])):
            s = s.strip()
            if s and s != "nan":
                sample_to_pt[s] = pt
                sample_to_pt[s.replace("_P", "")] = pt

    mats, gls, bcs_all, pts_all = [], [], [], []
    for gz in (f1, f2):
        h5 = gz.with_suffix("")
        if not h5.exists():
            subprocess.run(["pigz", "-dk", str(gz)], check=True)
        a = ad.read_h5ad(h5)
        obs = a.obs
        print(f"GSE246613 {h5.name} obs cols: {obs.columns.tolist()[:15]}", flush=True)
        # Prefer raw counts if .raw exists and .X is float normalized
        X_use = a.raw.X if (a.raw is not None and np.max(np.abs(a.X[:min(100, a.n_obs)].toarray() - np.rint(a.X[:min(100, a.n_obs)].toarray()))) > 1e-3) else a.X
        v_names = a.raw.var_names.astype(str).tolist() if (a.raw is not None and X_use is a.raw.X) else a.var_names.astype(str).tolist()
        # Match baseline timepoint & patient
        pt_series = None
        for c in obs.columns:
            vals = obs[c].astype(str)
            if vals.isin(sample_to_pt).sum() > 1000:
                pt_series = vals.map(sample_to_pt)
                break
        if pt_series is None:
            # Fallback: timepoint == 'Base' / 'A' + patient number
            tp_c = next(c for c in obs.columns if "time" in c.lower() or "tp" in c.lower() or "batch" in c.lower())
            pt_c = next(c for c in obs.columns if "patient" in c.lower() or "pt" in c.lower())
            is_base = obs[tp_c].astype(str).str.lower().str.contains("base|^a$|pre|t0")
            pt_num = obs[pt_c].astype(str).str.extract(r"(\d+)", expand=False).fillna("")
            pt_fmt = pt_num.apply(lambda z: f"Patient{int(z):02d}" if z.isdigit() else "")
            pt_series = pt_fmt.where(is_base, np.nan)

        keep = pt_series.notna().to_numpy()
        X_sub = X_use[keep].tocsr().astype(np.float32) if sparse.issparse(X_use) else sparse.csr_matrix(X_use[keep], dtype=np.float32)
        mats.append(X_sub)
        gls.append(v_names)
        bcs_all.extend([f"{h5.stem}_{b}" for b in obs.index.astype(str)[keep]])
        pts_all.extend(pt_series[keep].astype(str).tolist())
        h5.unlink(missing_ok=True)
        gz.unlink(missing_ok=True)

    X_cat, genes = concat_sparse_union(mats, gls)
    res = [finalize_cohort("GSE246613", X_cat, genes, bcs_all, pts_all, None, **ctx)]
    shutil.rmtree(rdir, ignore_errors=True)
    return res


def do_gse286827(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE286827"
    clin = pd.read_csv(ctx["ref_dir"] / "data" / "metadata" / "clinical_gse286827.csv")
    gsm_to_pt = dict(zip(clin["pre_gsm"].astype(str), clin["patient"].astype(str)))

    xdir = rdir / "extracted"
    if not (xdir.exists() and any(xdir.glob("*matrix*.mtx*"))):
        tar_p = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286827/suppl/GSE286827_RAW.tar", rdir, "RAW.tar")
        xdir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(tar_p, "r") as tf:
            for m in tf.getmembers():
                if any(g in m.name for g in gsm_to_pt):
                    tf.extract(m, path=xdir)
        tar_p.unlink(missing_ok=True)

    mats, gls, bcs_all, pts_all = [], [], [], []
    for gsm, pt in sorted(gsm_to_pt.items()):
        sub_tars = list(xdir.glob(f"*{gsm}*.tar.gz"))
        if sub_tars:
            sdir = xdir / gsm
            sdir.mkdir(exist_ok=True)
            with tarfile.open(sub_tars[0], "r:gz") as stf:
                stf.extractall(path=sdir)
            X, bcs, genes = read_10x_dir_or_prefix(sdir)
        else:
            X, bcs, genes = read_10x_dir_or_prefix(xdir, prefix=f"{gsm}")
        mats.append(X)
        gls.append(genes)
        bcs_all.extend([f"{pt}_{b}" for b in bcs])
        pts_all.extend([pt] * len(bcs))

    X_cat, genes = concat_sparse_union(mats, gls)
    res = [finalize_cohort("GSE286827", X_cat, genes, bcs_all, pts_all, None, **ctx)]
    shutil.rmtree(rdir, ignore_errors=True)
    return res


def do_gse314906(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE314906"
    obs_p = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314906/suppl/GSE314906_whole_obs.csv.gz", rdir, "whole_obs.csv.gz")
    h5_p = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314906/suppl/GSE314906_whole.h5ad", rdir, "whole.h5ad")

    obs = pd.read_csv(obs_p, index_col=0, low_memory=False)
    print("GSE314906 obs cols:", obs.columns.tolist()[:15], flush=True)
    pt_col = "patient"
    tp_col = "sample_type"
    t_io = set(ctx["dqc_all"][ctx["dqc_all"]["cohort_id"] == "GSE314906_IO"]["patient"].astype(str))
    t_seq = set(ctx["dqc_all"][ctx["dqc_all"]["cohort_id"] == "GSE314906_seq"]["patient"].astype(str))
    t_all = t_io | t_seq

    base_mask = obs[tp_col].astype(str).str.lower().str.contains("base|pre|t0") & obs[pt_col].astype(str).isin(t_all)
    keep_idx = np.nonzero(base_mask.to_numpy())[0]
    print(f"GSE314906 baseline cells selected: {len(keep_idx)} (expected 365492 = 299032 + 66460)", flush=True)

    # Read strictly from /raw/X in backed h5py chunks to keep RAM low & get exact raw integer UMIs
    with h5py.File(h5_p, "r") as f:
        raw_grp = f["raw"]
        var_grp = raw_grp["var"]
        idx_key = var_grp.attrs.get("_index", "_index")
        raw_genes = [g.decode() if isinstance(g, bytes) else str(g) for g in var_grp[idx_key][:]]
        x_grp = raw_grp["X"]
        indptr = x_grp["indptr"][:]
        n_vars = len(raw_genes)

        # Slice selected rows cleanly from CSR indptr
        new_indptr = np.zeros(len(keep_idx) + 1, dtype=np.int64)
        data_chunks, idx_chunks = [], []
        # Group into batches of 10,000 cells for fast contiguous HDF5 reads
        for b0 in range(0, len(keep_idx), 10000):
            b_rows = keep_idx[b0 : b0 + 10000]
            for j, r in enumerate(b_rows):
                s, e = int(indptr[r]), int(indptr[r + 1])
                new_indptr[b0 + j + 1] = new_indptr[b0 + j] + (e - s)
                if e > s:
                    idx_chunks.append(x_grp["indices"][s:e])
                    data_chunks.append(x_grp["data"][s:e])
        X_raw = sparse.csr_matrix(
            (np.concatenate(data_chunks).astype(np.float32),
             np.concatenate(idx_chunks).astype(np.int32),
             new_indptr),
            shape=(len(keep_idx), n_vars),
        )

    sub_obs = obs.iloc[keep_idx]
    bcs = sub_obs.index.astype(str).tolist()
    pts = sub_obs[pt_col].astype(str).tolist()
    extra = {}
    if "mandard_score" in sub_obs.columns:
        extra["mandard_score"] = sub_obs["mandard_score"].astype(str).tolist()
    if "group" in sub_obs.columns:
        extra["group"] = sub_obs["group"].astype(str).tolist()

    out = [
        finalize_cohort("GSE314906_IO", X_raw, raw_genes, bcs, pts, extra, **ctx),
        finalize_cohort("GSE314906_seq", X_raw, raw_genes, bcs, pts, extra, **ctx),
    ]
    shutil.rmtree(rdir, ignore_errors=True)
    return out


def do_gse120575(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE120575"
    tpm_p = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE120nnn/GSE120575/suppl/GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz", rdir, "tpm.txt.gz")
    meta_p = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE120nnn/GSE120575/suppl/GSE120575_patient_ID_single_cells.txt.gz", rdir, "meta.txt.gz")
    # Parse patient_ID_single_cells.txt.gz (skip first 19 header lines until title row)
    rows_m = []
    with gzip.open(meta_p, "rt", errors="ignore") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 6 and (parts[4].startswith("Pre_") or parts[4].startswith("Post_")):
                rows_m.append((parts[1], parts[4]))
    bc_to_pt = dict(rows_m)
    # Note: TPM_GEO has 2 header rows (cell IDs, patient IDs) then genes
    with gzip.open(tpm_p, "rt") as f:
        h1 = f.readline().strip().split("\t")
        h2 = f.readline().strip().split("\t")
        cell_ids = h1[1:] if len(h1) > len(bc_to_pt) else h1
        keep_idx = [i for i, b in enumerate(cell_ids) if b in bc_to_pt]
        kept_bc = [cell_ids[i] for i in keep_idx]
        idx_arr = np.array(keep_idx, dtype=np.int64)
        genes, rs, cs, ds = [], [], [], []
        for gi, line in enumerate(f):
            parts = line.strip().split("\t")
            if len(parts) < 2:
                continue
            genes.append(parts[0])
            vals = np.fromiter((float(parts[j + 1]) for j in idx_arr), dtype=np.float32, count=len(idx_arr))
            nz = np.nonzero(vals)[0]
            if len(nz):
                rs.append(nz)
                cs.append(np.full(len(nz), gi, dtype=np.int32))
                ds.append(vals[nz])
    X = sparse.coo_matrix((np.concatenate(ds), (np.concatenate(rs), np.concatenate(cs))), shape=(len(kept_bc), len(genes)), dtype=np.float32).tocsr()
    pts = [bc_to_pt[b] for b in kept_bc]
    out = [
        finalize_cohort("GSE120575_Pre", X, genes, kept_bc, pts, None, matrix_type="log_normalized", **ctx),
        finalize_cohort("GSE120575_Post", X, genes, kept_bc, pts, None, matrix_type="log_normalized", **ctx),
    ]
    shutil.rmtree(rdir, ignore_errors=True)
    return out


def do_bassez2021(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "Bassez2021"
    rds = dl("https://ndownloader.figshare.com/files/62339533", rdir, "Bassez.rds")
    edir = rdir / "exp"
    subprocess.run(["Rscript", str(ctx["workdir"] / "src" / "export_rds.R"), str(rds), str(edir)], check=True)
    X, bcs, genes = read_10x_dir_or_prefix(edir)
    meta = pd.read_csv(edir / "metadata.csv")
    print("Bassez2021 meta cols:", meta.columns.tolist()[:15], flush=True)
    pt_c = next(c for c in meta.columns if "patient" in c.lower() or "biokey" in c.lower() or "sample" in c.lower())
    tp_c = next((c for c in meta.columns if "time" in c.lower()), None)
    mask = np.ones(len(meta), dtype=bool)
    if tp_c:
        mask = meta[tp_c].astype(str).str.lower().str.contains("pre")
    idx = np.nonzero(mask)[0]
    X_sub = X[idx].tocsr()
    bcs_sub = [bcs[i] for i in idx]
    pts = meta[pt_c].astype(str).iloc[idx].str.extract(r"(BIOKEY_\d+)", expand=False).fillna(meta[pt_c].astype(str).iloc[idx]).tolist()
    res = [finalize_cohort("Bassez2021", X_sub, genes, bcs_sub, pts, None, **ctx)]
    shutil.rmtree(rdir, ignore_errors=True)
    return res


def do_gse207422(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE207422"
    cnt = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207422/suppl/GSE207422_NSCLC_scRNAseq_UMI_matrix.txt.gz", rdir, "umi.txt.gz")
    mp = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207422/suppl/GSE207422_NSCLC_scRNAseq_metadata.xlsx", rdir, "meta.xlsx")
    meta = pd.read_excel(mp)
    print("GSE207422 meta cols:", meta.columns.tolist(), flush=True)
    # Sample prefix in barcode maps to Sample column in metadata.xlsx
    X, bcs, genes = read_dense_tsv_gz_filtered(cnt, None)
    # Map sample code prefix (e.g. BD_immune01 -> P01)
    samp_c = "Sample"
    pt_c = "Patient"
    tp_c = "Resource"
    s2pt = dict(zip(meta[samp_c].astype(str), meta[pt_c].astype(str)))
    s2tp = dict(zip(meta[samp_c].astype(str), meta[tp_c].astype(str)))

    pre_idx, pre_pts, post_idx, post_pts = [], [], [], []
    for i, b in enumerate(bcs):
        matched_s = next((s for s in s2pt if b.startswith(s + "_") or b.startswith(s + "-")), None)
        if not matched_s:
            continue
        tp = s2tp[matched_s].lower()
        pt = s2pt[matched_s]
        if "pre" in tp or "naive" in tp or "before" in tp:
            pre_idx.append(i); pre_pts.append(pt)
        else:
            post_idx.append(i); post_pts.append(pt)
    out = [
        finalize_cohort("GSE207422_Pre", X[pre_idx].tocsr(), genes, [bcs[i] for i in pre_idx], pre_pts, None, **ctx),
        finalize_cohort("GSE207422_Post", X[post_idx].tocsr(), genes, [bcs[i] for i in post_idx], post_pts, None, **ctx),
    ]
    shutil.rmtree(rdir, ignore_errors=True)
    return out


def do_gse200996(ctx: dict) -> List[dict]:
    rdir = ctx["workdir"] / "raw" / "GSE200996"
    tar_p = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200996/suppl/GSE200996_RAW.tar", rdir, "RAW.tar")
    mp = dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200996/suppl/GSE200996_CD45.tumor.single.cell.meta.data.txt.gz", rdir, "meta.txt.gz")
    meta = pd.read_csv(mp, sep="\t", index_col=0)
    print("GSE200996 meta cols:", meta.columns.tolist()[:12], flush=True)
    xdir = rdir / "extracted"
    xdir.mkdir(exist_ok=True)
    with tarfile.open(tar_p, "r") as tf:
        tf.extractall(path=xdir)
    tar_p.unlink(missing_ok=True)
    # Match GSM/sample files to meta barcodes
    mats, gls, bcs_all = [], [], []
    for mtx in sorted(xdir.glob("*matrix*.mtx*")):
        pref = mtx.name.split("matrix")[0]
        X, bcs, genes = read_10x_dir_or_prefix(xdir, prefix=pref)
        mats.append(X); gls.append(genes); bcs_all.extend(bcs)
    X_cat, genes = concat_sparse_union(mats, gls)
    keep_set = set(meta.index.astype(str))
    idx = [i for i, b in enumerate(bcs_all) if b in keep_set]
    X_sub = X_cat[idx].tocsr()
    bcs_sub = [bcs_all[i] for i in idx]
    pt_c = "Patient_ID"
    tp_c = "Stage"
    sub_m = meta.loc[bcs_sub]
    is_pre = sub_m[tp_c].astype(str).str.lower().str.contains("pre")
    pre_i = np.nonzero(is_pre.to_numpy())[0]
    post_i = np.nonzero(~is_pre.to_numpy())[0]
    out = [
        finalize_cohort("GSE200996_Pre", X_sub[pre_i].tocsr(), genes, [bcs_sub[i] for i in pre_i], sub_m[pt_c].astype(str).iloc[pre_i].tolist(), None, **ctx),
        finalize_cohort("GSE200996_Post", X_sub[post_i].tocsr(), genes, [bcs_sub[i] for i in post_i], sub_m[pt_c].astype(str).iloc[post_i].tolist(), None, **ctx),
    ]
    shutil.rmtree(rdir, ignore_errors=True)
    return out


DISPATCH = {
    "GSE123813": do_gse123813,
    "GSE235863": do_gse235863,
    "GSE169246": do_gse169246,
    "GSE266919": do_gse266919,
    "GSE205506": do_gse205506,
    "GSE236581": do_gse236581,
    "GSE246613": do_gse246613,
    "GSE286827": do_gse286827,
    "GSE314906": do_gse314906,
    "GSE120575": do_gse120575,
    "Bassez2021": do_bassez2021,
    "GSE207422": do_gse207422,
    "GSE200996": do_gse200996,
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("--ref-dir", type=Path, required=True)
    ap.add_argument("--datasets", nargs="+", default=list(DISPATCH.keys()))
    args = ap.parse_args()

    sigs = load_signatures(args.ref_dir)
    sym2ens = load_geneformer_symbol_to_ensembl(args.workdir / "weights" / "geneformer")
    dqc_all = pd.read_csv(args.ref_dir / "data" / "results" / "donor_qc_all.csv")
    t1_ref = pd.read_csv(args.ref_dir / "data" / "results" / "per_cohort_tier1_all_raw.csv")
    t2_ref = pd.read_csv(args.ref_dir / "data" / "results" / "per_cohort_tier2_sensitivity.csv")

    ctx = dict(
        workdir=args.workdir, ref_dir=args.ref_dir, sigs=sigs, sym2ens=sym2ens,
        dqc_all=dqc_all, t1_ref=t1_ref, t2_ref=t2_ref,
    )
    results = []
    for ds in args.datasets:
        print(f"\n================ HARMONIZING {ds} ================", flush=True)
        try:
            r = DISPATCH[ds](ctx)
            results.extend(r)
        except Exception as e:
            print(f"[ERROR] {ds}: {e}", flush=True)
            raise
        gc.collect()
    with open(args.workdir / "harmonized" / "harmonization_summary.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nHARMONIZE_ALL_DONE", flush=True)


if __name__ == "__main__":
    main()
