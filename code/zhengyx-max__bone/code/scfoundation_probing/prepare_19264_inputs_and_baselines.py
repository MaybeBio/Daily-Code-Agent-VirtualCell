#!/usr/bin/env python3
"""Build 19,264-gene scFoundation-aligned count matrices for primary osteosarcoma (7,919 TAMs) and adult solid-tumor bone metastases (20 patients), and run 14-fold LOPO classical linear baselines."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "4"

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import DATA_ROOT, OUTPUT_ROOT, resolve_data_path, resolve_scfoundation_gene_index
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr
from sklearn.decomposition import PCA, TruncatedSVD
from sklearn.preprocessing import StandardScaler

ROOT = DATA_ROOT
OUT = OUTPUT_ROOT / "scfoundation_probing"
INP_DIR = DATA_ROOT / "scfoundation_inputs/mapped_19264"
BASE_DIR = OUTPUT_ROOT / "scfoundation_probing/classical_baselines"
INP_DIR.mkdir(parents=True, exist_ok=True)
BASE_DIR.mkdir(parents=True, exist_ok=True)

A15 = [
    "CSTB", "CTSD", "CD63", "CTSB", "BRI3", "LGALS1", "GAPDH", "ASAH1",
    "S100A11", "TMSB10", "CTSS", "IFITM3", "CD68", "PLD3", "FCGR3A",
]
B5 = ["APOC1", "APOE", "SPP1", "GPNMB", "LGALS3"]
MHCII6 = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]

EXTENDED_NEIGHBORHOOD_EXTRA = [
    "FTL", "FTH1", "FABP5", "FABP4", "CD9", "LIPA", "LAMP1", "LAMP2",
    "ATP6V0D2", "ATP6V1A", "ATP6V1B2", "ATP6V0C", "ATP6V1F", "ATP6V0A1",
    "NPC1", "NPC2", "HEXA", "GLA", "GBA", "TREM2", "TYROBP", "ABCA1", "ABCG1",
    "CD36", "MSR1", "OLR1", "LPL", "PLIN2", "NR1H3", "PPARG", "CTSK", "ACP5", "MMP9",
    "HLA-DQA1", "HLA-DQB1", "HLA-DQA2", "HLA-DQB2", "HLA-DMA", "HLA-DMB",
    "HLA-DOA", "HLA-DOB", "HLA-DRB5", "HLA-A", "HLA-B", "HLA-C", "B2M",
    "TAP1", "TAP2", "TAPBP", "PSMB8", "PSMB9", "CD80", "CD86",
    "C1QA", "C1QB", "C1QC", "STAT1", "IRF1", "CXCL9", "CXCL10",
]

MASK20_SET = sorted(set(A15 + B5))
MASK26_SET = sorted(set(A15 + B5 + MHCII6))
MASK86_SET = sorted(set(MASK26_SET + EXTENDED_NEIGHBORHOOD_EXTRA))


def cosine_sim(u: np.ndarray, v: np.ndarray) -> float:
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    return float(np.dot(u, v) / (nu * nv)) if (nu > 1e-12 and nv > 1e-12) else np.nan


def fit_fast_ridge_dual(Xtr: np.ndarray, y1: np.ndarray, y2: np.ndarray, alphas=(10.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0)):
    """Exact closed-form GCV Ridge supporting both d <= n (primal) and d > n (dual SVD)."""
    n, d = Xtr.shape
    if d <= n:
        G = Xtr.T @ Xtr
        evals, evecs = np.linalg.eigh(G)
        evals = np.maximum(evals, 0.0)
        z1 = evecs.T @ (Xtr.T @ y1)
        z2 = evecs.T @ (Xtr.T @ y2)
        best_w1, best_g1 = None, np.inf
        best_w2, best_g2 = None, np.inf
        for a in alphas:
            inv = 1.0 / (evals + a)
            trH = float(np.sum(evals * inv))
            denom = max(1.0 - trH / n, 1e-4) ** 2
            w1 = evecs @ (z1 * inv)
            g1 = float(np.mean((y1 - Xtr @ w1) ** 2) / denom)
            if g1 < best_g1:
                best_g1, best_w1 = g1, w1
            w2 = evecs @ (z2 * inv)
            g2 = float(np.mean((y2 - Xtr @ w2) ** 2) / denom)
            if g2 < best_g2:
                best_g2, best_w2 = g2, w2
        return best_w1, best_w2
    else:
        K = Xtr @ Xtr.T
        evals, U = np.linalg.eigh(K)
        evals = np.maximum(evals, 0.0)
        uy1 = U.T @ y1
        uy2 = U.T @ y2
        best_c1, best_g1 = None, np.inf
        best_c2, best_g2 = None, np.inf
        for a in alphas:
            inv = 1.0 / (evals + a)
            trH = float(np.sum(evals * inv))
            denom = max(1.0 - trH / n, 1e-4) ** 2
            r1 = y1 - U @ (evals * inv * uy1)
            g1 = float(np.mean(r1 * r1) / denom)
            if g1 < best_g1:
                best_g1, best_c1 = g1, U @ (inv * uy1)
            r2 = y2 - U @ (evals * inv * uy2)
            g2 = float(np.mean(r2 * r2) / denom)
            if g2 < best_g2:
                best_g2, best_c2 = g2, U @ (inv * uy2)
        return Xtr.T @ best_c1, Xtr.T @ best_c2


def build_os_7919_inputs():
    print("=== Building exact 7,919 x 19,264 count matrix for Primary Osteosarcoma ===")
    cells = pd.read_csv(ROOT / "scfoundation_inputs/osteosarcoma_7919/cells.tsv.gz", sep="\t")
    mh_col = cells["MHCII6"].to_numpy(np.float64)
    if not np.isfinite(mh_col).all() and "score_MHCII_associated" in cells.columns:
        mh_col = np.where(np.isfinite(mh_col), mh_col, cells["score_MHCII_associated"].to_numpy(np.float64))
    cells["MHCII6_clean"] = mh_col
    valid = np.isfinite(cells["A15"].to_numpy(np.float64)) & np.isfinite(cells["B5"].to_numpy(np.float64)) & np.isfinite(mh_col)
    cells = cells.loc[valid].reset_index(drop=True)
    assert len(cells) == 7919, f"Expected 7,919 primary OS macrophages, got {len(cells)}"
    plan = json.loads((ROOT / "scfoundation_inputs/osteosarcoma_7919/encoding_plan.json").read_text())
    model_genes = pd.read_csv(resolve_scfoundation_gene_index(), sep="\t")["gene_name"].str.upper().tolist()
    assert len(model_genes) == 19264

    full_rows = [None] * plan["n_cells"]
    for lib in plan["libraries"]:
        X_lib = sp.load_npz(resolve_data_path(lib["counts_mapped"])).tocsr()
        for j, erow in enumerate(lib["embedding_rows"]):
            full_rows[erow] = X_lib.getrow(j)
    X_8751 = sp.vstack(full_rows, format="csr")
    row_idx = cells["embedding_row"].to_numpy(dtype=int)
    X_os = X_8751[row_idx].tocsr()
    assert X_os.shape == (7919, 19264)

    rng15 = np.random.default_rng(20261206)
    X_drop85 = X_os.copy()
    X_drop85.data = rng15.binomial(X_drop85.data.astype(np.int64), 0.15).astype(X_os.dtype)
    X_drop85.eliminate_zeros()

    rng08 = np.random.default_rng(20261207)
    X_drop92 = X_os.copy()
    X_drop92.data = rng08.binomial(X_drop92.data.astype(np.int64), 0.08).astype(X_os.dtype)
    X_drop92.eliminate_zeros()

    sp.save_npz(INP_DIR / "os_7919_19264_counts.npz", X_os)
    sp.save_npz(INP_DIR / "os_7919_19264_drop85_p15.npz", X_drop85)
    sp.save_npz(INP_DIR / "os_7919_19264_drop92_p08.npz", X_drop92)
    cells.to_csv(INP_DIR / "os_7919_cells.tsv.gz", sep="\t", index=False)

    g2i = {g: i for i, g in enumerate(model_genes)}
    mask_defs = {
        "mask20_AB": [g2i[g] for g in MASK20_SET if g in g2i],
        "mask26_dual": [g2i[g] for g in MASK26_SET if g in g2i],
        "mask86_extended": [g2i[g] for g in MASK86_SET if g in g2i],
        "mask20_genes": [g for g in MASK20_SET if g in g2i],
        "mask26_genes": [g for g in MASK26_SET if g in g2i],
        "mask86_genes": [g for g in MASK86_SET if g in g2i],
    }
    assert len(mask_defs["mask26_dual"]) == 26, f"Expected 26 mapped genes, got {len(mask_defs['mask26_dual'])}"
    print(f"Mapped mask counts on 19,264 axis: mask20={len(mask_defs['mask20_AB'])}, mask26={len(mask_defs['mask26_dual'])}, mask_extended={len(mask_defs['mask86_extended'])}")
    return cells, X_os, X_drop85, X_drop92, model_genes, mask_defs


def build_bmet_20patients_inputs(model_genes: list[str]):
    print("\n=== Building exact 19,264-gene count matrix for 20 Adult Bone-Metastasis Patients (GSE266330 + GSE202813) ===")
    g2m = {g: i for i, g in enumerate(model_genes)}

    gse26_cells = pd.read_csv(OUTPUT_ROOT / "bone_metastasis/gse266330_strict_myeloid_scored_cells.tsv.gz", sep="\t", low_memory=False)
    gse26_mac = gse26_cells[
        (gse26_cells["clinical_eligibility_review"] == "bone_site_recorded_provisional")
        & (gse26_cells["macrophage_like_marker_support"].astype(str) == "True")
    ].copy()
    vc26 = gse26_mac["patient_id"].value_counts()
    keep_p26 = set(vc26[vc26 >= 30].index)
    gse26_mac = gse26_mac[gse26_mac["patient_id"].isin(keep_p26)].copy().reset_index(drop=True)

    rows_26 = []
    meta_26 = []
    for sample_id, grp in gse26_mac.groupby("sample_id", sort=False):
        ad_s = ad.read_h5ad(DATA_ROOT / "bone_metastasis/processed_counts" / sample_id / "review_counts.h5ad")
        obs_n = pd.Index(ad_s.obs_names).astype(str)
        bcs = grp["cell_id"].str.split(":", n=1).str[1].to_numpy()
        idx = obs_n.get_indexer(grp["cell_id"].to_numpy()) if obs_n[0].startswith("GSM") else obs_n.get_indexer(bcs)
        assert (idx >= 0).all()

        var = ad_s.var
        sym_col = next((c for c in ["recorded_symbol_upper", "gene_symbols", "gene_symbol", "feature_name", "symbol", "gene"] if c in var.columns), None)
        syms = (var[sym_col] if sym_col else pd.Index(ad_s.var_names)).astype(str).str.strip().str.upper().to_numpy()
        is_rna = var["feature_types"].astype(str).str.contains("Gene Expression|RNA", case=False, na=True).to_numpy() if "feature_types" in var.columns else np.ones(len(syms), dtype=bool)
        s_cnt = pd.Series(syms[is_rna]).value_counts()
        uniq = set(s_cnt[s_cnt == 1].index)
        lookup = {syms[j]: j for j in np.where(is_rna)[0] if syms[j] in uniq}

        X_sub = ad_s.X[idx, :]
        X_sub = X_sub.tocsr() if sp.issparse(X_sub) else sp.csr_matrix(X_sub)
        tgt = np.array([g2m[g] for g in lookup if g in g2m], dtype=int)
        src = np.array([lookup[model_genes[t]] for t in tgt], dtype=int)
        coo = X_sub[:, src].tocoo()
        X_mapped = sp.csr_matrix((coo.data, (coo.row, tgt[coo.col])), shape=(len(grp), 19264))
        rows_26.append(X_mapped)
        g_meta = grp[["cell_id", "sample_id", "patient_id", "cancer.id", "cancer", "Anatomy", "Lesion", "total_counts", "mt_pct", "A15", "B5", "MHCII6", "Hypoxia_Glycolysis_NonGAPDH", "IFNG_Response_NonMHCII"]].copy()
        g_meta["cohort"] = "GSE266330"
        meta_26.append(g_meta)

    exp = pd.read_csv(ROOT / "scfoundation_inputs/bone_metastasis_embeddings/cell_axis.tsv.gz", sep="\t", low_memory=False)
    scored_20 = pd.read_csv(OUTPUT_ROOT / "bone_metastasis/gse202813_gse149201_scored.tsv.gz", sep="\t")
    sub20 = scored_20[(scored_20["resource_id"] == "GSE202813") & (scored_20["observed_supported_myeloid_subtype"] == "macrophage") & (scored_20["tissue_site"] == "tumor")].copy()
    vc20 = sub20["patient_key"].value_counts()
    keep_p20 = set(vc20[vc20 >= 30].index)
    sub20 = sub20[sub20["patient_key"].isin(keep_p20)].merge(
        exp[["cell_id", "native_unique_h5ad_row", "native_unique_counts_path"]], on="cell_id", how="inner"
    )

    rows_20 = []
    meta_20 = []
    for h5_str, grp in sub20.groupby("native_unique_counts_path", sort=False):
        ad_s = ad.read_h5ad(resolve_data_path(h5_str))
        r_idx = grp["native_unique_h5ad_row"].to_numpy(dtype=int)
        syms = pd.Index(ad_s.var_names).astype(str).str.strip().str.upper().to_numpy()
        s_cnt = pd.Series(syms).value_counts()
        uniq = set(s_cnt[s_cnt == 1].index)
        lookup = {syms[j]: j for j in range(len(syms)) if syms[j] in uniq}
        X_sub = ad_s.X[r_idx, :].tocsr()
        tgt = np.array([g2m[g] for g in lookup if g in g2m], dtype=int)
        src = np.array([lookup[model_genes[t]] for t in tgt], dtype=int)
        coo = X_sub[:, src].tocoo()
        X_mapped = sp.csr_matrix((coo.data, (coo.row, tgt[coo.col])), shape=(len(grp), 19264))
        rows_20.append(X_mapped)
        g_meta = pd.DataFrame({
            "cell_id": grp["cell_id"].values,
            "sample_id": grp["library_id"].values,
            "patient_id": grp["patient_key"].values,
            "cancer.id": grp["patient_key"].str.split(":").str[1].values,
            "cancer": "RCC",
            "Anatomy": "Bone metastasis",
            "Lesion": "Osteolytic",
            "total_counts": grp["native_total_RNA_counts"].astype(float).values,
            "mt_pct": grp["native_recorded_MT_percent"].astype(float).values,
            "A15": grp["A15"].values,
            "B5": grp["B5"].values,
            "MHCII6": grp["MHCII6"].values,
            "Hypoxia_Glycolysis_NonGAPDH": grp["Hypoxia_Glycolysis_NonGAPDH"].values,
            "IFNG_Response_NonMHCII": grp["IFNG_Response_NonMHCII"].values,
            "cohort": "GSE202813",
            "archived_scf_row": grp["embedding_row"].astype(int).values,
        })
        meta_20.append(g_meta)

    X_bmet = sp.vstack(rows_26 + rows_20, format="csr")
    df_bmet = pd.concat(meta_26 + meta_20, ignore_index=True)
    assert X_bmet.shape == (len(df_bmet), 19264)
    assert (np.asarray(X_bmet.sum(axis=1)).ravel() > 0).all()
    sp.save_npz(INP_DIR / "bmet_20patients_19264_counts.npz", X_bmet)
    df_bmet.to_csv(INP_DIR / "bmet_20patients_cells.tsv.gz", sep="\t", index=False)
    print(f"Saved Adult Bone-Metastasis Macrophages: {len(df_bmet)} cells across {df_bmet['patient_id'].nunique()} patients")
    return df_bmet, X_bmet


def run_classical_lopo_benchmarks(cells: pd.DataFrame, X_os: sp.csr_matrix, X_drop85: sp.csr_matrix, X_drop92: sp.csr_matrix, mask_defs: dict):
    print("\n=== Running 14-Fold LOPO Classical Baselines vs Precomputed scFoundation (Full & Mask-20) ===")
    emb_full = np.load(ROOT / "scfoundation_inputs/osteosarcoma_embeddings/full_expression/cell_embeddings.npy")[cells["embedding_row"].to_numpy(int)].astype(np.float64)
    emb_m20 = np.load(ROOT / "scfoundation_inputs/osteosarcoma_embeddings/A15_B5_masked_input/cell_embeddings.npy")[cells["embedding_row"].to_numpy(int)].astype(np.float64)

    ab_raw = 0.5 * (cells["A15"].to_numpy(np.float64) + cells["B5"].to_numpy(np.float64))
    mh_raw = cells["MHCII6"].to_numpy(np.float64)
    if not np.isfinite(mh_raw).all() and "score_MHCII_associated" in cells.columns:
        mh_raw = np.where(np.isfinite(mh_raw), mh_raw, cells["score_MHCII_associated"].to_numpy(np.float64))

    ab_wz = np.zeros(len(cells))
    mh_wz = np.zeros(len(cells))
    pkeys = cells["patient_key"].to_numpy()
    patients = cells["patient_key"].unique().tolist()
    for pk in patients:
        m = (pkeys == pk)
        ab_wz[m] = (ab_raw[m] - ab_raw[m].mean()) / max(ab_raw[m].std(ddof=1), 1e-8)
        mh_wz[m] = (mh_raw[m] - mh_raw[m].mean()) / max(mh_raw[m].std(ddof=1), 1e-8)

    def make_masked_logcp10k(X_cnt: sp.csr_matrix, mask_cols: list[int]) -> sp.csr_matrix:
        Xm = X_cnt.tolil(copy=True)
        if mask_cols:
            Xm[:, mask_cols] = 0
        Xm = Xm.tocsr().astype(np.float64)
        tot = np.asarray(Xm.sum(axis=1)).ravel()
        inv = np.where(tot > 0, 10000.0 / tot, 0.0)
        Xn = sp.diags(inv) @ Xm
        Xn.data = np.log1p(Xn.data)
        return Xn

    conditions = [
        ("Full", X_os, []),
        ("Mask20_AB", X_os, mask_defs["mask20_AB"]),
        ("Mask26_Dual", X_os, mask_defs["mask26_dual"]),
        ("Mask86_Extended", X_os, mask_defs["mask86_extended"]),
        ("Mask26_Drop85", X_drop85, mask_defs["mask26_dual"]),
        ("Mask26_Drop92", X_drop92, mask_defs["mask26_dual"]),
    ]

    summary_rows = []
    patient_rows = []

    def eval_predictions(method_name, cond_name, pred_ab, pred_mh, w_ab_list, w_mh_list, cos_folds):
        w_ab_m = np.mean(w_ab_list, axis=0)
        w_mh_m = np.mean(w_mh_list, axis=0)
        cos_glob = cosine_sim(w_ab_m, w_mh_m) if w_ab_list[0].shape == w_mh_list[0].shape else float(np.median(cos_folds))
        ang_glob = float(np.degrees(np.arccos(np.clip(cos_glob, -1.0, 1.0))))
        ang_folds = [float(np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))) for c in cos_folds]

        r_ab_pts, r_mh_pts, r_ab_lowu, r_mh_lowu = [], [], [], []
        tot_u = cells["native_total_RNA_counts"].to_numpy(np.float64)
        for pk in patients:
            m = (pkeys == pk)
            if m.sum() < 50:
                continue
            ra = float(spearmanr(ab_raw[m], pred_ab[m]).statistic)
            rm = float(spearmanr(mh_raw[m], pred_mh[m]).statistic)
            q33 = np.quantile(tot_u[m], 1.0 / 3.0)
            mlo = m & (tot_u <= q33)
            ra_lo = float(spearmanr(ab_raw[mlo], pred_ab[mlo]).statistic) if mlo.sum() >= 20 else np.nan
            rm_lo = float(spearmanr(mh_raw[mlo], pred_mh[mlo]).statistic) if mlo.sum() >= 20 else np.nan
            r_ab_pts.append(ra); r_mh_pts.append(rm)
            r_ab_lowu.append(ra_lo); r_mh_lowu.append(rm_lo)
            patient_rows.append({
                "method": method_name, "condition": cond_name, "patient_key": pk,
                "oof_rho_AB": ra, "oof_rho_MHCII": rm,
                "oof_rho_AB_lowUMI_tertile": ra_lo, "oof_rho_MHCII_lowUMI_tertile": rm_lo,
            })

        summary_rows.append({
            "method": method_name, "condition": cond_name,
            "med_rho_AB": float(np.median(r_ab_pts)),
            "iqr_rho_AB": float(np.quantile(r_ab_pts, 0.75) - np.quantile(r_ab_pts, 0.25)),
            "med_rho_MHCII": float(np.median(r_mh_pts)),
            "iqr_rho_MHCII": float(np.quantile(r_mh_pts, 0.75) - np.quantile(r_mh_pts, 0.25)),
            "harmonic_dual_rho": float(2 * np.median(r_ab_pts) * np.median(r_mh_pts) / max(np.median(r_ab_pts) + np.median(r_mh_pts), 1e-8)),
            "med_rho_AB_lowUMI": float(np.nanmedian(r_ab_lowu)),
            "med_rho_MHCII_lowUMI": float(np.nanmedian(r_mh_lowu)),
            "cos_global": cos_glob,
            "angle_deg_global": ang_glob,
            "angle_deg_fold_med": float(np.median(ang_folds)),
            "angle_deg_fold_iqr": float(np.quantile(ang_folds, 0.75) - np.quantile(ang_folds, 0.25)),
        })

    for cname, emb in [("Full", emb_full), ("Mask20_AB", emb_m20)]:
        p_ab, p_mh = np.zeros(len(cells)), np.zeros(len(cells))
        wa_l, wm_l, cf_l = [], [], []
        for pk in patients:
            te = (pkeys == pk); tr = ~te
            sc = StandardScaler().fit(emb[tr])
            Xtr, Xte = sc.transform(emb[tr]), sc.transform(emb[te])
            wa, wm = fit_fast_ridge_dual(Xtr, ab_wz[tr], mh_wz[tr], alphas=(300.0, 1000.0, 3000.0, 10000.0))
            p_ab[te] = Xte @ wa; p_mh[te] = Xte @ wm
            wa_l.append(wa); wm_l.append(wm); cf_l.append(cosine_sim(wa, wm))
        eval_predictions("scFoundation_3072D", cname, p_ab, p_mh, wa_l, wm_l, cf_l)

    for cname, X_src, mcols in conditions:
        Xn = make_masked_logcp10k(X_src, mcols)
        X_dense = Xn.toarray()
        keep_g = np.where(X_dense.var(axis=0) > 1e-10)[0]
        Xd = X_dense[:, keep_g]

        p_ab_hvg, p_mh_hvg = np.zeros(len(cells)), np.zeros(len(cells))
        wa_hvg, wm_hvg, cf_hvg = [], [], []
        p_ab_svd, p_mh_svd = np.zeros(len(cells)), np.zeros(len(cells))
        wa_svd, wm_svd, cf_svd = [], [], []
        p_ab_dir, p_mh_dir = np.zeros(len(cells)), np.zeros(len(cells))
        wa_dir, wm_dir, cf_dir = [], [], []

        for pk in patients:
            te = (pkeys == pk); tr = ~te
            Xtr_raw, Xte_raw = Xd[tr], Xd[te]
            v_tr = Xtr_raw.var(axis=0)

            top2000 = np.argsort(v_tr)[::-1][:2000]
            sc_h = StandardScaler().fit(Xtr_raw[:, top2000])
            pca30 = PCA(n_components=30, random_state=42).fit(sc_h.transform(Xtr_raw[:, top2000]))
            sc_z = StandardScaler().fit(pca30.transform(sc_h.transform(Xtr_raw[:, top2000])))
            Ztr_h = sc_z.transform(pca30.transform(sc_h.transform(Xtr_raw[:, top2000])))
            Zte_h = sc_z.transform(pca30.transform(sc_h.transform(Xte_raw[:, top2000])))
            wa, wm = fit_fast_ridge_dual(Ztr_h, ab_wz[tr], mh_wz[tr], alphas=(1.0, 10.0, 100.0, 300.0, 1000.0))
            p_ab_hvg[te] = Zte_h @ wa; p_mh_hvg[te] = Zte_h @ wm
            g_wa = np.zeros(Xd.shape[1]); g_wm = np.zeros(Xd.shape[1])
            g_wa[top2000] = (pca30.components_.T @ (wa / np.maximum(sc_z.scale_, 1e-8))) / np.maximum(sc_h.scale_, 1e-8)
            g_wm[top2000] = (pca30.components_.T @ (wm / np.maximum(sc_z.scale_, 1e-8))) / np.maximum(sc_h.scale_, 1e-8)
            wa_hvg.append(g_wa); wm_hvg.append(g_wm); cf_hvg.append(cosine_sim(wa, wm))

            svd30 = TruncatedSVD(n_components=30, random_state=42).fit(Xn[tr])
            sc_s = StandardScaler().fit(svd30.transform(Xn[tr]))
            Ztr_s = sc_s.transform(svd30.transform(Xn[tr]))
            Zte_s = sc_s.transform(svd30.transform(Xn[te]))
            was, wms = fit_fast_ridge_dual(Ztr_s, ab_wz[tr], mh_wz[tr], alphas=(1.0, 10.0, 100.0, 300.0, 1000.0))
            p_ab_svd[te] = Zte_s @ was; p_mh_svd[te] = Zte_s @ wms
            wa_svd.append(svd30.components_.T @ (was / np.maximum(sc_s.scale_, 1e-8)))
            wm_svd.append(svd30.components_.T @ (wms / np.maximum(sc_s.scale_, 1e-8)))
            cf_svd.append(cosine_sim(was, wms))

            top3072 = np.argsort(v_tr)[::-1][:3072]
            sc_d = StandardScaler().fit(Xtr_raw[:, top3072])
            Ztr_d = sc_d.transform(Xtr_raw[:, top3072])
            Zte_d = sc_d.transform(Xte_raw[:, top3072])
            wad, wmd = fit_fast_ridge_dual(Ztr_d, ab_wz[tr], mh_wz[tr], alphas=(300.0, 1000.0, 3000.0, 10000.0))
            p_ab_dir[te] = Zte_d @ wad; p_mh_dir[te] = Zte_d @ wmd
            g_wad = np.zeros(Xd.shape[1]); g_wmd = np.zeros(Xd.shape[1])
            g_wad[top3072] = wad; g_wmd[top3072] = wmd
            wa_dir.append(g_wad); wm_dir.append(g_wmd); cf_dir.append(cosine_sim(wad, wmd))

        eval_predictions("HVG2000_PCA30_Ridge", cname, p_ab_hvg, p_mh_hvg, wa_hvg, wm_hvg, cf_hvg)
        eval_predictions("TruncatedSVD30_Ridge", cname, p_ab_svd, p_mh_svd, wa_svd, wm_svd, cf_svd)
        eval_predictions("Direct3072_Gene_Ridge", cname, p_ab_dir, p_mh_dir, wa_dir, wm_dir, cf_dir)

    df_sum = pd.DataFrame(summary_rows)
    df_pt = pd.DataFrame(patient_rows)
    df_sum.to_csv(BASE_DIR / "classical_baseline_summary.tsv", sep="\t", index=False)
    df_pt.to_csv(BASE_DIR / "classical_baseline_patient_metrics.tsv", sep="\t", index=False)
    print("\n=== Classical Baseline Summary Table ===")
    print(df_sum[["method", "condition", "med_rho_AB", "med_rho_MHCII", "med_rho_AB_lowUMI", "med_rho_MHCII_lowUMI", "angle_deg_global", "angle_deg_fold_med"]].to_string(index=False))


if __name__ == "__main__":
    cells, X_os, X_drop85, X_drop92, model_genes, mask_defs = build_os_7919_inputs()
    build_bmet_20patients_inputs(model_genes)
    run_classical_lopo_benchmarks(cells, X_os, X_drop85, X_drop92, mask_defs)
