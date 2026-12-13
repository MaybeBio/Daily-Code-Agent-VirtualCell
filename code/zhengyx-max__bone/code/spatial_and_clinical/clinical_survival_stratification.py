#!/usr/bin/env python3
"""Single-axis Mask-20 scFoundation latent attribution and multivariable clinical survival stratification across TARGET-OS (n=84) and GSE21257 (n=53)."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "4"

import gzip
import json
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import CONFIG_DIR, DATA_ROOT, OUTPUT_ROOT
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr, mannwhitneyu, norm
from sklearn.preprocessing import StandardScaler
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test

ROOT = DATA_ROOT
OUT_DIR = OUTPUT_ROOT / "spatial_and_clinical/clinical_survival"
OUT_DIR.mkdir(parents=True, exist_ok=True)

A15 = [
    "CSTB", "CTSD", "CD63", "CTSB", "BRI3", "LGALS1", "GAPDH", "ASAH1",
    "S100A11", "TMSB10", "CTSS", "IFITM3", "CD68", "PLD3", "FCGR3A",
]
B5 = ["APOC1", "APOE", "SPP1", "GPNMB", "LGALS3"]
MHCII6 = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]
C1Q3 = ["C1QA", "C1QB", "C1QC"]
IFNG5 = ["IFNG", "STAT1", "IRF1", "CXCL9", "CXCL10"]
OC3 = ["CTSK", "ACP5", "MMP9"]
HYP6 = ["SLC2A1", "LDHA", "VEGFA", "ENO1", "ADM", "NDRG1"]


def cosine_sim(u: np.ndarray, v: np.ndarray) -> float:
    nu = np.linalg.norm(u)
    nv = np.linalg.norm(v)
    if nu <= 1e-12 or nv <= 1e-12:
        return np.nan
    return float(np.dot(u, v) / (nu * nv))


def run_part4a_scfoundation():
    cells = pd.read_csv(ROOT / "scfoundation_inputs/osteosarcoma_7919/cells.tsv.gz", sep="\t")
    genes = pd.read_csv(ROOT / "scfoundation_inputs/osteosarcoma_7919/genes.tsv", sep="\t")
    mat = sp.load_npz(ROOT / "scfoundation_inputs/osteosarcoma_7919/logcp10k.npz").tocsr()

    emb_full = np.load(ROOT / "scfoundation_inputs/osteosarcoma_embeddings/full_expression/cell_embeddings.npy")
    emb_mask = np.load(ROOT / "scfoundation_inputs/osteosarcoma_embeddings/A15_B5_masked_input/cell_embeddings.npy")
    assert emb_full.shape == emb_mask.shape == (len(cells), 3072)

    row_idx = cells["embedding_row"].to_numpy(dtype=int)
    emb_full = emb_full[row_idx].astype(np.float64)
    emb_mask = emb_mask[row_idx].astype(np.float64)

    ab_raw = 0.5 * (cells["A15"].to_numpy(dtype=np.float64) + cells["B5"].to_numpy(dtype=np.float64))
    mh_raw = cells["MHCII6"].to_numpy(dtype=np.float64)
    if not np.isfinite(mh_raw).all() and "score_MHCII_associated" in cells.columns:
        alt_mh = cells["score_MHCII_associated"].to_numpy(dtype=np.float64)
        mh_raw = np.where(np.isfinite(mh_raw), mh_raw, alt_mh)
    valid_both = np.isfinite(ab_raw) & np.isfinite(mh_raw)
    if not valid_both.all():
        print(f"[Mask20-Probing] Filtering {int((~valid_both).sum())} cells with NaN in A15/B5/MHCII6; keeping {int(valid_both.sum())} cells.")
        cells = cells.loc[valid_both].reset_index(drop=True)
        emb_full = emb_full[valid_both]
        emb_mask = emb_mask[valid_both]
        mat = mat[valid_both, :]
        ab_raw = ab_raw[valid_both]
        mh_raw = mh_raw[valid_both]

    ab_wz = np.zeros(len(cells))
    mh_wz = np.zeros(len(cells))
    for _, idx in cells.groupby("patient_key").groups.items():
        ii = np.asarray(list(idx))
        for src, dst in [(ab_raw, ab_wz), (mh_raw, mh_wz)]:
            v = src[ii]
            dst[ii] = (v - v.mean()) / max(v.std(ddof=1), 1e-8)

    patients = cells["patient_key"].unique().tolist()
    pred_ab_masked = np.zeros(len(cells))
    pred_mh_masked = np.zeros(len(cells))
    pred_ab_full = np.zeros(len(cells))
    pred_mh_full = np.zeros(len(cells))

    w_ab_list, w_mh_list, cos_folds = [], [], []
    alphas = np.array([300.0, 1000.0, 3000.0, 10000.0])

    def fit_fast_ridge(Xtr: np.ndarray, y1: np.ndarray, y2: np.ndarray):
        n_tr = Xtr.shape[0]
        G = Xtr.T @ Xtr
        evals, evecs = np.linalg.eigh(G)
        evals = np.maximum(evals, 0.0)
        z1 = evecs.T @ (Xtr.T @ y1)
        z2 = evecs.T @ (Xtr.T @ y2)
        best_w1, best_gcv1 = None, np.inf
        best_w2, best_gcv2 = None, np.inf
        for a in alphas:
            inv = 1.0 / (evals + a)
            trH = float(np.sum(evals * inv))
            denom = max(1.0 - trH / n_tr, 1e-4) ** 2
            w1 = evecs @ (z1 * inv)
            r1 = y1 - Xtr @ w1
            gcv1 = float(np.mean(r1 * r1) / denom)
            if gcv1 < best_gcv1:
                best_gcv1 = gcv1; best_w1 = w1
            w2 = evecs @ (z2 * inv)
            r2 = y2 - Xtr @ w2
            gcv2 = float(np.mean(r2 * r2) / denom)
            if gcv2 < best_gcv2:
                best_gcv2 = gcv2; best_w2 = w2
        return best_w1, best_w2

    for pkey in patients:
        te = (cells["patient_key"].to_numpy() == pkey)
        tr = ~te
        sc_m = StandardScaler().fit(emb_mask[tr])
        Xtr_m, Xte_m = sc_m.transform(emb_mask[tr]), sc_m.transform(emb_mask[te])

        w_ab_m, w_mh_m = fit_fast_ridge(Xtr_m, ab_wz[tr], mh_wz[tr])
        pred_ab_masked[te] = Xte_m @ w_ab_m
        pred_mh_masked[te] = Xte_m @ w_mh_m
        w_ab_list.append(w_ab_m)
        w_mh_list.append(w_mh_m)
        cos_folds.append(cosine_sim(w_ab_m, w_mh_m))

        sc_f = StandardScaler().fit(emb_full[tr])
        Xtr_f, Xte_f = sc_f.transform(emb_full[tr]), sc_f.transform(emb_full[te])
        w_ab_f, w_mh_f = fit_fast_ridge(Xtr_f, ab_wz[tr], mh_wz[tr])
        pred_ab_full[te] = Xte_f @ w_ab_f
        pred_mh_full[te] = Xte_f @ w_mh_f

    w_ab_mean = np.mean(w_ab_list, axis=0)
    w_mh_mean = np.mean(w_mh_list, axis=0)
    cos_global = cosine_sim(w_ab_mean, w_mh_mean)

    p_perf = []
    for pkey in patients:
        m = (cells["patient_key"].to_numpy() == pkey)
        if m.sum() < 50:
            continue
        p_perf.append({
            "patient_key": pkey,
            "n_cells": int(m.sum()),
            "oof_rho_AB_from_masked": float(spearmanr(ab_raw[m], pred_ab_masked[m]).statistic),
            "oof_rho_AB_from_full": float(spearmanr(ab_raw[m], pred_ab_full[m]).statistic),
            "oof_rho_MHCII_from_masked": float(spearmanr(mh_raw[m], pred_mh_masked[m]).statistic),
            "oof_rho_MHCII_from_full": float(spearmanr(mh_raw[m], pred_mh_full[m]).statistic),
            "oof_rho_predAB_vs_predMHCII_masked": float(spearmanr(pred_ab_masked[m], pred_mh_masked[m]).statistic),
        })
    df_pperf = pd.DataFrame(p_perf)
    df_pperf.to_csv(OUT_DIR / "probe4a_scfoundation_lopo_patient_metrics.tsv", sep="\t", index=False)

    gene_names = genes["gene"].astype(str).to_numpy()
    mean_expr = np.asarray(mat.mean(axis=0)).ravel()
    expr_idx = np.where(mean_expr > 0.08)[0]

    centered_pred_ab = np.zeros(len(cells))
    centered_pred_mh = np.zeros(len(cells))
    for _, idx in cells.groupby("patient_key").groups.items():
        ii = np.asarray(list(idx))
        v1 = pred_ab_masked[ii]
        v2 = pred_mh_masked[ii]
        centered_pred_ab[ii] = (v1 - v1.mean()) / max(v1.std(ddof=1), 1e-8)
        centered_pred_mh[ii] = (v2 - v2.mean()) / max(v2.std(ddof=1), 1e-8)

    X_sub = mat[:, expr_idx].toarray()
    X_c = np.zeros_like(X_sub)
    for _, idx in cells.groupby("patient_key").groups.items():
        ii = np.asarray(list(idx))
        blk = X_sub[ii, :]
        mu = blk.mean(axis=0, keepdims=True)
        sd = np.maximum(blk.std(axis=0, ddof=1, keepdims=True), 1e-8)
        X_c[ii, :] = (blk - mu) / sd

    r_ab_vec = (X_c.T @ centered_pred_ab) / len(cells)
    r_mh_vec = (X_c.T @ centered_pred_mh) / len(cells)

    attr_rows = []
    for pos, j in enumerate(expr_idx):
        g = gene_names[j]
        attr_rows.append({
            "gene": g,
            "in_A15_B5": g in (A15 + B5),
            "in_MHCII6": g in MHCII6,
            "r_with_masked_scF_AB_axis": float(r_ab_vec[pos]),
            "r_with_masked_scF_MHCII_axis": float(r_mh_vec[pos]),
            "orthogonality_gap": float(abs(r_ab_vec[pos]) - abs(r_mh_vec[pos])),
        })
    df_attr = pd.DataFrame(attr_rows).sort_values("r_with_masked_scF_AB_axis", ascending=False)
    df_attr.to_csv(OUT_DIR / "probe4a_scfoundation_latent_gene_drivers.tsv", sep="\t", index=False)

    return {
        "n_cells": int(len(cells)),
        "embedding_dim": 3072,
        "cosine_sim_wAB_vs_wMHCII_global": float(cos_global),
        "cosine_sim_wAB_vs_wMHCII_fold_median": float(np.median(cos_folds)),
        "lopo_median_rho_AB_masked": float(df_pperf["oof_rho_AB_from_masked"].median()),
        "lopo_median_rho_AB_full": float(df_pperf["oof_rho_AB_from_full"].median()),
        "lopo_median_rho_MHCII_masked": float(df_pperf["oof_rho_MHCII_from_masked"].median()),
        "lopo_median_rho_MHCII_full": float(df_pperf["oof_rho_MHCII_from_full"].median()),
        "top20_nonA15B5_drivers_of_masked_AB_axis": df_attr[~df_attr["in_A15_B5"]].head(20).to_dict("records"),
        "top15_nonMHCII6_drivers_of_masked_MHCII_axis": df_attr[~df_attr["in_MHCII6"]].sort_values("r_with_masked_scF_MHCII_axis", ascending=False).head(15).to_dict("records"),
        "top10_neg_MHCII_axis": df_attr.sort_values("r_with_masked_scF_MHCII_axis", ascending=True).head(10).to_dict("records"),
    }


def extract_cohort_matrix(cohort_name: str, matrix_path: Path, probe_to_gene: dict, target_genes: list) -> pd.DataFrame:
    needed_probes = {pid for pid, g in probe_to_gene.items() if g in target_genes}
    rows = []
    sample_ids = None
    in_table = (cohort_name == "TARGET-OS")
    with gzip.open(matrix_path, "rt", errors="ignore") as f:
        for line in f:
            s = line.strip("\r\n")
            if not s:
                continue
            if s.startswith("!series_matrix_table_begin"):
                in_table = True; continue
            if s.startswith("!series_matrix_table_end"):
                break
            if not in_table:
                continue
            parts = [p.strip('"') for p in s.split("\t")]
            if sample_ids is None:
                sample_ids = parts[1:]
                continue
            pid = parts[0]
            if pid in needed_probes:
                vals = np.array([float(x) if x not in ("NA", "", "null", "nan") else np.nan for x in parts[1:]], dtype=np.float64)
                rows.append((probe_to_gene[pid], vals))

    gene_vecs = {}
    by_g = {}
    for g, v in rows:
        by_g.setdefault(g, []).append(v)
    for g, vs in by_g.items():
        gene_vecs[g] = np.nanmedian(np.stack(vs, axis=0), axis=0)
    df = pd.DataFrame(gene_vecs, index=sample_ids)
    df.index.name = "expression_sample_id"
    return df.reset_index()


def parse_gpl14951_soft(soft_path: Path) -> dict:
    p2g = {}
    with gzip.open(soft_path, "rt", errors="ignore") as f:
        in_pt = False; hdr = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_pt = True; continue
            if line.startswith("!platform_table_end"):
                break
            if in_pt:
                parts = line.rstrip("\r\n").split("\t")
                if hdr is None:
                    hdr = parts
                    id_i = hdr.index("ID")
                    sym_i = hdr.index("Symbol") if "Symbol" in hdr else hdr.index("ILMN_Gene")
                else:
                    if len(parts) > max(id_i, sym_i):
                        sym = parts[sym_i].strip()
                        if sym and "///" not in sym and ";" not in sym:
                            p2g[parts[id_i].strip()] = sym
    return p2g


def score_bulk_signatures(expr_df: pd.DataFrame) -> pd.DataFrame:
    df = expr_df[["expression_sample_id"]].copy()
    gene_cols = [c for c in expr_df.columns if c != "expression_sample_id"]
    Z = expr_df[gene_cols].apply(lambda col: (col - col.mean()) / max(col.std(ddof=1), 1e-8))

    def sig(gl):
        present = [g for g in gl if g in Z.columns]
        if not present:
            return pd.Series(np.nan, index=Z.index), 0
        raw = Z[present].mean(axis=1)
        return (raw - raw.mean()) / max(raw.std(ddof=1), 1e-8), len(present)

    df["A15_z"], n_a15 = sig(A15)
    df["B5_z"], n_b5 = sig(B5)
    df["AB_z"], _ = sig(A15 + B5)
    df["MHCII6_z"], n_mh = sig(MHCII6)
    df["C1Q3_z"], n_c1q = sig(C1Q3)
    df["IFNG_sig_z"], _ = sig(IFNG5)
    df["OC_sig_z"], _ = sig(OC3)
    df["Hypoxia_sig_z"], _ = sig(HYP6)

    raw_dec = df["B5_z"] - df["MHCII6_z"]
    df["Decoupling_B5_minus_MHCII6_z"] = (raw_dec - raw_dec.mean()) / max(raw_dec.std(ddof=1), 1e-8)

    raw_dec_ab = df["AB_z"] - df["MHCII6_z"]
    df["Decoupling_AB_minus_MHCII6_z"] = (raw_dec_ab - raw_dec_ab.mean()) / max(raw_dec_ab.std(ddof=1), 1e-8)

    slope_b = np.cov(df["B5_z"], df["MHCII6_z"])[0, 1] / max(np.var(df["B5_z"], ddof=1), 1e-8)
    resid = df["MHCII6_z"] - slope_b * df["B5_z"]
    df["MHCII6_resid_on_B5_z"] = (resid - resid.mean()) / max(resid.std(ddof=1), 1e-8)

    b5_hi = df["B5_z"] >= df["B5_z"].median()
    mh_hi = df["MHCII6_z"] >= df["MHCII6_z"].median()
    df["Quadrant"] = np.where(
        b5_hi & ~mh_hi, "B5hi_MHCIIlo_Decoupled",
        np.where(b5_hi & mh_hi, "B5hi_MHCIIhi_Coupled",
                 np.where(~b5_hi & mh_hi, "B5lo_MHCIIhi", "B5lo_MHCIIlo"))
    )
    df["is_B5hi_Decoupled"] = (b5_hi & ~mh_hi).astype(float)
    df["is_B5hi_Coupled"] = (b5_hi & mh_hi).astype(float)
    df.attrs["coverage"] = {"A15": n_a15, "B5": n_b5, "MHCII6": n_mh, "C1Q3": n_c1q}
    return df


def fit_cox(df: pd.DataFrame, time_col: str, event_col: str, covs: list, label: str, cohort: str, endpoint: str) -> list:
    sub = df[[time_col, event_col] + covs].dropna().astype(float)
    sub = sub[sub[time_col] > 0].copy()
    if len(sub) < 15 or sub[event_col].sum() < 5:
        return []
    rows = []
    try:
        cph = CoxPHFitter(penalizer=0.01)
        cph.fit(sub, duration_col=time_col, event_col=event_col, show_progress=False)
        for cov in covs:
            r = cph.summary.loc[cov]
            rows.append({
                "cohort": cohort,
                "endpoint": endpoint,
                "model_label": label,
                "covariate": cov,
                "n": int(len(sub)),
                "events": int(sub[event_col].sum()),
                "coef": float(r["coef"]),
                "se": float(r["se(coef)"]),
                "HR": float(r["exp(coef)"]),
                "CI_low": float(r["exp(coef) lower 95%"]),
                "CI_high": float(r["exp(coef) upper 95%"]),
                "p": float(r["p"]),
            })
    except Exception as e:
        rows.append({"cohort": cohort, "endpoint": endpoint, "model_label": label, "covariate": ",".join(covs), "n": len(sub), "events": int(sub[event_col].sum()), "p": np.nan, "error": str(e)})
    return rows


def run_part4b_clinical():
    target_genes = sorted(set(A15 + B5 + MHCII6 + C1Q3 + IFNG5 + OC3 + HYP6))
    clin_all = pd.read_csv(ROOT / "clinical_cohorts/TARGET-OS/patient_specimen_expression_clinical.tsv", sep="\t", keep_default_na=False)
    roster = pd.read_csv(CONFIG_DIR / "clinical_survival_rosters.tsv", sep="\t", keep_default_na=False)

    gmap_t = pd.read_csv(ROOT / "clinical_cohorts/feature_maps/GENCODEv36_literal_feature_map.tsv.gz", sep="\t")
    gmap_t = gmap_t[gmap_t["mapping_eligible"].astype(str).str.lower().eq("true")]
    p2g_t = dict(zip(gmap_t["native_feature_id"], gmap_t["single_literal_symbol"]))
    expr_t = extract_cohort_matrix("TARGET-OS", ROOT / "clinical_cohorts/TARGET-OS/xena_star_fpkm.tsv.gz", p2g_t, target_genes)
    sig_t = score_bulk_signatures(expr_t)

    rt = roster[roster["cohort"] == "TARGET-OS"].copy()
    ct = clin_all[clin_all["resource_id"] == "TARGET-OS"][["expression_sample_id", "baseline_metastasis_code", "efs_event", "efs_time"]].copy()
    mt = rt.merge(ct, on="expression_sample_id", how="left").merge(sig_t, on="expression_sample_id", how="left")
    for col in ["time", "event", "baseline_M", "age10", "efs_event", "efs_time"]:
        mt[col] = pd.to_numeric(mt[col], errors="coerce")
    mt["cohort"] = "TARGET-OS"

    gmap_2 = pd.read_csv(ROOT / "clinical_cohorts/feature_maps/GPL10295_literal_feature_map.tsv.gz", sep="\t")
    gmap_2 = gmap_2[gmap_2["mapping_eligible"].astype(str).str.lower().eq("true")]
    p2g_2 = dict(zip(gmap_2["native_feature_id"], gmap_2["single_literal_symbol"]))
    expr_2 = extract_cohort_matrix("GSE21257", ROOT / "clinical_cohorts/GSE21257/series_matrix.txt.gz", p2g_2, target_genes)
    sig_2 = score_bulk_signatures(expr_2)

    c2 = clin_all[clin_all["resource_id"] == "GSE21257"].copy()
    if not set(sig_2["expression_sample_id"]).intersection(set(c2["expression_sample_id"])):
        c2["expression_sample_id"] = c2["record_key"].str.split("::").str[1]
    m2 = c2.merge(sig_2, on="expression_sample_id", how="inner")
    m2["time"] = pd.to_numeric(m2["os_time"], errors="coerce")
    m2["event"] = pd.to_numeric(m2["os_event"], errors="coerce")
    m2["met_time"] = pd.to_numeric(m2["incident_metastasis_time"], errors="coerce")
    m2["met_event"] = pd.to_numeric(m2["incident_metastasis_event"], errors="coerce")
    m2["is_baseline_M1"] = m2["baseline_metastasis_literal"].str.contains("M1").astype(float)
    m2["any_met_5yr"] = pd.to_numeric(m2["source_5yr_metastasis_label"], errors="coerce")
    m2["cohort"] = "GSE21257"

    cox_rows = []
    sigs_to_test = [
        "C1Q3_z", "A15_z", "B5_z", "AB_z", "MHCII6_z", "IFNG_sig_z", "OC_sig_z", "Hypoxia_sig_z",
        "Decoupling_B5_minus_MHCII6_z", "Decoupling_AB_minus_MHCII6_z", "MHCII6_resid_on_B5_z",
        "is_B5hi_Decoupled", "is_B5hi_Coupled",
    ]
    for s in sigs_to_test:
        cox_rows += fit_cox(mt, "time", "event", [s], f"univ_{s}", "TARGET-OS", "OS")
        cox_rows += fit_cox(mt, "time", "event", [s, "baseline_M"], f"adjM1_{s}", "TARGET-OS", "OS")
        cox_rows += fit_cox(mt, "efs_time", "efs_event", [s], f"univ_{s}", "TARGET-OS", "EFS")
        cox_rows += fit_cox(m2, "time", "event", [s], f"univ_{s}", "GSE21257", "OS")
        cox_rows += fit_cox(m2, "time", "event", [s, "is_baseline_M1"], f"adjM1_{s}", "GSE21257", "OS")
        cox_rows += fit_cox(m2, "met_time", "met_event", [s], f"univ_{s}", "GSE21257", "Incident_Metastasis")

    mt_hi = mt[mt["B5_z"] >= mt["B5_z"].median()].copy()
    m2_hi = m2[m2["B5_z"] >= m2["B5_z"].median()].copy()
    cox_rows += fit_cox(mt_hi, "time", "event", ["MHCII6_z"], "B5high_subset_MHCII6", "TARGET-OS", "OS")
    cox_rows += fit_cox(mt_hi, "efs_time", "efs_event", ["MHCII6_z"], "B5high_subset_MHCII6", "TARGET-OS", "EFS")
    cox_rows += fit_cox(m2_hi, "time", "event", ["MHCII6_z"], "B5high_subset_MHCII6", "GSE21257", "OS")
    cox_rows += fit_cox(m2_hi, "met_time", "met_event", ["MHCII6_z"], "B5high_subset_MHCII6", "GSE21257", "Incident_Metastasis")

    lr_rows = []
    for cname, dsub, tcol, ecol, ep in [
        ("TARGET-OS", mt_hi, "time", "event", "OS"),
        ("TARGET-OS", mt_hi, "efs_time", "efs_event", "EFS"),
        ("GSE21257", m2_hi, "time", "event", "OS"),
        ("GSE21257", m2_hi, "met_time", "met_event", "Incident_Metastasis"),
    ]:
        s_valid = dsub[[tcol, ecol, "MHCII6_z"]].dropna()
        s_valid = s_valid[s_valid[tcol] > 0]
        if len(s_valid) >= 12:
            g1 = s_valid[s_valid["MHCII6_z"] >= dsub["MHCII6_z"].median()]
            g0 = s_valid[s_valid["MHCII6_z"] < dsub["MHCII6_z"].median()]
            res = logrank_test(g1[tcol], g0[tcol], g1[ecol], g0[ecol])
            lr_rows.append({
                "cohort": cname, "endpoint": ep, "comparison": "Within_B5high_Coupled_vs_Decoupled",
                "n_coupled": len(g1), "events_coupled": int(g1[ecol].sum()),
                "n_decoupled": len(g0), "events_decoupled": int(g0[ecol].sum()),
                "logrank_p": float(res.p_value),
            })

    df_cox = pd.DataFrame(cox_rows)
    meta_rows = []
    for mod in [f"univ_{s}" for s in sigs_to_test] + ["B5high_subset_MHCII6"] + [f"adjM1_{s}" for s in sigs_to_test]:
        sub = df_cox[(df_cox["model_label"] == mod) & (df_cox["endpoint"] == "OS") & (df_cox["cohort"].isin(["TARGET-OS", "GSE21257"]))]
        cov_target = mod.replace("univ_", "").replace("adjM1_", "").replace("B5high_subset_MHCII6", "MHCII6_z")
        sub = sub[sub["covariate"] == cov_target]
        if len(sub) == 2 and np.isfinite(sub["coef"]).all() and np.isfinite(sub["se"]).all():
            w = 1.0 / (sub["se"].to_numpy() ** 2)
            coef_meta = np.sum(w * sub["coef"].to_numpy()) / np.sum(w)
            se_meta = np.sqrt(1.0 / np.sum(w))
            z_meta = coef_meta / se_meta
            p_meta = 2.0 * (1.0 - norm.cdf(abs(z_meta)))
            meta_rows.append({
                "model_label": mod,
                "covariate": cov_target,
                "TARGET_HR": float(sub[sub["cohort"] == "TARGET-OS"]["HR"].iloc[0]),
                "TARGET_p": float(sub[sub["cohort"] == "TARGET-OS"]["p"].iloc[0]),
                "GSE21257_HR": float(sub[sub["cohort"] == "GSE21257"]["HR"].iloc[0]),
                "GSE21257_p": float(sub[sub["cohort"] == "GSE21257"]["p"].iloc[0]),
                "meta_HR": float(np.exp(coef_meta)),
                "meta_CI_low": float(np.exp(coef_meta - 1.96 * se_meta)),
                "meta_CI_high": float(np.exp(coef_meta + 1.96 * se_meta)),
                "meta_Z": float(z_meta),
                "meta_p": float(p_meta),
                "same_direction": bool(np.sign(sub["coef"].iloc[0]) == np.sign(sub["coef"].iloc[1])),
            })

    gse39055_res = {"available": False}
    soft_path = DATA_ROOT / "clinical_cohorts/GSE39055/GPL14951_family.soft.gz"
    if soft_path.exists() and soft_path.stat().st_size > 100000:
        p2g_39 = parse_gpl14951_soft(soft_path)
        expr_39 = extract_cohort_matrix("GSE39055", ROOT / "clinical_cohorts/GSE39055/series_matrix.txt.gz", p2g_39, target_genes)
        sig_39 = score_bulk_signatures(expr_39)
        gsms, nec_vals, rec_ev, rec_time = [], [], [], []
        with gzip.open(ROOT / "clinical_cohorts/GSE39055/series_matrix.txt.gz", "rt", errors="ignore") as f:
            for line in f:
                if line.startswith("!Sample_geo_accession"):
                    gsms = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1") and "percent necrosis:" in line:
                    for x in line.rstrip("\n").split("\t")[1:]:
                        nums = [float(n) for n in re.findall(r"\d+(?:\.\d+)?", x)]
                        nec_vals.append(float(np.mean(nums)) if nums else np.nan)
                elif line.startswith("!Sample_characteristics_ch1") and "recurrence or metastasis:" in line.lower():
                    for x in line.rstrip("\n").split("\t")[1:]:
                        s_lo = x.lower()
                        rec_ev.append(1.0 if ("yes" in s_lo or "recur" in s_lo or "met" in s_lo or ": 1" in s_lo) else 0.0 if ("no" in s_lo or ": 0" in s_lo) else np.nan)
                elif line.startswith("!Sample_characteristics_ch1") and "time until first recurrence" in line.lower():
                    for x in line.rstrip("\n").split("\t")[1:]:
                        nums = re.findall(r"\d+(?:\.\d+)?", x.split(":")[-1])
                        rec_time.append(float(nums[0]) if nums else np.nan)
        meta39 = pd.DataFrame({
            "expression_sample_id": gsms,
            "necrosis_pct": nec_vals if len(nec_vals) == len(gsms) else np.nan,
            "rec_event": rec_ev if len(rec_ev) == len(gsms) else np.nan,
            "rec_time": rec_time if len(rec_time) == len(gsms) else np.nan,
        }).merge(sig_39, on="expression_sample_id", how="inner")
        nec_tests = []
        valid_nec = meta39.dropna(subset=["necrosis_pct"])
        good_resp = valid_nec["necrosis_pct"] >= 90.0
        for s in sigs_to_test:
            if s in valid_nec.columns and np.isfinite(valid_nec[s]).all():
                r_s, p_s = spearmanr(valid_nec[s], valid_nec["necrosis_pct"])
                p_mw = mannwhitneyu(valid_nec.loc[good_resp, s], valid_nec.loc[~good_resp, s]).pvalue if good_resp.sum() >= 5 else np.nan
                nec_tests.append({
                    "signature": s,
                    "spearman_with_necrosis_pct": float(r_s),
                    "spearman_p": float(p_s),
                    "mean_good_ge90": float(valid_nec.loc[good_resp, s].mean()),
                    "mean_poor_lt90": float(valid_nec.loc[~good_resp, s].mean()),
                    "mwu_p_good_vs_poor": float(p_mw),
                })
        gse39055_res = {
            "available": True,
            "n_samples": len(meta39),
            "coverage": sig_39.attrs["coverage"],
            "n_good_necrosis_ge90": int(good_resp.sum()),
            "necrosis_associations": sorted(nec_tests, key=lambda d: abs(d["spearman_with_necrosis_pct"]), reverse=True),
        }
        meta39.to_csv(OUT_DIR / "probe4b_gse39055_patient_scores.tsv", sep="\t", index=False)

    df_cox.to_csv(OUT_DIR / "probe4b_clinical_cox_models.tsv", sep="\t", index=False)
    df_meta = pd.DataFrame(meta_rows).sort_values("meta_p")
    df_meta.to_csv(OUT_DIR / "probe4b_meta_os_models.tsv", sep="\t", index=False)
    pd.DataFrame(lr_rows).to_csv(OUT_DIR / "probe4b_b5high_logrank.tsv", sep="\t", index=False)
    mt.to_csv(OUT_DIR / "probe4b_target_patient_scores.tsv", sep="\t", index=False)
    m2.to_csv(OUT_DIR / "probe4b_gse21257_patient_scores.tsv", sep="\t", index=False)

    return {
        "TARGET_coverage": sig_t.attrs["coverage"],
        "GSE21257_coverage": sig_2.attrs["coverage"],
        "meta_OS_top": df_meta.head(12).to_dict("records"),
        "b5high_logrank": lr_rows,
        "GSE21257_incident_met": df_cox[(df_cox["cohort"] == "GSE21257") & (df_cox["endpoint"] == "Incident_Metastasis")].sort_values("p").head(10).to_dict("records"),
        "TARGET_EFS_top": df_cox[(df_cox["cohort"] == "TARGET-OS") & (df_cox["endpoint"] == "EFS")].sort_values("p").head(10).to_dict("records"),
        "GSE39055": gse39055_res,
    }


def main():
    p4a = run_part4a_scfoundation()
    p4b = run_part4b_clinical()
    summary = {"part4a_scfoundation": p4a, "part4b_clinical": p4b}
    (OUT_DIR / "probe4_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(f"Mask-20 probing and clinical survival modeling complete (Cosine={p4a['cosine_sim_wAB_vs_wMHCII_global']:.4f}).")


if __name__ == "__main__":
    main()
