#!/usr/bin/env python3
"""Evaluate 14-fold LOPO zero-masked scFoundation probing, head-to-head classical baseline comparisons, probe-free counterfactual knockouts, 10-regulon latent attribution, and zero-shot pediatric-to-adult bone-metastasis transfer."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "16"

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import CONFIG_DIR, DATA_ROOT, OUTPUT_ROOT, resolve_data_path
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr, wilcoxon, rankdata
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

ROOT = DATA_ROOT
OUT = OUTPUT_ROOT / "scfoundation_probing"
INP_DIR = DATA_ROOT / "scfoundation_inputs/mapped_19264"
ENC_DIR = OUTPUT_ROOT / "scfoundation_probing/embeddings"
RES_DIR = OUTPUT_ROOT / "scfoundation_probing/benchmarks"
RES_DIR.mkdir(parents=True, exist_ok=True)

A15 = [
    "CSTB", "CTSD", "CD63", "CTSB", "BRI3", "LGALS1", "GAPDH", "ASAH1",
    "S100A11", "TMSB10", "CTSS", "IFITM3", "CD68", "PLD3", "FCGR3A",
]
B5 = ["APOC1", "APOE", "SPP1", "GPNMB", "LGALS3"]
MHCII6 = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]
PROGRAM_EXCLUDE = set(A15 + B5 + MHCII6)

INTERP_MODULES = {
    "Lyso_vATPase_NonA15": [
        "ATP6V0D2", "ATP6V1A", "ATP6V1B2", "ATP6V0C", "ATP6V1F", "ATP6V0A1",
        "LAMP1", "LAMP2", "LIPA", "NPC1", "NPC2", "HEXA", "GLA", "MCOLN1", "GBA", "SCARB2",
    ],
    "Lipid_Efflux_NonB5": [
        "ABCA1", "ABCG1", "CD36", "SCARB1", "TREM2", "TYROBP", "MSR1",
        "OLR1", "LPL", "FABP5", "FABP4", "PLIN2", "SOAT1", "NR1H3", "PPARG",
    ],
    "Efferocytosis_Iron": [
        "MERTK", "AXL", "TYRO3", "GAS6", "PROS1", "STAB1", "LRP1", "FTL", "FTH1", "HMOX1",
    ],
    "OC_Resorption": ["CTSK", "ACP5", "MMP9", "CA2", "DCSTAMP", "TCIRG1"],
    "IFNG_STAT1_Regulon": [
        "GBP1", "GBP2", "GBP4", "GBP5", "CXCL9", "CXCL10", "STAT1", "IRF1", "WARS1",
    ],
    "Antigen_Proc_NonMHCII6": [
        "HLA-DQA1", "HLA-DQB1", "HLA-DMA", "HLA-DMB", "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "PSMB8", "PSMB9",
    ],
    "Costimulation_Tcell": ["CD80", "CD86", "CD40", "ICOSLG", "IL15", "IL18"],
    "Complement_TissueRes": ["C1QA", "C1QB", "C1QC", "MRC1", "CD163", "FOLR2", "SELENOP", "MAF"],
    "Hypoxia_Glycolysis": ["SLC2A1", "HK2", "PFKFB3", "LDHA", "PGK1", "ENO1", "VEGFA", "ADM", "ERO1A", "NDRG1", "BNIP3"],
    "UPR_ER_Stress": ["HSPA5", "HSP90B1", "CALR", "PDIA4", "ATF4", "DDIT3", "XBP1"],
}
INTERP_MODULES = {k: [g for g in v if g not in PROGRAM_EXCLUDE] for k, v in INTERP_MODULES.items()}


def cosine_sim(u: np.ndarray, v: np.ndarray) -> float:
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    return float(np.dot(u, v) / (nu * nv)) if (nu > 1e-12 and nv > 1e-12) else np.nan


def partial_spearman_two_cov(x, y, c1, c2):
    rx = rankdata(x).astype(np.float64)
    ry = rankdata(y).astype(np.float64)
    z1 = rankdata(c1).astype(np.float64)
    z2 = rankdata(c2).astype(np.float64)
    Z = np.column_stack([np.ones(len(rx)), z1, z2])
    bx, *_ = np.linalg.lstsq(Z, rx, rcond=None)
    by, *_ = np.linalg.lstsq(Z, ry, rcond=None)
    ex = rx - Z @ bx
    ey = ry - Z @ by
    d = np.sqrt(np.sum(ex * ex) * np.sum(ey * ey))
    return float(np.sum(ex * ey) / d) if d > 1e-12 else np.nan


def fit_fast_ridge(Xtr: np.ndarray, y1: np.ndarray, y2: np.ndarray, alphas=(300.0, 1000.0, 3000.0, 10000.0)):
    n, d = Xtr.shape
    if d <= n:
        G = Xtr.T @ Xtr
        evals, evecs = np.linalg.eigh(G)
        evals = np.maximum(evals, 0.0)
        z1 = evecs.T @ (Xtr.T @ y1)
        z2 = evecs.T @ (Xtr.T @ y2)
        bw1, bg1 = None, np.inf
        bw2, bg2 = None, np.inf
        for a in alphas:
            inv = 1.0 / (evals + a)
            denom = max(1.0 - float(np.sum(evals * inv)) / n, 1e-4) ** 2
            w1 = evecs @ (z1 * inv)
            g1 = float(np.mean((y1 - Xtr @ w1) ** 2) / denom)
            if g1 < bg1:
                bg1, bw1 = g1, w1
            w2 = evecs @ (z2 * inv)
            g2 = float(np.mean((y2 - Xtr @ w2) ** 2) / denom)
            if g2 < bg2:
                bg2, bw2 = g2, w2
        return bw1, bw2
    else:
        K = Xtr @ Xtr.T
        evals, U = np.linalg.eigh(K)
        evals = np.maximum(evals, 0.0)
        uy1, uy2 = U.T @ y1, U.T @ y2
        bc1, bg1 = None, np.inf
        bc2, bg2 = None, np.inf
        for a in alphas:
            inv = 1.0 / (evals + a)
            denom = max(1.0 - float(np.sum(evals * inv)) / n, 1e-4) ** 2
            g1 = float(np.mean((y1 - U @ (evals * inv * uy1)) ** 2) / denom)
            if g1 < bg1:
                bg1, bc1 = g1, U @ (inv * uy1)
            g2 = float(np.mean((y2 - U @ (evals * inv * uy2)) ** 2) / denom)
            if g2 < bg2:
                bg2, bc2 = g2, U @ (inv * uy2)
        return Xtr.T @ bc1, Xtr.T @ bc2


def analyze_os_scfoundation_and_interpretability():
    print("=== 1. Analyzing OS 14-Patient scFoundation Variants vs Classical Baselines ===")
    cells = pd.read_csv(INP_DIR / "os_7919_cells.tsv.gz", sep="\t")
    r_idx = cells["embedding_row"].to_numpy(int)

    emb_map = {
        "Full": np.load(ROOT / "scfoundation_inputs/osteosarcoma_embeddings/full_expression/cell_embeddings.npy")[r_idx].astype(np.float64),
        "Mask20_AB": np.load(ROOT / "scfoundation_inputs/osteosarcoma_embeddings/A15_B5_masked_input/cell_embeddings.npy")[r_idx].astype(np.float64),
        "Mask26_Dual": np.load(ENC_DIR / "os_mask26_dual/cell_embeddings.npy").astype(np.float64),
        "Mask86_Extended": np.load(ENC_DIR / "os_mask86_extended/cell_embeddings.npy").astype(np.float64),
        "Mask26_Drop85": np.load(ENC_DIR / "os_mask26_drop85/cell_embeddings.npy").astype(np.float64),
    }

    ab_raw = 0.5 * (cells["A15"].to_numpy(np.float64) + cells["B5"].to_numpy(np.float64))
    mh_raw = cells["MHCII6_clean"].to_numpy(np.float64)
    tot_u = cells["native_total_RNA_counts"].to_numpy(np.float64)
    pkeys = cells["patient_key"].to_numpy()
    patients = cells["patient_key"].unique().tolist()

    ab_wz = np.zeros(len(cells))
    mh_wz = np.zeros(len(cells))
    for pk in patients:
        m = (pkeys == pk)
        ab_wz[m] = (ab_raw[m] - ab_raw[m].mean()) / max(ab_raw[m].std(ddof=1), 1e-8)
        mh_wz[m] = (mh_raw[m] - mh_raw[m].mean()) / max(mh_raw[m].std(ddof=1), 1e-8)

    scf_sum_rows = []
    scf_pt_rows = []
    oof_store = {}
    weights_store = {}

    for cname, emb in emb_map.items():
        p_ab, p_mh = np.zeros(len(cells)), np.zeros(len(cells))
        wa_l, wm_l, cf_l = [], [], []
        for pk in patients:
            te = (pkeys == pk); tr = ~te
            sc = StandardScaler().fit(emb[tr])
            Xtr, Xte = sc.transform(emb[tr]), sc.transform(emb[te])
            wa, wm = fit_fast_ridge(Xtr, ab_wz[tr], mh_wz[tr])
            p_ab[te] = Xte @ wa; p_mh[te] = Xte @ wm
            wa_l.append(wa); wm_l.append(wm); cf_l.append(cosine_sim(wa, wm))

        oof_store[cname] = (p_ab, p_mh)
        wa_m, wm_m = np.mean(wa_l, axis=0), np.mean(wm_l, axis=0)
        weights_store[cname] = (wa_m, wm_m)
        cos_glob = cosine_sim(wa_m, wm_m)
        ang_glob = float(np.degrees(np.arccos(np.clip(cos_glob, -1.0, 1.0))))
        ang_folds = [float(np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))) for c in cf_l]

        ra_pts, rm_pts, ra_lo, rm_lo = [], [], [], []
        for pk in patients:
            m = (pkeys == pk)
            ra = float(spearmanr(ab_raw[m], p_ab[m]).statistic)
            rm = float(spearmanr(mh_raw[m], p_mh[m]).statistic)
            q33 = np.quantile(tot_u[m], 1.0 / 3.0)
            mlo = m & (tot_u <= q33)
            ral = float(spearmanr(ab_raw[mlo], p_ab[mlo]).statistic) if mlo.sum() >= 18 else np.nan
            rml = float(spearmanr(mh_raw[mlo], p_mh[mlo]).statistic) if mlo.sum() >= 18 else np.nan
            ra_pts.append(ra); rm_pts.append(rm); ra_lo.append(ral); rm_lo.append(rml)
            scf_pt_rows.append({
                "method": "scFoundation_3072D", "condition": cname, "patient_key": pk,
                "oof_rho_AB": ra, "oof_rho_MHCII": rm,
                "oof_rho_AB_lowUMI_tertile": ral, "oof_rho_MHCII_lowUMI_tertile": rml,
            })

        scf_sum_rows.append({
            "method": "scFoundation_3072D", "condition": cname,
            "med_rho_AB": float(np.median(ra_pts)),
            "iqr_rho_AB": float(np.quantile(ra_pts, 0.75) - np.quantile(ra_pts, 0.25)),
            "med_rho_MHCII": float(np.median(rm_pts)),
            "iqr_rho_MHCII": float(np.quantile(rm_pts, 0.75) - np.quantile(rm_pts, 0.25)),
            "harmonic_dual_rho": float(2 * np.median(ra_pts) * np.median(rm_pts) / (np.median(ra_pts) + np.median(rm_pts))),
            "med_rho_AB_lowUMI": float(np.nanmedian(ra_lo)),
            "med_rho_MHCII_lowUMI": float(np.nanmedian(rm_lo)),
            "cos_global": cos_glob,
            "angle_deg_global": ang_glob,
            "angle_deg_fold_med": float(np.median(ang_folds)),
            "angle_deg_fold_iqr": float(np.quantile(ang_folds, 0.75) - np.quantile(ang_folds, 0.25)),
        })

    cls_sum = pd.read_csv(OUT / "classical_baselines/classical_baseline_summary.tsv", sep="\t")
    cls_pt = pd.read_csv(OUT / "classical_baselines/classical_baseline_patient_metrics.tsv", sep="\t")
    cls_sum = cls_sum[cls_sum["method"] != "scFoundation_3072D"]
    cls_pt = cls_pt[cls_pt["method"] != "scFoundation_3072D"]

    all_sum = pd.concat([pd.DataFrame(scf_sum_rows), cls_sum], ignore_index=True)
    all_pt = pd.concat([pd.DataFrame(scf_pt_rows), cls_pt], ignore_index=True)
    all_sum.to_csv(RES_DIR / "benchmark_all_methods_summary.tsv", sep="\t", index=False)
    all_pt.to_csv(RES_DIR / "benchmark_all_methods_patient_lopo.tsv", sep="\t", index=False)

    wil_rows = []
    for cond in ["Mask20_AB", "Mask26_Dual", "Mask86_Extended", "Mask26_Drop85"]:
        s_df = all_pt[(all_pt["method"] == "scFoundation_3072D") & (all_pt["condition"] == cond)].set_index("patient_key")
        for bmeth in ["HVG2000_PCA30_Ridge", "TruncatedSVD30_Ridge", "Direct3072_Gene_Ridge"]:
            b_df = all_pt[(all_pt["method"] == bmeth) & (all_pt["condition"] == cond)].set_index("patient_key").loc[s_df.index]
            for metric in ["oof_rho_AB", "oof_rho_MHCII", "oof_rho_AB_lowUMI_tertile", "oof_rho_MHCII_lowUMI_tertile"]:
                diff = (s_df[metric] - b_df[metric]).dropna().to_numpy()
                p_w = float(wilcoxon(diff).pvalue) if len(diff) >= 8 and np.any(diff != 0) else np.nan
                wil_rows.append({
                    "condition": cond, "baseline": bmeth, "metric": metric,
                    "scf_median": float(s_df[metric].median()),
                    "base_median": float(b_df[metric].median()),
                    "median_gain": float(np.median(diff)),
                    "n_scf_wins": int((diff > 0).sum()),
                    "n_patients": len(diff),
                    "wilcoxon_p": p_w,
                })
    pd.DataFrame(wil_rows).to_csv(RES_DIR / "benchmark_paired_wilcoxon_vs_baselines.tsv", sep="\t", index=False)

    e_full = emb_map["Full"]
    e_m20 = emb_map["Mask20_AB"]
    e_m26 = emb_map["Mask26_Dual"]

    delta_ab = e_full - e_m20
    delta_mh = e_m20 - e_m26

    sc_all26 = StandardScaler().fit(e_m26)
    wa26, wm26 = weights_store["Mask26_Dual"]
    wa26_u = (wa26 / sc_all26.scale_) / np.linalg.norm(wa26 / sc_all26.scale_)
    wm26_u = (wm26 / sc_all26.scale_) / np.linalg.norm(wm26 / sc_all26.scale_)

    cf_pt_rows = []
    for pk in patients:
        m = (pkeys == pk)
        dab_p = delta_ab[m].mean(axis=0)
        dmh_p = delta_mh[m].mean(axis=0)
        c_p = cosine_sim(dab_p, dmh_p)
        cf_pt_rows.append({
            "patient_key": pk,
            "n_cells": int(m.sum()),
            "l2_shift_knockout_AB20": float(np.linalg.norm(delta_ab[m], axis=1).mean()),
            "l2_shift_knockout_MHCII6": float(np.linalg.norm(delta_mh[m], axis=1).mean()),
            "probe_free_cos_deltaAB_vs_deltaMHC": c_p,
            "probe_free_angle_deg": float(np.degrees(np.arccos(np.clip(c_p, -1.0, 1.0)))),
            "knockout_AB_proj_on_wAB": float((delta_ab[m] @ wa26_u).mean()),
            "knockout_AB_proj_on_wMHC": float((delta_ab[m] @ wm26_u).mean()),
            "knockout_MHC_proj_on_wAB": float((delta_mh[m] @ wa26_u).mean()),
            "knockout_MHC_proj_on_wMHC": float((delta_mh[m] @ wm26_u).mean()),
        })
    pd.DataFrame(cf_pt_rows).to_csv(RES_DIR / "counterfactual_knockout_geometry_14patients.tsv", sep="\t", index=False)

    p_ab_26, p_mh_26 = oof_store["Mask26_Dual"]
    p_ab_86, p_mh_86 = oof_store["Mask86_Extended"]
    cells_out = cells[["cell_id", "patient_key", "A15", "B5", "MHCII6_clean", "native_total_RNA_counts"]].copy()
    cells_out["pred_ab_mask26"] = p_ab_26
    cells_out["pred_mh_mask26"] = p_mh_26
    cells_out["pred_ab_mask86"] = p_ab_86
    cells_out["pred_mh_mask86"] = p_mh_86
    cells_out["l2_shift_mask26"] = np.linalg.norm(e_full - e_m26, axis=1)
    cells_out.to_csv(RES_DIR / "os_7919_mask26_oof_predictions.tsv.gz", sep="\t", index=False)

    genes_df = pd.read_csv(ROOT / "scfoundation_inputs/osteosarcoma_7919/genes.tsv", sep="\t")
    mat_full = sp.load_npz(ROOT / "scfoundation_inputs/osteosarcoma_7919/logcp10k.npz").tocsr()[
        pd.read_csv(ROOT / "scfoundation_inputs/osteosarcoma_7919/cells.tsv.gz", sep="\t")["cell_id"].isin(set(cells["cell_id"])).to_numpy()
    ]
    gene_names = genes_df["gene"].astype(str).to_numpy()
    mean_expr = np.asarray(mat_full.mean(axis=0)).ravel()
    expr_idx = np.where(mean_expr > 0.08)[0]

    c_ab26 = np.zeros(len(cells)); c_mh26 = np.zeros(len(cells))
    X_sub = mat_full[:, expr_idx].toarray()
    X_c = np.zeros_like(X_sub)
    for pk in patients:
        m = (pkeys == pk)
        c_ab26[m] = (p_ab_26[m] - p_ab_26[m].mean()) / max(p_ab_26[m].std(ddof=1), 1e-8)
        c_mh26[m] = (p_mh_26[m] - p_mh_26[m].mean()) / max(p_mh_26[m].std(ddof=1), 1e-8)
        blk = X_sub[m, :]
        X_c[m, :] = (blk - blk.mean(axis=0, keepdims=True)) / np.maximum(blk.std(axis=0, ddof=1, keepdims=True), 1e-8)

    r_ab26 = (X_c.T @ c_ab26) / len(cells)
    r_mh26 = (X_c.T @ c_mh26) / len(cells)
    attr26 = pd.DataFrame({
        "gene": gene_names[expr_idx],
        "in_A15_B5": [g in (A15 + B5) for g in gene_names[expr_idx]],
        "in_MHCII6": [g in MHCII6 for g in gene_names[expr_idx]],
        "r_with_mask26_AB_axis": r_ab26,
        "r_with_mask26_MHCII_axis": r_mh26,
    }).sort_values("r_with_mask26_AB_axis", ascending=False)
    attr26.to_csv(RES_DIR / "os_mask26_nonprogram_gene_drivers.tsv", sep="\t", index=False)

    g2col = {g: j for j, g in enumerate(gene_names)}
    mod_attr_rows = []
    for mname, gl in INTERP_MODULES.items():
        cols = [g2col[g] for g in gl if g in g2col]
        mscore = np.asarray(mat_full[:, cols].mean(axis=1)).ravel()
        ra_p, rm_p = [], []
        for pk in patients:
            m = (pkeys == pk)
            ra_p.append(float(spearmanr(mscore[m], p_ab_26[m]).statistic))
            rm_p.append(float(spearmanr(mscore[m], p_mh_26[m]).statistic))
        mod_attr_rows.append({
            "module": mname, "n_genes": len(cols),
            "med_rho_mask26_AB": float(np.median(ra_p)),
            "iqr_rho_mask26_AB": float(np.quantile(ra_p, 0.75) - np.quantile(ra_p, 0.25)),
            "med_rho_mask26_MHCII": float(np.median(rm_p)),
            "iqr_rho_mask26_MHCII": float(np.quantile(rm_p, 0.75) - np.quantile(rm_p, 0.25)),
        })
    pd.DataFrame(mod_attr_rows).to_csv(RES_DIR / "os_mask26_module_interpretability.tsv", sep="\t", index=False)

    sc_os26 = StandardScaler().fit(e_m26)
    w_ab_os_full, w_mh_os_full = fit_fast_ridge(sc_os26.transform(e_m26), ab_wz, mh_wz)
    return sc_os26, w_ab_os_full, w_mh_os_full


def analyze_bmet_20patients_generalization_and_transfer(sc_os26, w_ab_os_full, w_mh_os_full):
    print("\n=== 2. Analyzing 20-Patient Adult Solid-Tumor Bone-Metastasis Generalization & Zero-Shot Transfer ===")
    bmet = pd.read_csv(INP_DIR / "bmet_20patients_cells.tsv.gz", sep="\t")
    X_bm = sp.load_npz(INP_DIR / "bmet_20patients_19264_counts.npz").tocsr()
    emb_bm_full = np.load(ENC_DIR / "bmet_full/cell_embeddings.npy").astype(np.float64)
    emb_bm_m26 = np.load(ENC_DIR / "bmet_mask26_dual/cell_embeddings.npy").astype(np.float64)
    mask_defs = json.loads((CONFIG_DIR / "mask_definitions.json").read_text())

    from bone_metastasis.evaluate_bone_metastasis_cohorts import (
        MODULES as BMET_MODS,
        extract_logcp10k_subset,
        run_caliper_null_a15_b5,
    )

    gse26_pt = pd.read_csv(OUTPUT_ROOT / "bone_metastasis/gse266330_patient_dual_axis_metrics.tsv", sep="\t")
    gse26_pt = gse26_pt[(gse26_pt["eligibility"] == "bone_site_recorded_provisional") & (gse26_pt["n_mac"] >= 30)].copy()
    gse26_pt["cohort"] = "GSE266330"

    exp = pd.read_csv(ROOT / "scfoundation_inputs/bone_metastasis_embeddings/cell_axis.tsv.gz", sep="\t", low_memory=False)
    bmet_20_sub = bmet[bmet["cohort"] == "GSE202813"].merge(exp[["cell_id", "native_unique_h5ad_row", "native_unique_counts_path"]], on="cell_id", how="inner")

    gse20_rows = []
    for pid, grp in bmet_20_sub.groupby("patient_id", sort=False):
        X_parts = []
        tot_parts, mt_parts = [], []
        genes_s, g2u = None, None
        for h5_str, g_lib in grp.groupby("native_unique_counts_path", sort=False):
            ad_s = ad.read_h5ad(resolve_data_path(h5_str))
            Xn, gs, gu, tot, mtp, _ = extract_logcp10k_subset(ad_s, g_lib["native_unique_h5ad_row"].to_numpy(int))
            if genes_s is None:
                genes_s, g2u = gs, gu
            X_parts.append(Xn)
            tot_parts.append(tot); mt_parts.append(mtp)
        X_p = sp.vstack(X_parts, format="csr")
        tot_p = np.concatenate(tot_parts); mt_p = np.concatenate(mt_parts)
        null_res = run_caliper_null_a15_b5(X_p, genes_s, g2u, tot_p, mt_p, n_draws=1000, seed=500 + len(gse20_rows))

        mod_sc = {}
        for mn, gl in BMET_MODS.items():
            gi = [g2u[g] for g in gl if g in g2u]
            mod_sc[mn] = np.asarray(X_p[:, gi].mean(axis=1)).ravel()
        lu = np.log1p(tot_p)
        b5_mh_raw = float(spearmanr(mod_sc["B5"], mod_sc["MHCII6"]).statistic)
        b5_mh_adj = partial_spearman_two_cov(mod_sc["B5"], mod_sc["MHCII6"], lu, mt_p)
        hi = mod_sc["B5"] >= np.median(mod_sc["B5"])
        gse20_rows.append({
            "cohort": "GSE202813",
            "patient_id": pid,
            "cancer_id": pid.split(":")[1],
            "cancer": "RCC",
            "anatomy": "Vertebral/Bone Met",
            "lesion": "Osteolytic",
            "tissue_origin": "Bone metastasis",
            "eligibility": "surgical_bone_metastasis",
            "n_mac": len(grp),
            **null_res,
            "b5_mhcii_raw": b5_mh_raw,
            "b5_mhcii_adj": b5_mh_adj,
            "b5hi_hypoxia_vs_mhcii_adj": partial_spearman_two_cov(mod_sc["Hypoxia_Glycolysis_NonGAPDH"][hi], mod_sc["MHCII6"][hi], lu[hi], mt_p[hi]),
            "b5hi_erstress_vs_mhcii_adj": partial_spearman_two_cov(mod_sc["UPR_ER_Stress"][hi], mod_sc["MHCII6"][hi], lu[hi], mt_p[hi]),
            "b5hi_ifng_vs_mhcii_adj": partial_spearman_two_cov(mod_sc["IFNG_Response_NonMHCII"][hi], mod_sc["MHCII6"][hi], lu[hi], mt_p[hi]),
            "b5hi_lyso_vs_mhcii_adj": partial_spearman_two_cov(mod_sc["Lyso_vATPase_NonA15"][hi], mod_sc["MHCII6"][hi], lu[hi], mt_p[hi]),
            "b5hi_lipid_vs_mhcii_adj": partial_spearman_two_cov(mod_sc["Lipid_Efflux_NonB5"][hi], mod_sc["MHCII6"][hi], lu[hi], mt_p[hi]),
            "mean_A15": float(mod_sc["A15"].mean()),
            "mean_B5": float(mod_sc["B5"].mean()),
            "mean_MHCII6": float(mod_sc["MHCII6"].mean()),
        })

    df_20pt = pd.concat([gse26_pt, pd.DataFrame(gse20_rows)], ignore_index=True)
    cmap_lbl = {"KC": "Renal", "RCC": "Renal", "BC": "Breast", "LC": "Lung", "EC": "Esophageal"}
    df_20pt["cancer_group"] = df_20pt["cancer"].map(cmap_lbl).fillna(df_20pt["cancer"])

    ab_bm = 0.5 * (bmet["A15"].to_numpy(np.float64) + bmet["B5"].to_numpy(np.float64))
    mh_bm = bmet["MHCII6"].to_numpy(np.float64)
    pkeys_bm = bmet["patient_id"].to_numpy()
    pts_bm = df_20pt["patient_id"].tolist()

    ab_bm_wz = np.zeros(len(bmet)); mh_bm_wz = np.zeros(len(bmet))
    for pk in pts_bm:
        m = (pkeys_bm == pk)
        ab_bm_wz[m] = (ab_bm[m] - ab_bm[m].mean()) / max(ab_bm[m].std(ddof=1), 1e-8)
        mh_bm_wz[m] = (mh_bm[m] - mh_bm[m].mean()) / max(mh_bm[m].std(ddof=1), 1e-8)

    Z_bm_os_scaled = sc_os26.transform(emb_bm_m26)
    pred_ab_zeroshot = Z_bm_os_scaled @ w_ab_os_full
    pred_mh_zeroshot = Z_bm_os_scaled @ w_mh_os_full

    lopo_res = {}
    for vname, emb_v in [("BMet_Full", emb_bm_full), ("BMet_Mask26_Dual", emb_bm_m26)]:
        p_ab, p_mh = np.zeros(len(bmet)), np.zeros(len(bmet))
        wa_l, wm_l, cf_l = [], [], []
        for pk in pts_bm:
            te = (pkeys_bm == pk); tr = ~te
            sc = StandardScaler().fit(emb_v[tr])
            wa, wm = fit_fast_ridge(sc.transform(emb_v[tr]), ab_bm_wz[tr], mh_bm_wz[tr])
            p_ab[te] = sc.transform(emb_v[te]) @ wa
            p_mh[te] = sc.transform(emb_v[te]) @ wm
            wa_l.append(wa); wm_l.append(wm); cf_l.append(cosine_sim(wa, wm))
        wa_m, wm_m = np.mean(wa_l, axis=0), np.mean(wm_l, axis=0)
        cg = cosine_sim(wa_m, wm_m)
        lopo_res[vname] = (p_ab, p_mh, cg, float(np.degrees(np.arccos(np.clip(cg, -1.0, 1.0)))), cf_l, wa_m, wm_m)

    Xm_bm = X_bm.tolil(copy=True)
    Xm_bm[:, mask_defs["mask26_dual"]] = 0
    Xm_bm = Xm_bm.tocsr().astype(np.float64)
    tot_bm = np.asarray(Xm_bm.sum(axis=1)).ravel()
    Xn_bm = sp.diags(np.where(tot_bm > 0, 10000.0 / tot_bm, 0.0)) @ Xm_bm
    Xn_bm.data = np.log1p(Xn_bm.data)
    Xd_bm = Xn_bm.toarray()
    Xd_bm = Xd_bm[:, Xd_bm.var(axis=0) > 1e-10]
    p_ab_pca_bm, p_mh_pca_bm = np.zeros(len(bmet)), np.zeros(len(bmet))
    for pk in pts_bm:
        te = (pkeys_bm == pk); tr = ~te
        top2k = np.argsort(Xd_bm[tr].var(axis=0))[::-1][:2000]
        sc1 = StandardScaler().fit(Xd_bm[tr][:, top2k])
        pca = PCA(n_components=30, random_state=42).fit(sc1.transform(Xd_bm[tr][:, top2k]))
        sc2 = StandardScaler().fit(pca.transform(sc1.transform(Xd_bm[tr][:, top2k])))
        wa, wm = fit_fast_ridge(sc2.transform(pca.transform(sc1.transform(Xd_bm[tr][:, top2k]))), ab_bm_wz[tr], mh_bm_wz[tr], alphas=(1.0, 10.0, 100.0, 300.0, 1000.0))
        p_ab_pca_bm[te] = sc2.transform(pca.transform(sc1.transform(Xd_bm[te][:, top2k]))) @ wa
        p_mh_pca_bm[te] = sc2.transform(pca.transform(sc1.transform(Xd_bm[te][:, top2k]))) @ wm

    p_ab_f, p_mh_f, _, _, _, _, _ = lopo_res["BMet_Full"]
    p_ab_m, p_mh_m, cg_m, ang_m, cf_m, wa_bm_m, wm_bm_m = lopo_res["BMet_Mask26_Dual"]

    zs_ab_l, zs_mh_l, lopo_ab_m_l, lopo_mh_m_l, lopo_ab_f_l, lopo_mh_f_l, pca_ab_l, pca_mh_l = [], [], [], [], [], [], [], []
    for pk in df_20pt["patient_id"]:
        m = (pkeys_bm == pk)
        zs_ab_l.append(float(spearmanr(ab_bm[m], pred_ab_zeroshot[m]).statistic))
        zs_mh_l.append(float(spearmanr(mh_bm[m], pred_mh_zeroshot[m]).statistic))
        lopo_ab_m_l.append(float(spearmanr(ab_bm[m], p_ab_m[m]).statistic))
        lopo_mh_m_l.append(float(spearmanr(mh_bm[m], p_mh_m[m]).statistic))
        lopo_ab_f_l.append(float(spearmanr(ab_bm[m], p_ab_f[m]).statistic))
        lopo_mh_f_l.append(float(spearmanr(mh_bm[m], p_mh_f[m]).statistic))
        pca_ab_l.append(float(spearmanr(ab_bm[m], p_ab_pca_bm[m]).statistic))
        pca_mh_l.append(float(spearmanr(mh_bm[m], p_mh_pca_bm[m]).statistic))

    df_20pt["zeroshot_OS_to_BMet_mask26_rho_AB"] = zs_ab_l
    df_20pt["zeroshot_OS_to_BMet_mask26_rho_MHCII"] = zs_mh_l
    df_20pt["lopo_mask26_scf_rho_AB"] = lopo_ab_m_l
    df_20pt["lopo_mask26_scf_rho_MHCII"] = lopo_mh_m_l
    df_20pt["lopo_full_scf_rho_AB"] = lopo_ab_f_l
    df_20pt["lopo_full_scf_rho_MHCII"] = lopo_mh_f_l
    df_20pt["lopo_mask26_pca30_rho_AB"] = pca_ab_l
    df_20pt["lopo_mask26_pca30_rho_MHCII"] = pca_mh_l
    df_20pt.to_csv(RES_DIR / "bmet_20patients_complete_dual_axis_and_scfoundation.tsv", sep="\t", index=False)

    bmet_out = bmet.copy()
    bmet_out["pred_ab_mask26_lopo"] = p_ab_m
    bmet_out["pred_mh_mask26_lopo"] = p_mh_m
    bmet_out["pred_ab_mask26_zeroshot_from_OS"] = pred_ab_zeroshot
    bmet_out["pred_mh_mask26_zeroshot_from_OS"] = pred_mh_zeroshot
    bmet_out.to_csv(RES_DIR / "bmet_3742_cells_mask26_predictions.tsv.gz", sep="\t", index=False)

    summary_bmet = {
        "n_patients_total": len(df_20pt),
        "n_cells_total": len(bmet),
        "cancers": df_20pt["cancer_group"].value_counts().to_dict(),
        "cohorts": df_20pt["cohort"].value_counts().to_dict(),
        "A15_B5_adj_pos_count": int((df_20pt["obs_adj"] > 0).sum()),
        "A15_B5_adj_median": float(df_20pt["obs_adj"].median()),
        "matched_null_adj_median": float(df_20pt["null_adj_med"].median()),
        "wilcoxon_p_obs_vs_null_adj": float(wilcoxon(df_20pt["obs_adj"] - df_20pt["null_adj_med"]).pvalue),
        "B5_MHCII6_coupled_pos_count": int((df_20pt["b5_mhcii_adj"] > 0).sum()),
        "B5_MHCII6_decoupled_neg_count": int((df_20pt["b5_mhcii_adj"] < 0).sum()),
        "bmet_mask26_scFoundation_angle_deg": ang_m,
        "bmet_lopo_mask26_scf_med_rho_AB": float(df_20pt["lopo_mask26_scf_rho_AB"].median()),
        "bmet_lopo_mask26_scf_med_rho_MHCII": float(df_20pt["lopo_mask26_scf_rho_MHCII"].median()),
        "zeroshot_OS_to_BMet_mask26_med_rho_AB": float(df_20pt["zeroshot_OS_to_BMet_mask26_rho_AB"].median()),
        "zeroshot_OS_to_BMet_mask26_pos_AB": int((df_20pt["zeroshot_OS_to_BMet_mask26_rho_AB"] > 0).sum()),
        "zeroshot_OS_to_BMet_mask26_med_rho_MHCII": float(df_20pt["zeroshot_OS_to_BMet_mask26_rho_MHCII"].median()),
        "zeroshot_OS_to_BMet_mask26_pos_MHCII": int((df_20pt["zeroshot_OS_to_BMet_mask26_rho_MHCII"] > 0).sum()),
        "cross_cancer_probe_cosine_AB_OS_vs_BMet": cosine_sim(w_ab_os_full, wa_bm_m),
        "cross_cancer_probe_cosine_MHCII_OS_vs_BMet": cosine_sim(w_mh_os_full, wm_bm_m),
    }
    (RES_DIR / "bmet_generalization_summary.json").write_text(json.dumps(summary_bmet, indent=2) + "\n")
    print("\n=== 20-Patient Adult Solid-Tumor Bone-Metastasis Summary ===")
    print(json.dumps(summary_bmet, indent=2))


if __name__ == "__main__":
    sc_os26, w_ab_os, w_mh_os = analyze_os_scfoundation_and_interpretability()
    analyze_bmet_20patients_generalization_and_transfer(sc_os26, w_ab_os, w_mh_os)
