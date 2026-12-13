#!/usr/bin/env python3
"""Whole-microenvironment compartment fractions and paracrine ligand flux modeling across 21 primary human osteosarcomas (184,910 cells)."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "4"

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import CONFIG_DIR, DATA_ROOT, OUTPUT_ROOT, resolve_data_path
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr, mannwhitneyu

ROOT = DATA_ROOT
OUT_DIR = OUTPUT_ROOT / "osteosarcoma_discovery/tme_ecology"
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGET_GENES = sorted({
    "CD3D", "CD3E", "CD4", "CD8A", "CD8B", "FOXP3", "IL2RA", "NKG7", "GNLY", "KLRD1",
    "MS4A1", "CD79A", "JCHAIN", "PECAM1", "VWF", "COL1A1", "COL3A1", "FAP", "ACTA2",
    "RUNX2", "ALPL", "IBSP", "BGLAP", "SOX9", "ACAN", "CTSK", "ACP5", "MMP9",
    "IFNG", "TNF", "CSF2", "FLT3LG", "CD40LG", "LTA", "LTB", "IL12A", "IL12B", "IL15", "IL18",
    "CCL5", "CXCL9", "CXCL10", "CXCL11", "GZMB", "PRF1", "GZMA", "PDCD1", "LAG3", "HAVCR2", "TIGIT", "CTLA4",
    "TGFB1", "TGFB2", "TGFB3", "MIF", "CSF1", "IL34", "IL10", "IL4", "IL13", "VEGFA", "PGF",
    "SPP1", "GAS6", "PROS1", "LGALS9", "POSTN", "WNT5A", "BMP2", "TNFSF11", "AREG", "EREG", "OSM", "IL6",
    "SLC2A1", "LDHA", "SLC16A1", "SLC16A3", "CA9", "HIF1A", "EPAS1", "ADM", "NDRG1", "ENO1",
    "CDKN1A", "GDF15", "HMGB1", "ANXA1", "CALR", "FASLG", "TNFSF10",
    "IFNGR1", "IFNGR2", "STAT1", "IRF1", "CIITA", "HLA-DRA", "HLA-DRB1", "CD74",
    "CSF1R", "TGFBR1", "TGFBR2", "MERTK", "AXL", "TREM2", "TYROBP",
    "LILRB1", "LILRB2", "SIGLEC10", "CD274", "PDCD1LG2", "IDO1", "VSIR",
    "CD80", "CD86", "CD40", "APOC1", "APOE", "GPNMB", "LGALS3", "C1QA", "C1QB", "C1QC",
    "MITF", "TFEB", "NR1H3", "PPARG", "MAFB",
})


def load_library_native_subset(lib_row: pd.Series, target_genes: list) -> tuple:
    """Load native counts only for TARGET_GENES aligned to all_QC_identity_ledger."""
    lib_id = lib_row["library_id"]
    led_path = ROOT / f"primary_osteosarcoma/masked_identity/libraries/{lib_id}/all_QC_identity_ledger.tsv.gz"
    led = pd.read_csv(led_path, sep="\t")
    feat = pd.read_csv(resolve_data_path(lib_row["features_path"]), sep="\t")
    mat = sp.load_npz(resolve_data_path(lib_row["counts_path"])).tocsr()

    rows = led["native_cell_row"].to_numpy(dtype=int)
    sub_mat = mat[rows, :]
    totals = led["native_total_RNA_counts"].to_numpy(dtype=np.float64)
    totals = np.maximum(totals, 1.0)

    rna_feat = feat[feat["is_recorded_RNA"].astype(str).str.lower().eq("true")].copy()
    sym_to_idxs = {}
    for sym, grp in rna_feat.groupby("recorded_symbol_upper"):
        sym_to_idxs[str(sym).upper()] = grp["native_feature_index"].to_numpy(dtype=int)

    expr = {}
    for g in target_genes:
        idxs = sym_to_idxs.get(g)
        if idxs is None or len(idxs) == 0:
            expr[g] = None
        else:
            raw = np.asarray(sub_mat[:, idxs].sum(axis=1)).ravel().astype(np.float64)
            expr[g] = np.log1p(raw * (10000.0 / totals))
    return led, expr


def safe_mean(expr: dict, gene: str, mask: np.ndarray) -> float:
    arr = expr.get(gene)
    if arr is None or mask.sum() == 0:
        return np.nan
    return float(np.mean(arr[mask]))


def safe_frac_pos(expr: dict, gene: str, mask: np.ndarray, thresh: float = 0.0) -> float:
    arr = expr.get(gene)
    if arr is None or mask.sum() == 0:
        return np.nan
    return float(np.mean(arr[mask] > thresh))


def multi_mean(expr: dict, genes: list, mask: np.ndarray) -> float:
    vals = [safe_mean(expr, g, mask) for g in genes if expr.get(g) is not None]
    vals = [v for v in vals if np.isfinite(v)]
    return float(np.mean(vals)) if vals else np.nan


def benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    bh = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(n)
    res[order] = np.clip(bh, 0.0, 1.0)
    out[ok] = res
    return out


def main():
    reg = pd.read_csv(CONFIG_DIR / "osteosarcoma_21patient_registry.tsv", sep="\t")
    panel_a = pd.read_csv(ROOT / "primary_osteosarcoma/summary_views/immune/panel_a_all_patient_views.tsv", sep="\t")
    pinfo = panel_a[panel_a["view"] == "primary"][
        ["patient_key", "library_id", "resource_id", "stratum", "raw_Spearman", "depth_MT_partial_rank", "n_cells"]
    ].reset_index(drop=True)
    pinfo["coupling_group"] = np.where(
        pinfo["stratum"] == "postchemotherapy_context",
        "Postchemo_Decoupled",
        np.where(pinfo["raw_Spearman"] > 0, "Naive_Coupled", "Naive_Decoupled"),
    )

    reg = reg.merge(pinfo[["patient_key", "raw_Spearman", "depth_MT_partial_rank", "coupling_group"]], on="patient_key", how="left")

    patient_rows = []
    total_cells_processed = 0

    for _, row in reg.iterrows():
        led, expr = load_library_native_subset(row, TARGET_GENES)
        n_all = len(led)
        total_cells_processed += n_all

        coarse = led["observed_supported_coarse_label"].astype(str).to_numpy()
        is_mac = led["old_macrophage_candidate"].astype(str).str.lower().eq("true").to_numpy()
        is_T = (coarse == "T") | (led["masked_evidence_T"].to_numpy() == 1)
        is_NK = (coarse == "NK") | (led["masked_evidence_NK"].to_numpy() == 1)
        is_TNK = is_T | is_NK
        is_mes_osteo = np.isin(coarse, ["mesenchymal_related", "osteogenic_related"]) | (led["masked_evidence_osteogenic"].to_numpy() == 1) | (led["masked_evidence_mesenchymal"].to_numpy() == 1)
        is_endo = (coarse == "endothelial") | (led["masked_evidence_endothelial"].to_numpy() == 1)
        is_B_plasma = np.isin(coarse, ["B", "plasma"])
        is_OC = led["masked_evidence_OC_like"].to_numpy() == 1

        cd8_arr = expr.get("CD8A")
        is_CD8 = is_TNK & (cd8_arr > 0) if cd8_arr is not None else np.zeros(n_all, dtype=bool)
        foxp3_arr = expr.get("FOXP3")
        is_Treg = is_T & (foxp3_arr > 0) if foxp3_arr is not None else np.zeros(n_all, dtype=bool)
        all_mask = np.ones(n_all, dtype=bool)

        rec = {
            "patient_key": row["patient_key"],
            "library_id": row["library_id"],
            "resource_id": row["resource_id"],
            "stratum": row["stratum"],
            "coupling_group": row["coupling_group"],
            "rho_B5_MHCII6_raw": float(row["raw_Spearman"]),
            "rho_B5_MHCII6_adj": float(row["depth_MT_partial_rank"]),
            "n_all_QC_cells": int(n_all),
            "n_mac": int(is_mac.sum()),
            "n_T": int(is_T.sum()),
            "n_NK": int(is_NK.sum()),
            "n_TNK": int(is_TNK.sum()),
            "n_CD8_pos": int(is_CD8.sum()),
            "n_Treg_pos": int(is_Treg.sum()),
            "n_mes_osteo": int(is_mes_osteo.sum()),
            "n_endo": int(is_endo.sum()),
            "n_OC_like": int(is_OC.sum()),
            "frac_mac": float(is_mac.mean()),
            "frac_T": float(is_T.mean()),
            "frac_NK": float(is_NK.mean()),
            "frac_TNK": float(is_TNK.mean()),
            "frac_CD8": float(is_CD8.mean()),
            "frac_Treg": float(is_Treg.mean()),
            "frac_Treg_of_T": float(is_Treg.sum() / max(is_T.sum(), 1)),
            "frac_mes_osteo": float(is_mes_osteo.mean()),
            "frac_endo": float(is_endo.mean()),
            "frac_B_plasma": float(is_B_plasma.mean()),
            "frac_OC_like": float(is_OC.mean()),
            "ratio_TNK_to_mac": float(is_TNK.sum() / max(is_mac.sum(), 1)),
            "ratio_CD8_to_mac": float(is_CD8.sum() / max(is_mac.sum(), 1)),
            "ratio_Osteo_to_TNK": float(is_mes_osteo.sum() / max(is_TNK.sum(), 1)),
            "TME_flux_IFNG": safe_mean(expr, "IFNG", all_mask),
            "TME_frac_IFNG_pos": safe_frac_pos(expr, "IFNG", all_mask),
            "TME_flux_TNF": safe_mean(expr, "TNF", all_mask),
            "TME_flux_CXCL9": safe_mean(expr, "CXCL9", all_mask),
            "TME_flux_CXCL10": safe_mean(expr, "CXCL10", all_mask),
            "TME_flux_CCL5": safe_mean(expr, "CCL5", all_mask),
            "TME_flux_GZMB": safe_mean(expr, "GZMB", all_mask),
            "TME_flux_PRF1": safe_mean(expr, "PRF1", all_mask),
            "TME_flux_TGFB1": safe_mean(expr, "TGFB1", all_mask),
            "TME_flux_MIF": safe_mean(expr, "MIF", all_mask),
            "TME_flux_CSF1": safe_mean(expr, "CSF1", all_mask),
            "TME_flux_IL34": safe_mean(expr, "IL34", all_mask),
            "TME_flux_IL10": safe_mean(expr, "IL10", all_mask),
            "TME_flux_VEGFA": safe_mean(expr, "VEGFA", all_mask),
            "TME_flux_SPP1": safe_mean(expr, "SPP1", all_mask),
            "TME_flux_GAS6": safe_mean(expr, "GAS6", all_mask),
            "TME_flux_PROS1": safe_mean(expr, "PROS1", all_mask),
            "TME_flux_LGALS9": safe_mean(expr, "LGALS9", all_mask),
            "TME_flux_POSTN": safe_mean(expr, "POSTN", all_mask),
            "TME_flux_TNFSF11": safe_mean(expr, "TNFSF11", all_mask),
            "TME_flux_LDHA": safe_mean(expr, "LDHA", all_mask),
            "TME_flux_SLC2A1": safe_mean(expr, "SLC2A1", all_mask),
            "TME_flux_SLC16A3": safe_mean(expr, "SLC16A3", all_mask),
            "TME_flux_HIF1A": safe_mean(expr, "HIF1A", all_mask),
            "TME_flux_GDF15": safe_mean(expr, "GDF15", all_mask),
            "TME_flux_CDKN1A": safe_mean(expr, "CDKN1A", all_mask),
            "TNK_IFNG": safe_mean(expr, "IFNG", is_TNK) if is_TNK.sum() >= 10 else np.nan,
            "TNK_frac_IFNG_pos": safe_frac_pos(expr, "IFNG", is_TNK) if is_TNK.sum() >= 10 else np.nan,
            "TNK_TNF": safe_mean(expr, "TNF", is_TNK) if is_TNK.sum() >= 10 else np.nan,
            "TNK_GZMB": safe_mean(expr, "GZMB", is_TNK) if is_TNK.sum() >= 10 else np.nan,
            "TNK_PRF1": safe_mean(expr, "PRF1", is_TNK) if is_TNK.sum() >= 10 else np.nan,
            "TNK_TGFB1": safe_mean(expr, "TGFB1", is_TNK) if is_TNK.sum() >= 10 else np.nan,
            "TNK_Exhaustion_sig": multi_mean(expr, ["PDCD1", "LAG3", "HAVCR2", "TIGIT", "CTLA4"], is_TNK) if is_TNK.sum() >= 10 else np.nan,
            "Osteo_TGFB1": safe_mean(expr, "TGFB1", is_mes_osteo) if is_mes_osteo.sum() >= 20 else np.nan,
            "Osteo_CSF1": safe_mean(expr, "CSF1", is_mes_osteo) if is_mes_osteo.sum() >= 20 else np.nan,
            "Osteo_IL34": safe_mean(expr, "IL34", is_mes_osteo) if is_mes_osteo.sum() >= 20 else np.nan,
            "Osteo_MIF": safe_mean(expr, "MIF", is_mes_osteo) if is_mes_osteo.sum() >= 20 else np.nan,
            "Osteo_VEGFA": safe_mean(expr, "VEGFA", is_mes_osteo) if is_mes_osteo.sum() >= 20 else np.nan,
            "Osteo_POSTN": safe_mean(expr, "POSTN", is_mes_osteo) if is_mes_osteo.sum() >= 20 else np.nan,
            "Osteo_GAS6": safe_mean(expr, "GAS6", is_mes_osteo) if is_mes_osteo.sum() >= 20 else np.nan,
            "Osteo_Hypoxia_sig": multi_mean(expr, ["SLC2A1", "LDHA", "VEGFA", "NDRG1", "ADM", "ENO1", "CA9"], is_mes_osteo) if is_mes_osteo.sum() >= 20 else np.nan,
            "Osteo_Senescence_sig": multi_mean(expr, ["CDKN1A", "GDF15", "HMGB1", "ANXA1"], is_mes_osteo) if is_mes_osteo.sum() >= 20 else np.nan,
            "Mac_IFNGR_sig": multi_mean(expr, ["IFNGR1", "IFNGR2"], is_mac),
            "Mac_STAT1_IRF1": multi_mean(expr, ["STAT1", "IRF1"], is_mac),
            "Mac_CIITA": safe_mean(expr, "CIITA", is_mac),
            "Mac_TGFBR_sig": multi_mean(expr, ["TGFBR1", "TGFBR2"], is_mac),
            "Mac_CSF1R": safe_mean(expr, "CSF1R", is_mac),
            "Mac_Efferocytosis_Rec": multi_mean(expr, ["MERTK", "AXL", "TREM2"], is_mac),
            "Mac_Inhibitory_Rec": multi_mean(expr, ["LILRB1", "LILRB2", "SIGLEC10", "VSIR", "CD274"], is_mac),
            "Mac_Costim_CD80_86_40": multi_mean(expr, ["CD80", "CD86", "CD40"], is_mac),
            "Mac_CXCL9_10": multi_mean(expr, ["CXCL9", "CXCL10"], is_mac),
            "Mac_IDO1": safe_mean(expr, "IDO1", is_mac),
            "Mac_IL10": safe_mean(expr, "IL10", is_mac),
            "Mac_B5_mean": multi_mean(expr, ["APOC1", "APOE", "SPP1", "GPNMB", "LGALS3"], is_mac),
            "Mac_MHCII6_mean": multi_mean(expr, ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"], is_mac),
        }
        rec["Ratio_IFNG_to_TGFB1_TME"] = rec["TME_flux_IFNG"] / (rec["TME_flux_TGFB1"] + 0.05)
        rec["Ratio_IFNG_to_Hypoxia_TME"] = rec["TME_flux_IFNG"] / (rec["TME_flux_VEGFA"] + rec["TME_flux_LDHA"] + 0.1)
        patient_rows.append(rec)

    df_p = pd.DataFrame(patient_rows)
    df_p.to_csv(OUT_DIR / "probe2_patient_tme_features.tsv", sep="\t", index=False)

    num_cols = [c for c in df_p.columns if c not in ("patient_key", "library_id", "resource_id", "stratum", "coupling_group", "rho_B5_MHCII6_raw", "rho_B5_MHCII6_adj") and not c.startswith("n_")]

    naive = df_p[df_p["stratum"] == "main_prechemotherapy"]
    post = df_p[df_p["stratum"] == "postchemotherapy_context"]
    nc = df_p[df_p["coupling_group"] == "Naive_Coupled"]
    nd = df_p[df_p["coupling_group"] == "Naive_Decoupled"]

    stat_rows = []
    for col in num_cols:
        sub14 = naive[["rho_B5_MHCII6_raw", "rho_B5_MHCII6_adj", col]].dropna()
        sub21 = df_p[["rho_B5_MHCII6_raw", "rho_B5_MHCII6_adj", col]].dropna()
        v_nc = nc[col].dropna().to_numpy()
        v_nd = nd[col].dropna().to_numpy()
        v_nv = naive[col].dropna().to_numpy()
        v_po = post[col].dropna().to_numpy()

        r14, p14 = spearmanr(sub14[col], sub14["rho_B5_MHCII6_raw"]) if len(sub14) >= 8 else (np.nan, np.nan)
        r14_adj, p14_adj = spearmanr(sub14[col], sub14["rho_B5_MHCII6_adj"]) if len(sub14) >= 8 else (np.nan, np.nan)
        r21, p21 = spearmanr(sub21[col], sub21["rho_B5_MHCII6_raw"]) if len(sub21) >= 10 else (np.nan, np.nan)
        p_nc_nd = float(mannwhitneyu(v_nc, v_nd).pvalue) if len(v_nc) >= 4 and len(v_nd) >= 4 else np.nan
        p_nv_po = float(mannwhitneyu(v_nv, v_po).pvalue) if len(v_nv) >= 5 and len(v_po) >= 5 else np.nan

        stat_rows.append({
            "feature": col,
            "median_Naive_Coupled_n7": float(np.median(v_nc)) if len(v_nc) else np.nan,
            "median_Naive_Decoupled_n7": float(np.median(v_nd)) if len(v_nd) else np.nan,
            "median_Postchemo_n7": float(np.median(v_po)) if len(v_po) else np.nan,
            "mwu_p_Coupled_vs_Decoupled": p_nc_nd,
            "spearman_rho_n14_raw": float(r14),
            "spearman_p_n14_raw": float(p14),
            "spearman_rho_n14_adj": float(r14_adj),
            "spearman_rho_n21_raw": float(r21),
            "spearman_p_n21_raw": float(p21),
            "mwu_p_Naive_vs_Postchemo": p_nv_po,
        })

    df_stat = pd.DataFrame(stat_rows)
    df_stat["fdr_n14_raw"] = benjamini_hochberg(df_stat["spearman_p_n14_raw"].to_numpy())
    df_stat["fdr_n21_raw"] = benjamini_hochberg(df_stat["spearman_p_n21_raw"].to_numpy())
    df_stat["fdr_Naive_vs_Postchemo"] = benjamini_hochberg(df_stat["mwu_p_Naive_vs_Postchemo"].to_numpy())
    df_stat = df_stat.sort_values("spearman_rho_n21_raw", ascending=False)
    df_stat.to_csv(OUT_DIR / "probe2_correlations_with_coupling.tsv", sep="\t", index=False)

    summary = {
        "total_all_QC_cells": int(total_cells_processed),
        "n_patients": int(len(df_p)),
        "top_pos_n21": df_stat.head(12).to_dict("records"),
        "top_neg_n21": df_stat.tail(12).to_dict("records"),
        "top_Naive_vs_Postchemo": df_stat.sort_values("mwu_p_Naive_vs_Postchemo").head(12).to_dict("records"),
        "top_n14_pos": df_stat.sort_values("spearman_rho_n14_raw", ascending=False).head(10).to_dict("records"),
        "top_n14_neg": df_stat.sort_values("spearman_rho_n14_raw", ascending=True).head(10).to_dict("records"),
    }
    (OUT_DIR / "probe2_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(f"Whole-TME paracrine ecology complete. Total QC cells analyzed: {total_cells_processed}")


if __name__ == "__main__":
    main()
