#!/usr/bin/env python3
"""Intracellular transcription factor (44 TFs) and pathway (13 non-overlapping modules) dual-axis gating across 21 primary human osteosarcomas."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "4"

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import CONFIG_DIR, DATA_ROOT, OUTPUT_ROOT
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr, mannwhitneyu, wilcoxon, rankdata

ROOT = DATA_ROOT
OUT_DIR = OUTPUT_ROOT / "osteosarcoma_discovery/intracellular_gating"
OUT_DIR.mkdir(parents=True, exist_ok=True)

A15 = [
    "CSTB", "CTSD", "CD63", "CTSB", "BRI3", "LGALS1", "GAPDH", "ASAH1",
    "S100A11", "TMSB10", "CTSS", "IFITM3", "CD68", "PLD3", "FCGR3A",
]
B5 = ["APOC1", "APOE", "SPP1", "GPNMB", "LGALS3"]
MHCII6 = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]
PROGRAM_EXCLUDE = set(A15 + B5 + MHCII6)

TFS = [
    "MITF", "TFEB", "TFE3", "TFEC", "NR1H3", "NR1H2", "PPARG", "PPARD", "RXRA",
    "SREBF1", "SREBF2", "SPI1", "MAFB", "MAF", "CEBPB", "CEBPD", "BHLHE40",
    "STAT1", "IRF1", "IRF8", "IRF7", "STAT2", "NFKB1", "RELA",
    "HIF1A", "EPAS1", "ARNT", "SMAD2", "SMAD3", "ATF3", "ATF4", "XBP1", "DDIT3",
    "NFE2L2", "STAT3", "STAT6", "KLF4", "MYC", "FOS", "JUN", "NFATC1", "NR4A1", "NR4A2", "EGR1",
]

MODULES = {
    "Lyso_vATPase_NonA15": [
        "ATP6V0D2", "ATP6V1A", "ATP6V1B2", "ATP6V0C", "ATP6V1F", "ATP6V0A1",
        "LAMP1", "LAMP2", "LIPA", "NPC1", "NPC2", "HEXA", "GLA", "MCOLN1", "GBA", "SCARB2",
    ],
    "Lipid_Uptake_Efflux_NonB5": [
        "ABCA1", "ABCG1", "CD36", "SCARB1", "TREM2", "TYROBP", "MSR1",
        "OLR1", "LPL", "FABP5", "FABP4", "PLIN2", "SOAT1", "APOE",
    ],
    "Efferocytosis_Receptors": [
        "MERTK", "AXL", "TYRO3", "GAS6", "PROS1", "STAB1", "TIMD4", "MFGE8", "LRP1",
    ],
    "OC_Resorption_Machinery": [
        "CTSK", "ACP5", "MMP9", "CA2", "DCSTAMP", "OCSTAMP", "SIGLEC15", "TCIRG1",
    ],
    "IFNG_Response_NonMHCII": [
        "GBP1", "GBP2", "GBP4", "GBP5", "CXCL9", "CXCL10", "CXCL11",
        "STAT1", "IRF1", "TAP1", "TAP2", "PSMB8", "PSMB9", "B2M", "WARS1", "IDO1",
    ],
    "MHCI_Presentation": [
        "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP",
    ],
    "Costimulation_Tcell_Activation": [
        "CD80", "CD86", "CD40", "ICOSLG", "TNFSF9", "IL12B", "IL15", "IL18",
    ],
    "Hypoxia_Glycolysis_NonGAPDH": [
        "SLC2A1", "HK2", "PFKFB3", "LDHA", "PGK1", "ENO1", "VEGFA", "ADM", "ERO1A", "NDRG1", "BNIP3", "CA9",
    ],
    "TGFB_Smad_Signaling": [
        "TGFB1", "TGFBR1", "TGFBR2", "SMAD2", "SMAD3", "SMAD7", "SERPINE1", "LRRC32",
    ],
    "UPR_ER_Stress": [
        "HSPA5", "HSP90B1", "CALR", "PDIA4", "ATF4", "DDIT3", "XBP1", "ERN1",
    ],
    "Complement_TissueRes_M2": [
        "C1QA", "C1QB", "C1QC", "MRC1", "CD163", "FOLR2", "STAB1", "VSIG4", "IL10", "MAF", "SELENOP",
    ],
    "OXPHOS_Mitochondrial": [
        "NDUFB8", "SDHB", "UQCRC2", "COX4I1", "ATP5F1A", "ATP5F1B", "CS", "CPT1A",
    ],
    "Monocyte_Classic": [
        "S100A8", "S100A9", "S100A12", "VCAN", "FCN1", "CD14", "LYZ", "CSF3R",
    ],
}
MODULES = {k: [g for g in v if g not in PROGRAM_EXCLUDE] for k, v in MODULES.items()}


def partial_spearman_two_cov(x: np.ndarray, y: np.ndarray, c1: np.ndarray, c2: np.ndarray) -> float:
    """Rank-based partial correlation controlling covariates c1 and c2."""
    rx = rankdata(x).astype(np.float64)
    ry = rankdata(y).astype(np.float64)
    z1 = rankdata(c1).astype(np.float64)
    z2 = rankdata(c2).astype(np.float64)
    Z = np.column_stack([np.ones(len(rx)), z1, z2])
    bx, *_ = np.linalg.lstsq(Z, rx, rcond=None)
    by, *_ = np.linalg.lstsq(Z, ry, rcond=None)
    ex = rx - Z @ bx
    ey = ry - Z @ by
    denom = np.sqrt(np.sum(ex * ex) * np.sum(ey * ey))
    if denom <= 1e-12:
        return np.nan
    return float(np.sum(ex * ey) / denom)


def score_gene_sets(mat: sp.csr_matrix, gene_to_idx: dict, sets: dict) -> pd.DataFrame:
    out = {}
    for name, genes in sets.items():
        idxs = [gene_to_idx[g] for g in genes if g in gene_to_idx]
        if not idxs:
            out[name] = np.zeros(mat.shape[0], dtype=np.float64)
        else:
            out[name] = np.asarray(mat[:, idxs].mean(axis=1)).ravel()
    return pd.DataFrame(out)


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
    bh = np.clip(bh, 0.0, 1.0)
    res = np.empty(n)
    res[order] = bh
    out[ok] = res
    return out


def main():
    cells = pd.read_csv(ROOT / "primary_osteosarcoma/common_expression/cells.tsv.gz", sep="\t")
    genes = pd.read_csv(ROOT / "primary_osteosarcoma/common_expression/genes.tsv", sep="\t")
    mat = sp.load_npz(ROOT / "primary_osteosarcoma/common_expression/logcp10k_common_genes_float64.npz").tocsr()
    assert mat.shape == (len(cells), len(genes)), (mat.shape, len(cells), len(genes))

    gene_to_idx = dict(zip(genes["gene"].astype(str), genes["gene_index"].astype(int)))
    panel_a = pd.read_csv(ROOT / "primary_osteosarcoma/summary_views/immune/panel_a_all_patient_views.tsv", sep="\t")
    pinfo = panel_a[panel_a["view"] == "primary"][
        ["patient_key", "resource_id", "stratum", "raw_Spearman", "depth_MT_partial_rank", "n_cells"]
    ].reset_index(drop=True)
    pinfo["coupling_group"] = np.where(
        pinfo["stratum"] == "postchemotherapy_context",
        "Postchemo_Decoupled",
        np.where(pinfo["raw_Spearman"] > 0, "Naive_Coupled", "Naive_Decoupled"),
    )

    all_sets = {"A15": A15, "B5": B5, "MHCII6": MHCII6, **MODULES}
    for tf in TFS:
        if tf not in PROGRAM_EXCLUDE and tf in gene_to_idx:
            all_sets[f"TF_{tf}"] = [tf]

    scores = score_gene_sets(mat, gene_to_idx, all_sets)
    df = pd.concat([cells.reset_index(drop=True), scores.reset_index(drop=True)], axis=1)
    df = df.merge(pinfo[["patient_key", "raw_Spearman", "depth_MT_partial_rank", "coupling_group"]], on="patient_key", how="left")

    df["log_counts"] = np.log1p(df["native_total_RNA_counts"].astype(float))
    df["mt_pct"] = df["native_recorded_MT_percent"].astype(float)

    feature_cols = [c for c in scores.columns if c not in ("A15", "B5", "MHCII6")]

    pair_rows = []
    elig_patients_mono_mac = []
    for pkey, sub in df.groupby("patient_key", sort=False):
        n_mac = (sub["lineage"] == "macrophage").sum()
        n_mon = (sub["lineage"] == "monocyte").sum()
        if n_mac >= 50 and n_mon >= 20:
            elig_patients_mono_mac.append(pkey)

    for col in ["A15", "B5", "MHCII6"] + feature_cols:
        deltas_mac_mon = []
        deltas_oc_mon = []
        for pkey in elig_patients_mono_mac:
            sub = df[df["patient_key"] == pkey]
            m_mac = sub.loc[sub["lineage"] == "macrophage", col].mean()
            m_mon = sub.loc[sub["lineage"] == "monocyte", col].mean()
            deltas_mac_mon.append(m_mac - m_mon)
        for pkey, sub in df.groupby("patient_key", sort=False):
            if (sub["lineage"] == "OC_like").sum() >= 20 and (sub["lineage"] == "monocyte").sum() >= 20:
                m_oc = sub.loc[sub["lineage"] == "OC_like", col].mean()
                m_mon = sub.loc[sub["lineage"] == "monocyte", col].mean()
                deltas_oc_mon.append(m_oc - m_mon)
        d_mm = np.asarray(deltas_mac_mon, dtype=float)
        stat_p = wilcoxon(d_mm).pvalue if len(d_mm) >= 6 and np.any(d_mm != 0) else np.nan
        pair_rows.append({
            "feature": col,
            "n_patients_mac_vs_mon": len(d_mm),
            "median_delta_mac_minus_mon": float(np.median(d_mm)),
            "mean_delta_mac_minus_mon": float(np.mean(d_mm)),
            "n_positive_mac_vs_mon": int(np.sum(d_mm > 0)),
            "wilcoxon_p_mac_vs_mon": float(stat_p),
            "n_patients_oc_vs_mon": len(deltas_oc_mon),
            "median_delta_oc_minus_mon": float(np.median(deltas_oc_mon)) if deltas_oc_mon else np.nan,
        })
    df_1a = pd.DataFrame(pair_rows)
    df_1a["fdr_mac_vs_mon"] = benjamini_hochberg(df_1a["wilcoxon_p_mac_vs_mon"].to_numpy())
    df_1a = df_1a.sort_values("median_delta_mac_minus_mon", ascending=False)
    df_1a.to_csv(OUT_DIR / "probe1_monocyte_to_mac_shifts.tsv", sep="\t", index=False)

    mac = df[df["lineage"] == "macrophage"].copy()
    corr_rows = []
    patients = pinfo["patient_key"].tolist()
    for feat in feature_cols:
        rho_ab_list, prho_ab_list = [], []
        rho_mhcii_b5hi_list, prho_mhcii_b5hi_list = [], []
        rho_mhcii_all_list = []
        for pkey in patients:
            sub = mac[mac["patient_key"] == pkey]
            assert len(sub) >= 50, (pkey, len(sub))
            ab = 0.5 * (rankdata(sub["A15"]) + rankdata(sub["B5"])) / len(sub)
            x = sub[feat].to_numpy()
            if np.std(x) <= 1e-12:
                rho_ab = np.nan; prho_ab = np.nan
            else:
                rho_ab = float(spearmanr(x, ab).statistic)
                prho_ab = partial_spearman_two_cov(x, ab, sub["log_counts"].to_numpy(), sub["mt_pct"].to_numpy())
            rho_ab_list.append(rho_ab); prho_ab_list.append(prho_ab)

            if np.std(x) <= 1e-12:
                rho_m_all = np.nan
            else:
                rho_m_all = float(spearmanr(x, sub["MHCII6"]).statistic)
            rho_mhcii_all_list.append(rho_m_all)

            med_b5 = sub["B5"].median()
            sub_hi = sub[sub["B5"] >= med_b5]
            xh = sub_hi[feat].to_numpy()
            if len(sub_hi) < 25 or np.std(xh) <= 1e-12:
                rho_mh = np.nan; prho_mh = np.nan
            else:
                rho_mh = float(spearmanr(xh, sub_hi["MHCII6"]).statistic)
                prho_mh = partial_spearman_two_cov(xh, sub_hi["MHCII6"].to_numpy(), sub_hi["log_counts"].to_numpy(), sub_hi["mt_pct"].to_numpy())
            rho_mhcii_b5hi_list.append(rho_mh); prho_mhcii_b5hi_list.append(prho_mh)

        rab = np.asarray(rho_ab_list, dtype=float)
        prab = np.asarray(prho_ab_list, dtype=float)
        rmh = np.asarray(rho_mhcii_b5hi_list, dtype=float)
        prmh = np.asarray(prho_mhcii_b5hi_list, dtype=float)
        valid_ab = rab[np.isfinite(rab)]
        valid_mh = prmh[np.isfinite(prmh)]
        corr_rows.append({
            "feature": feat,
            "median_rho_AB_raw": float(np.nanmedian(rab)),
            "median_partial_rho_AB": float(np.nanmedian(prab)),
            "n_pos_AB_21": int(np.nansum(prab > 0)),
            "n_valid_AB": int(len(valid_ab)),
            "wilcoxon_p_AB": float(wilcoxon(prab[np.isfinite(prab)]).pvalue) if len(prab[np.isfinite(prab)]) >= 10 else np.nan,
            "median_rho_MHCII_allMac": float(np.nanmedian(rho_mhcii_all_list)),
            "median_rho_MHCII_in_B5high_raw": float(np.nanmedian(rmh)),
            "median_partial_rho_MHCII_in_B5high": float(np.nanmedian(prmh)),
            "n_pos_MHCII_in_B5high": int(np.nansum(prmh > 0)),
            "n_valid_MHCII_in_B5high": int(len(valid_mh)),
            "wilcoxon_p_MHCII_in_B5high": float(wilcoxon(valid_mh).pvalue) if len(valid_mh) >= 10 else np.nan,
        })
    df_1b = pd.DataFrame(corr_rows)
    df_1b["fdr_AB"] = benjamini_hochberg(df_1b["wilcoxon_p_AB"].to_numpy())
    df_1b["fdr_MHCII_in_B5high"] = benjamini_hochberg(df_1b["wilcoxon_p_MHCII_in_B5high"].to_numpy())
    df_1b = df_1b.sort_values("median_partial_rho_AB", ascending=False)
    df_1b.to_csv(OUT_DIR / "probe1_within_patient_tf_pathway_correlations.tsv", sep="\t", index=False)

    b5hi_mask = np.zeros(len(df), dtype=bool)
    for pkey in patients:
        idx = df.index[(df["lineage"] == "macrophage") & (df["patient_key"] == pkey)].to_numpy()
        vals_b5 = df.loc[idx, "B5"].to_numpy()
        med_b5 = np.median(vals_b5)
        b5hi_mask[idx[vals_b5 >= med_b5]] = True

    df_hi = df.loc[b5hi_mask].copy()
    mat_hi = mat[b5hi_mask, :]
    p_means = np.zeros((len(patients), mat_hi.shape[1]), dtype=np.float64)
    for i, pkey in enumerate(patients):
        sel = (df_hi["patient_key"].to_numpy() == pkey)
        p_means[i, :] = np.asarray(mat_hi[sel, :].mean(axis=0)).ravel()

    expr_ok = np.sum(p_means > 0.05, axis=0) >= 4
    gene_names = genes["gene"].astype(str).to_numpy()

    g_coupling = pinfo["coupling_group"].to_numpy()
    idx_nc = np.where(g_coupling == "Naive_Coupled")[0]
    idx_nd = np.where(g_coupling == "Naive_Decoupled")[0]
    idx_naive = np.where(pinfo["stratum"].to_numpy() == "main_prechemotherapy")[0]
    idx_post = np.where(pinfo["stratum"].to_numpy() == "postchemotherapy_context")[0]

    rho_14 = pinfo.loc[idx_naive, "raw_Spearman"].to_numpy()
    rho_21 = pinfo["raw_Spearman"].to_numpy()

    screen_rows = []
    r_14 = rankdata(rho_14)
    r_21 = rankdata(rho_21)
    r_14c = r_14 - r_14.mean()
    r_21c = r_21 - r_21.mean()
    denom_14 = np.sqrt(np.sum(r_14c ** 2))
    denom_21 = np.sqrt(np.sum(r_21c ** 2))

    for j in np.where(expr_ok)[0]:
        v = p_means[:, j]
        v14 = v[idx_naive]
        rv14 = rankdata(v14) - (len(v14) + 1) / 2.0
        d14 = np.sqrt(np.sum(rv14 ** 2))
        s14 = float(np.sum(rv14 * r_14c) / (d14 * denom_14)) if d14 > 0 else np.nan

        rv21 = rankdata(v) - (len(v) + 1) / 2.0
        d21 = np.sqrt(np.sum(rv21 ** 2))
        s21 = float(np.sum(rv21 * r_21c) / (d21 * denom_21)) if d21 > 0 else np.nan

        nc_vals = v[idx_nc]
        nd_vals = v[idx_nd]
        po_vals = v[idx_post]
        nv_vals = v[idx_naive]
        diff_nc_nd = float(np.mean(nc_vals) - np.mean(nd_vals))
        diff_nv_po = float(np.mean(nv_vals) - np.mean(po_vals))

        p_nc_nd = float(mannwhitneyu(nc_vals, nd_vals, alternative="two-sided").pvalue)
        p_nv_po = float(mannwhitneyu(nv_vals, po_vals, alternative="two-sided").pvalue)
        screen_rows.append({
            "gene": gene_names[j],
            "in_MHCII6": gene_names[j] in MHCII6,
            "in_A15_B5": gene_names[j] in (A15 + B5),
            "mean_Naive_Coupled_n7": float(np.mean(nc_vals)),
            "mean_Naive_Decoupled_n7": float(np.mean(nd_vals)),
            "mean_Postchemo_n7": float(np.mean(po_vals)),
            "diff_Coupled_minus_Decoupled": diff_nc_nd,
            "mwu_p_Coupled_vs_Decoupled": p_nc_nd,
            "diff_Naive_minus_Postchemo": diff_nv_po,
            "mwu_p_Naive_vs_Postchemo": p_nv_po,
            "spearman_with_patient_coupling_n14": s14,
            "spearman_with_patient_coupling_n21": s21,
        })

    df_1c = pd.DataFrame(screen_rows)
    df_1c["fdr_Coupled_vs_Decoupled"] = benjamini_hochberg(df_1c["mwu_p_Coupled_vs_Decoupled"].to_numpy())
    df_1c["fdr_Naive_vs_Postchemo"] = benjamini_hochberg(df_1c["mwu_p_Naive_vs_Postchemo"].to_numpy())
    df_1c = df_1c.sort_values("spearman_with_patient_coupling_n21", ascending=False)
    df_1c.to_csv(OUT_DIR / "probe1_coupled_vs_decoupled_b5high_degs.tsv", sep="\t", index=False)

    cur_rows = []
    for feat in ["A15", "B5", "MHCII6"] + feature_cols:
        pm = df_hi.groupby("patient_key")[feat].mean().reindex(patients).to_numpy()
        nc_v, nd_v, po_v, nv_v = pm[idx_nc], pm[idx_nd], pm[idx_post], pm[idx_naive]
        cur_rows.append({
            "feature": feat,
            "mean_Naive_Coupled_n7": float(np.mean(nc_v)),
            "mean_Naive_Decoupled_n7": float(np.mean(nd_v)),
            "mean_Postchemo_n7": float(np.mean(po_v)),
            "diff_Coupled_minus_Decoupled": float(np.mean(nc_v) - np.mean(nd_v)),
            "mwu_p_Coupled_vs_Decoupled": float(mannwhitneyu(nc_v, nd_v).pvalue),
            "spearman_rho_n14": float(spearmanr(nv_v, rho_14).statistic),
            "spearman_p_n14": float(spearmanr(nv_v, rho_14).pvalue),
            "spearman_rho_n21": float(spearmanr(pm, rho_21).statistic),
            "spearman_p_n21": float(spearmanr(pm, rho_21).pvalue),
            "mwu_p_Naive_vs_Postchemo": float(mannwhitneyu(nv_v, po_v).pvalue),
        })
    df_cur = pd.DataFrame(cur_rows).sort_values("spearman_rho_n21", ascending=False)
    df_cur.to_csv(OUT_DIR / "probe1_curated_b5high_patient_coupling.tsv", sep="\t", index=False)

    summary = {
        "n_cells_total": int(len(df)),
        "n_macrophages": int(len(mac)),
        "n_patients": len(patients),
        "n_patients_paired_mac_mon": len(elig_patients_mono_mac),
        "top10_mono_to_mac_surge": df_1a.head(10)[["feature", "median_delta_mac_minus_mon", "n_positive_mac_vs_mon", "fdr_mac_vs_mon"]].to_dict("records"),
        "top10_within_patient_AB_drivers": df_1b.head(10)[["feature", "median_partial_rho_AB", "n_pos_AB_21", "fdr_AB"]].to_dict("records"),
        "top10_within_B5high_MHCII_drivers": df_1b.sort_values("median_partial_rho_MHCII_in_B5high", ascending=False).head(10)[["feature", "median_partial_rho_MHCII_in_B5high", "n_pos_MHCII_in_B5high", "fdr_MHCII_in_B5high"]].to_dict("records"),
        "bottom8_within_B5high_MHCII_inhibitors": df_1b.sort_values("median_partial_rho_MHCII_in_B5high", ascending=True).head(8)[["feature", "median_partial_rho_MHCII_in_B5high", "n_pos_MHCII_in_B5high", "fdr_MHCII_in_B5high"]].to_dict("records"),
        "top10_curated_patient_coupling_pos": df_cur.head(10).to_dict("records"),
        "top10_curated_patient_coupling_neg": df_cur.tail(10).to_dict("records"),
        "n_expressed_genes_screened": int(len(df_1c)),
        "top15_genomewide_pos_coupling": df_1c[~df_1c["in_MHCII6"]].head(15).to_dict("records"),
        "top15_genomewide_neg_coupling": df_1c[~df_1c["in_A15_B5"]].tail(15).to_dict("records"),
    }
    (OUT_DIR / "probe1_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print("Intracellular gating screen complete. Expressed genes screened:", len(df_1c))


if __name__ == "__main__":
    main()
