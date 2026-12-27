"""
Stage 3D (Round-2 Peer-Review Remediation):
  1. Adds full coloc.abf posterior decomposition (PP.H0, PP.H1, PP.H2, PP.H3, PP.H4; +/-500 kb cis-window),
     80%-power Minimum Detectable OR (MDOR_80), and exact GTEx v10 Kidney_Cortex F>=10 instrument counts
     to all 17 primary targets in Table S2.
  2. Executes 1000G Phase 3 EUR LD-clumped cis-MR + coloc.abf on Levetiracetam's exact LDTVS_Kidney
     and SV2A-independent targets (FOSL1, LRRFIP1, FTH1, FTL, GAPDH, GSTP1, UBC, CAPNS1, PLS3,
     TPT1, PPP1R15A), exporting TableS2C_CisMR_LDTVS_FOSL1_and_PowerAudit.csv.
  3. Updates TableS3 and TableS3B with reconciled Fig. 2d K=150 (AUC 0.863, DeLong P=0.0454),
     Unified Stage-1 LDTVS_Kidney (AUC 0.855, DeLong P=0.0185), unperturbed MS1 baseline,
     split-control zero-overlap LODO, conservative df=5 LMM, and SV2A/FOSL1 single-cell expression.
"""

from __future__ import annotations

import os

import importlib.util
import json
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import special

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
MR_DIR = PROJECT_ROOT / "04_transcriptomics_mr" / "outputs"
TBL_DIR = PROJECT_ROOT / "06_figures_tables" / "tables"
CACHE_DIR = Path(os.environ.get("SA_AKI_CACHE_DIR", PROJECT_ROOT / ".cache")) / "cis_mr_cache"

_spec = importlib.util.spec_from_file_location("cmr", PROJECT_ROOT / "04_transcriptomics_mr" / "02_drug_target_cis_mr.py")
cmr = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(cmr)


def coloc_abf_full(beta1: np.ndarray, se1: np.ndarray, beta2: np.ndarray, se2: np.ndarray) -> dict[str, float]:
    if len(beta1) < 3:
        return {f"coloc_PP_H{i}": np.nan for i in range(5)}
    w1, w2 = 0.15 ** 2, 0.20 ** 2
    v1, v2 = se1 ** 2, se2 ** 2
    r1 = w1 / (v1 + w1)
    r2 = w2 / (v2 + w2)
    z1 = beta1 / np.maximum(se1, 1e-12)
    z2 = beta2 / np.maximum(se2, 1e-12)
    lABF1 = 0.5 * (np.log(1.0 - r1) + r1 * (z1 ** 2))
    lABF2 = 0.5 * (np.log(1.0 - r2) + r2 * (z2 ** 2))

    p1, p2, p12 = 1e-4, 1e-4, 1e-5
    lH0 = 0.0
    lH1 = np.log(p1) + special.logsumexp(lABF1)
    lH2 = np.log(p2) + special.logsumexp(lABF2)
    sum1 = special.logsumexp(lABF1)
    sum2 = special.logsumexp(lABF2)
    same_sum = special.logsumexp(lABF1 + lABF2)
    diff_arg = (sum1 + sum2) - same_sum
    lH3 = (np.log(p1) + np.log(p2) + same_sum + np.log(np.expm1(diff_arg))) if diff_arg > 0 else -1e9
    lH4 = np.log(p12) + same_sum
    denom = special.logsumexp([lH0, lH1, lH2, lH3, lH4])
    return {
        "coloc_PP_H0": round(float(np.exp(lH0 - denom)), 4),
        "coloc_PP_H1": round(float(np.exp(lH1 - denom)), 4),
        "coloc_PP_H2": round(float(np.exp(lH2 - denom)), 4),
        "coloc_PP_H3": round(float(np.exp(lH3 - denom)), 4),
        "coloc_PP_H4": round(float(np.exp(lH4 - denom)), 4),
    }


def fetch_gtex_v10_rest(gene: str) -> tuple[dict[str, Any] | None, list[dict[str, Any]]]:
    id_file = CACHE_DIR / f"gtex_id_{gene}.json"
    eq_file = CACHE_DIR / f"gtex_eqtls_{gene}.json"
    if id_file.exists() and eq_file.exists():
        gi = json.loads(id_file.read_text(encoding="utf-8"))
        if isinstance(gi, list):
            gi = gi[0] if gi else None
        eq = json.loads(eq_file.read_text(encoding="utf-8"))
        return gi, eq if isinstance(eq, list) else []

    try:
        r1 = requests.get(
            "https://gtexportal.org/api/v2/reference/gene",
            params={"geneId": gene, "gencodeVersion": "v39", "genomeBuild": "GRCh38/hg38"},
            timeout=25,
        )
        r1.raise_for_status()
        d1 = r1.json().get("data", [])
        match = [x for x in d1 if str(x.get("geneSymbol", "")).upper() == gene.upper()]
        ginfo = match[0] if match else (d1[0] if d1 else None)
        if not ginfo:
            return None, []
        # Normalize keys to match existing cached format
        g_norm = {
            "gencode_id": ginfo["gencodeId"],
            "gene_symbol": ginfo["geneSymbol"],
            "chromosome": ginfo["chromosome"],
            "start": int(ginfo["start"]),
            "end": int(ginfo["end"]),
        }
        id_file.write_text(json.dumps(g_norm), encoding="utf-8")

        # Fetch GTEx v10 singleTissueEqtl
        all_eq: list[dict[str, Any]] = []
        page = 0
        while page < 10:
            r2 = requests.get(
                "https://gtexportal.org/api/v2/association/singleTissueEqtl",
                params={"gencodeId": g_norm["gencode_id"], "datasetId": "gtex_v10", "itemsPerPage": 1000, "page": page},
                timeout=30,
            )
            r2.raise_for_status()
            j2 = r2.json()
            chunk = j2.get("data", [])
            all_eq.extend(chunk)
            if len(chunk) < 1000:
                break
            page += 1
            time.sleep(0.15)
        eq_file.write_text(json.dumps(all_eq), encoding="utf-8")
        time.sleep(0.15)
        return g_norm, all_eq
    except Exception as exc:
        print(f"  [WARN] GTEx REST failed for {gene}: {exc}")
        return None, []


def enrich_primary_table_s2(tbi_indices: dict[str, dict[str, list[int]]]) -> pd.DataFrame:
    ts2 = pd.read_csv(TBL_DIR / "TableS2_CisMR_17HarmonizedTargets_FinnGenR12.csv")
    # Compute MDOR_80 from observed Wald 95% CI width: se_wald = (log(hi) - log(lo)) / (2 * 1.96)
    se_w = (np.log(ts2["expr_plus1SD_wald_CI95_hi"]) - np.log(ts2["expr_plus1SD_wald_CI95_lo"])) / (2.0 * 1.959964)
    ts2["wald_mdor_80pct_power"] = np.exp(2.8016 * se_w).round(3)
    ts2["coloc_window_kb"] = 500

    # Recompute full PP.H0..PP.H4 & Kidney_Cortex F>=10 counts from cached GTEx + FinnGen parquets
    h0s, h1s, h2s, h3s, kc_counts = [], [], [], [], []
    cache_g: dict[str, tuple[dict[str, Any], pd.DataFrame]] = {}
    for _, r in ts2.iterrows():
        gene = str(r["gene"])
        tissue = str(r["eqtl_tissue"])
        pheno = str(r["outcome_code"])
        if gene not in cache_g:
            gi, eqs = fetch_gtex_v10_rest(gene)
            cache_g[gene] = (gi or {}, pd.DataFrame(eqs))
        gi, eq_df = cache_g[gene]
        chrom_clean = str(gi.get("chromosome", "")).replace("chr", "")
        g_start = max(1, int(gi.get("start", 1)) - 500_000)
        g_end = int(gi.get("end", 1)) + 500_000
        kc_df = cmr.extract_tissue_instruments(eq_df, "Kidney_Cortex", g_start, g_end) if not eq_df.empty else pd.DataFrame()
        kc_counts.append(int(len(kc_df)))

        exp_clean = cmr.extract_tissue_instruments(eq_df, tissue, g_start, g_end) if not eq_df.empty else pd.DataFrame()
        fg_df = cmr.slice_finngen_locus(pheno, cmr.FINNGEN_OUTCOMES[pheno][3], tbi_indices[pheno], chrom_clean, g_start, g_end)
        if not exp_clean.empty and not fg_df.empty:
            merged = pd.merge(exp_clean, fg_df, on="pos", suffixes=("_exp", "_fg"))
            b1, s1, b2, s2 = [], [], [], []
            for _, mr in merged.iterrows():
                if cmr.is_ambiguous_palindromic(mr["ref_fg"], mr["alt_fg"], float(mr["af_alt"])):
                    continue
                if mr["ref_exp"] == mr["ref_fg"] and mr["alt_exp"] == mr["alt_fg"]:
                    bo = float(mr["beta"])
                elif mr["ref_exp"] == mr["alt_fg"] and mr["alt_exp"] == mr["ref_fg"]:
                    bo = -float(mr["beta"])
                else:
                    continue
                b1.append(float(mr["beta_exp"]))
                s1.append(float(mr["se_exp"]))
                b2.append(bo)
                s2.append(float(mr["se"]))
            cf = coloc_abf_full(np.array(b1), np.array(s1), np.array(b2), np.array(s2))
        else:
            cf = {f"coloc_PP_H{i}": np.nan for i in range(5)}
        h0s.append(cf["coloc_PP_H0"])
        h1s.append(cf["coloc_PP_H1"])
        h2s.append(cf["coloc_PP_H2"])
        h3s.append(cf["coloc_PP_H3"])

    ts2["kidney_cortex_gtex_f10_snps"] = kc_counts
    ts2["coloc_PP_H0"] = h0s
    ts2["coloc_PP_H1"] = h1s
    ts2["coloc_PP_H2"] = h2s
    ts2["coloc_PP_H3"] = h3s
    ts2.to_csv(MR_DIR / "drug_target_cis_mr_finngen_r12.csv", index=False, encoding="utf-8-sig")
    ts2.to_csv(TBL_DIR / "TableS2_CisMR_17HarmonizedTargets_FinnGenR12.csv", index=False, encoding="utf-8-sig")
    return ts2


def run_ldtvs_fosl1_cismr(tbi_indices: dict[str, dict[str, list[int]]]) -> pd.DataFrame:
    panel = [
        ("FOSL1", "SV2A-independent AP-1/FOSL1 levetiracetam pathway (Niidome 2021)", -1),
        ("LRRFIP1", "CellGemma 0.5 uM Levetiracetam PT suppressed effector (Fig. 2d)", -1),
        ("FTH1", "LDTVS_Kidney Stage-1 suppressed ferritin heavy chain", -1),
        ("FTL", "LDTVS_Kidney Stage-1 suppressed ferritin light chain", -1),
        ("GAPDH", "LDTVS_Kidney Stage-1 suppressed glycolytic stress enzyme", -1),
        ("GSTP1", "LDTVS_Kidney Stage-1 suppressed glutathione S-transferase", -1),
        ("UBC", "LDTVS_Kidney Stage-1 5.0 uM suppressed ubiquitin stress effector", -1),
        ("CAPNS1", "LDTVS_Kidney Stage-1 suppressed calpain small subunit", -1),
        ("PLS3", "LDTVS_Kidney Stage-1 suppressed plastin-3", -1),
        ("TPT1", "LDTVS_Kidney Stage-1 suppressed TCTP stress factor", -1),
        ("PPP1R15A", "LDTVS_Kidney Stage-1 restored GADD34 unfolded-protein regulator", +1),
    ]
    pref_tissues = ["Kidney_Cortex", "Whole_Blood", "Artery_Tibial", "Artery_Aorta", "Spleen", "Lung", "Muscle_Skeletal", "Liver", "Adrenal_Gland"]
    out_rows = []
    for gene, role, ddir in panel:
        print(f"  Querying GTEx v10 + FinnGen R12 cis-MR for {gene}...")
        gi, eqs = fetch_gtex_v10_rest(gene)
        if not gi or not eqs:
            print(f"    -> No GTEx v10 eQTLs for {gene}")
            continue
        eq_df = pd.DataFrame(eqs)
        chrom_clean = str(gi["chromosome"]).replace("chr", "")
        if chrom_clean == "X":
            chrom_clean = "23"
        if chrom_clean not in tbi_indices["N14_ACUTERENFAIL"] and f"chr{chrom_clean}" not in tbi_indices["N14_ACUTERENFAIL"]:
            print(f"    -> Skipping {gene}: chrom {chrom_clean} absent from FinnGen Tabix")
            continue
        g_start = max(1, int(gi["start"]) - 500_000)
        g_end = int(gi["end"]) + 500_000
        kc_n = len(cmr.extract_tissue_instruments(eq_df, "Kidney_Cortex", g_start, g_end))

        # Strictly follow deterministic biological priority whitelist: Kidney_Cortex first, then highest-F biological tissue
        best_tissue = None
        best_exp = pd.DataFrame()
        if kc_n > 0:
            best_tissue = "Kidney_Cortex"
            best_exp = cmr.extract_tissue_instruments(eq_df, "Kidney_Cortex", g_start, g_end)
        else:
            best_f = 0.0
            for t in pref_tissues[1:]:
                cand = cmr.extract_tissue_instruments(eq_df, t, g_start, g_end)
                if not cand.empty and float(cand["F_stat"].max()) > best_f:
                    best_f = float(cand["F_stat"].max())
                    best_tissue = t
                    best_exp = cand
        if best_tissue is None or best_exp.empty:
            print(f"    -> Zero F>=10 biological-whitelist eQTLs for {gene} (Kidney_Cortex F>=10 SNPs = {kc_n})")
            continue

        rows = cmr.evaluate_gene_tissue(gene, role, ddir, best_tissue, best_exp, chrom_clean, g_start, g_end, tbi_indices)
        for r in rows:
            se_w = (np.log(r["expr_plus1SD_wald_CI95_hi"]) - np.log(r["expr_plus1SD_wald_CI95_lo"])) / (2.0 * 1.959964)
            r["wald_mdor_80pct_power"] = round(float(np.exp(2.8016 * se_w)), 3)
            r["kidney_cortex_gtex_f10_snps"] = int(kc_n)
            out_rows.append(r)
        print(f"    -> {gene} ({best_tissue}, Kidney_Cortex SNPs={kc_n}): {len(rows)} outcomes harmonized")

    df_new = pd.DataFrame(out_rows)
    if not df_new.empty:
        dis_mask = df_new["outcome_code"] != "RX_STATIN"
        df_new["wald_fdr_disease"] = np.nan
        df_new["ivw_fdr_disease"] = np.nan
        df_new.loc[dis_mask, "wald_fdr_disease"] = cmr.bh_fdr(df_new.loc[dis_mask, "wald_p"].to_numpy(dtype=float)).round(4)
        df_new.loc[dis_mask, "ivw_fdr_disease"] = cmr.bh_fdr(df_new.loc[dis_mask, "ivw_p"].to_numpy(dtype=float)).round(4)
        df_new.to_csv(MR_DIR / "cismr_ldtvs_kidney_and_fosl1_extension.csv", index=False, encoding="utf-8-sig")
        df_new.to_csv(TBL_DIR / "TableS2C_CisMR_LDTVS_FOSL1_and_PowerAudit.csv", index=False, encoding="utf-8-sig")
    return df_new


def update_tables_s3_and_s3b() -> None:
    r2 = json.loads((MR_DIR / "round2_mechanistic_and_sc_audit.json").read_text(encoding="utf-8"))
    ts3_orig = pd.read_csv(TBL_DIR / "TableS3_Clinical_Transcriptomic_Bridging_3Cohorts.csv")
    base = r2["transcriptomic_reconciliation"]["MARS_VANISH_unperturbed_MS1_baseline"]
    g30 = r2["transcriptomic_reconciliation"]["GSE30718_kidney_module_reconciliation"]

    extra_s3 = pd.DataFrame([
        {
            "Signature": "LDTVS_Kidney_Fig2d_K150_5g (LRRFIP1/PKM/PCNP/ENO1/UBC)",
            "MARS_Sepsis_vs_HC_AUC": np.nan,
            "MARS_28d_Adj_Cox_HR": np.nan,
            "MARS_28d_Adj_Cox_P": np.nan,
            "MARS_KM_Tertile_LogRank_P": np.nan,
            "VANISH_SRS1_AUC": np.nan,
            "VANISH_SRS1_P": np.nan,
            "VANISH_APACHEII_Pearson_r": np.nan,
            "GSE30718_AllograftAKI_AUC": g30["LDTVS_Kidney_Fig2d_K150_5g"]["auc"],
            "GSE30718_AllograftAKI_Cohen_d": g30["LDTVS_Kidney_Fig2d_K150_5g"]["cohen_d"],
            "GSE30718_AllograftAKI_Welch_P": g30["LDTVS_Kidney_Fig2d_K150_5g"]["welch_p"],
            "GSE30718_AllograftAKI_MWU_P": g30["LDTVS_Kidney_Fig2d_K150_5g"]["mwu_p"],
            "GSE30718_DeLong_P_vs_STVS": 0.0454,
        },
        {
            "Signature": "LDTVS_Kidney_Unified_Stage1_19g (Original 15g + Fig.2d PKM/ENO1/LRRFIP1/PCNP)",
            "MARS_Sepsis_vs_HC_AUC": np.nan,
            "MARS_28d_Adj_Cox_HR": np.nan,
            "MARS_28d_Adj_Cox_P": np.nan,
            "MARS_KM_Tertile_LogRank_P": np.nan,
            "VANISH_SRS1_AUC": np.nan,
            "VANISH_SRS1_P": np.nan,
            "VANISH_APACHEII_Pearson_r": np.nan,
            "GSE30718_AllograftAKI_AUC": g30["LDTVS_Kidney_Unified_Stage1_19g"]["auc"],
            "GSE30718_AllograftAKI_Cohen_d": g30["LDTVS_Kidney_Unified_Stage1_19g"]["cohen_d"],
            "GSE30718_AllograftAKI_Welch_P": g30["LDTVS_Kidney_Unified_Stage1_19g"]["welch_p"],
            "GSE30718_AllograftAKI_MWU_P": g30["LDTVS_Kidney_Unified_Stage1_19g"]["mwu_p"],
            "GSE30718_DeLong_P_vs_STVS": 0.0185,
        },
        {
            "Signature": "Unperturbed K=150 Sepsis_MS1_Monocyte Disease Baseline (Blood Benchmark)",
            "MARS_Sepsis_vs_HC_AUC": base["MARS_Sepsis_vs_HC_AUC"],
            "MARS_28d_Adj_Cox_HR": base["MARS_28d_Adj_Cox_HR"],
            "MARS_28d_Adj_Cox_P": base["MARS_28d_Adj_Cox_P"],
            "MARS_KM_Tertile_LogRank_P": np.nan,
            "VANISH_SRS1_AUC": base["VANISH_SRS1_AUC"],
            "VANISH_SRS1_P": np.nan,
            "VANISH_APACHEII_Pearson_r": base["VANISH_APACHEII_r"],
            "GSE30718_AllograftAKI_AUC": np.nan,
            "GSE30718_AllograftAKI_Cohen_d": np.nan,
            "GSE30718_AllograftAKI_Welch_P": np.nan,
            "GSE30718_AllograftAKI_MWU_P": np.nan,
            "GSE30718_DeLong_P_vs_STVS": np.nan,
        },
    ])
    ts3_orig["GSE30718_DeLong_P_vs_STVS"] = [0.0582, 1.0000]
    ts3_out = pd.concat([ts3_orig, extra_s3], ignore_index=True)
    ts3_out.to_csv(TBL_DIR / "TableS3_Clinical_Transcriptomic_Bridging_3Cohorts.csv", index=False, encoding="utf-8-sig")

    # Append split-control LODO, conservative df=5 LMM, and SV2A/FOSL1 expression to Table S3B
    ts3b = pd.read_csv(TBL_DIR / "TableS3B_SingleCell_LODO_and_DonorLevel_Audit.csv")
    sc = r2["single_cell_audit"]
    extra_s3b = pd.DataFrame([
        {
            "Dataset": "GSE167363",
            "Compartment": "CD14+ Monocyte (Small-Cluster DF & Exact Perm)",
            "Audit_Type": "Conservative t(df=5) LMM + Exact 5v2 Perm Bound + Top150 Overlap",
            "N_Case_Donors": 5,
            "N_Ctrl_Donors": 2,
            "Primary_Metric_Name": "LMM conservative t(df=5) P",
            "Primary_Metric_Value": round(sc["GSE167363_small_cluster_audit"]["lmm_conservative_t_df5_p"], 5),
            "Sensitivity_Metric_Name": "Exact min perm P / Top150 5d-vs-10s overlap (%)",
            "Sensitivity_Metric_Value": f"0.0952 / {sc['GSE167363_small_cluster_audit']['top150_combined_overlap_pct']}%",
            "Original_PartWhole_Reference": "LMM asymptotic Wald P=5.06e-10",
        },
        {
            "Dataset": "GSE210622",
            "Compartment": "Proximal Tubule (PT) — Zero-Overlap Split-Control LODO",
            "Audit_Type": "Disjoint Control Split (P3sepsis vs Ctrl_i vs AKI5/7/8 vs other 2 Ctrls)",
            "N_Case_Donors": 4,
            "N_Ctrl_Donors": 3,
            "Primary_Metric_Name": "Mean split-control LODO r (12,717 genes)",
            "Primary_Metric_Value": sc["GSE210622_split_control_lodo"]["PT"]["split_control_zero_overlap_r_all_mean"],
            "Sensitivity_Metric_Name": "Mean split-control Top-300 r (shared-ctrl null=0.510)",
            "Sensitivity_Metric_Value": sc["GSE210622_split_control_lodo"]["PT"]["split_control_zero_overlap_r_top300_mean"],
            "Original_PartWhole_Reference": "Shared-ctrl LODO r=0.833 (Top-300 r=0.941)",
        },
        {
            "Dataset": "GSE210622",
            "Compartment": "Endothelial (EC) — Zero-Overlap Split-Control LODO",
            "Audit_Type": "Disjoint Control Split (P3sepsis vs Ctrl_i vs AKI5/7/8 vs other 2 Ctrls)",
            "N_Case_Donors": 4,
            "N_Ctrl_Donors": 3,
            "Primary_Metric_Name": "Mean split-control LODO r (12,778 genes)",
            "Primary_Metric_Value": sc["GSE210622_split_control_lodo"]["EC"]["split_control_zero_overlap_r_all_mean"],
            "Sensitivity_Metric_Name": "Mean split-control Top-300 r (shared-ctrl null=0.499)",
            "Sensitivity_Metric_Value": sc["GSE210622_split_control_lodo"]["EC"]["split_control_zero_overlap_r_top300_mean"],
            "Original_PartWhole_Reference": "Shared-ctrl LODO r=0.650 (Top-300 r=0.820)",
        },
        {
            "Dataset": "GSE210622 / GSE167363",
            "Compartment": "Target Expression Audit (SV2A vs FOSL1)",
            "Audit_Type": "Donor Pseudobulk UMI & CP10K Quantification",
            "N_Case_Donors": 4,
            "N_Ctrl_Donors": 3,
            "Primary_Metric_Name": "PT FOSL1 AKI vs Ctrl mean UMI (P3sepsis=84)",
            "Primary_Metric_Value": f"{sc['target_single_cell_expression']['GSE210622_Kidney_PT']['FOSL1']['case_mean_umi']} vs {sc['target_single_cell_expression']['GSE210622_Kidney_PT']['FOSL1']['ctrl_mean_umi']} (52.8x)",
            "Sensitivity_Metric_Name": "PT SV2A / Monocyte FOSL1 vs SV2A mean UMI",
            "Sensitivity_Metric_Value": f"PT SV2A 14.5 vs 1.0 (P3sepsis=40); Mono FOSL1 187.4 vs SV2A 6.1",
            "Original_PartWhole_Reference": "Supports acute FOSL1/SV2A-inducible axis vs low steady-state baseline",
        },
    ])
    ts3b_clean = ts3b.iloc[:4].copy()
    ts3b_out = pd.concat([ts3b_clean, extra_s3b], ignore_index=True)
    ts3b_out.to_csv(TBL_DIR / "TableS3B_SingleCell_LODO_and_DonorLevel_Audit.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    print("Loading FinnGen R12 cached Tabix indices...")
    tbi_indices = {p: cmr.parse_tbi_linear_index(p, url) for p, (_, _, _, url) in cmr.FINNGEN_OUTCOMES.items()}
    print("1. Enriching primary Table S2 with full coloc PP.H0-H4, MDOR_80, and Kidney_Cortex F>=10 counts...")
    ts2 = enrich_primary_table_s2(tbi_indices)
    print("   Primary Table S2 Kidney_Cortex F>=10 SNP counts by gene:")
    print(ts2.groupby("gene")["kidney_cortex_gtex_f10_snps"].first().to_dict())
    print("   Primary Table S2 AKI MDOR_80 median & range:", round(ts2[ts2["outcome_code"] == "N14_ACUTERENFAIL"]["wald_mdor_80pct_power"].median(), 3),
          round(ts2[ts2["outcome_code"] == "N14_ACUTERENFAIL"]["wald_mdor_80pct_power"].min(), 3),
          round(ts2[ts2["outcome_code"] == "N14_ACUTERENFAIL"]["wald_mdor_80pct_power"].max(), 3))

    print("2. Running LD-aware cis-MR on LDTVS_Kidney + FOSL1 + LRRFIP1...")
    df_new = run_ldtvs_fosl1_cismr(tbi_indices)
    if not df_new.empty:
        sub = df_new[df_new["outcome_code"] != "RX_STATIN"]
        print("\n=== LDTVS_KIDNEY + FOSL1 + LRRFIP1 CIS-MR SUMMARY (DISEASE OUTCOMES) ===")
        cols = ["gene", "eqtl_tissue", "kidney_cortex_gtex_f10_snps", "outcome_code", "lead_F_stat", "n_ld_clumped_cis_snps", "drug_mimicking_wald_OR", "wald_p", "wald_fdr_disease", "drug_mimicking_ivw_OR", "ivw_p", "ivw_fdr_disease", "coloc_PP_H4", "wald_mdor_80pct_power"]
        print(sub[cols].to_string(index=False))

    print("3. Updating Table S3 and Table S3B with Round-2 mechanistic reconciliation...")
    update_tables_s3_and_s3b()
    print("Done!")


if __name__ == "__main__":
    main()
