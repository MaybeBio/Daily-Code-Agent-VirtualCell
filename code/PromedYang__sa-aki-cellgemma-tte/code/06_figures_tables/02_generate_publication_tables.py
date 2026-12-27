"""
Stage 5B (Revised): Publication Tables Compiler (Main Tables 1-2 & Supplementary Tables S1-S4)
Compiles exact, peer-review-audited empirical tables directly from Stage 1-4 outputs:
  - Table1_Baseline_Characteristics_3Continents (.csv, .md) — FULL arm-level clinical baseline
    characteristics (unweighted & overlap-weighted means/proportions, SDs, missingness %,
    and SMDs across all 14 covariates + exact unique ICU stay vs enrollment reconciliation)
  - Table2_ThreeContinent_TTE_MetaAnalysis (.csv, .md) — Primary Time-Zero ITT meta-analysis
    with exact evaluable k_cohorts, RE primary under I2>50%, and VanderWeele common-outcome E_point & E_CI
  - Table2B_CohortSpecific_TTE_Effects (.csv)
  - Table2C_Landmark24h_Sensitivity_MetaAnalysis (.csv, .md) — 24h immortal-time-free for Trials 1-3
  - TableS1_CellGemma_104Drug_DualAxis_Leaderboard (.csv)
  - TableS2_CisMR_Targets_FinnGenR12 (.csv)
  - TableS3_Clinical_Transcriptomic_Bridging_3Cohorts (.csv)
  - TableS4_Statin_Sensitivity_and_Landmark_MetaAnalysis (.csv) — strict US+EU Full KDIGO
"""

from __future__ import annotations

import os

import json
from pathlib import Path
import pandas as pd

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
TBL_DIR = PROJECT_ROOT / "06_figures_tables" / "tables"
TBL_DIR.mkdir(parents=True, exist_ok=True)


def build_table1() -> None:
    smd = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_smd_balance.csv")
    eff = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_cohort_effects.csv")
    rec_path = PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_patient_reconciliation.json"
    rec = json.loads(rec_path.read_text(encoding="utf-8")) if rec_path.exists() else {}

    cov_names = {
        "age": ("Age, years", False),
        "male": ("Male sex, %", True),
        "weight_kg": ("Body weight, kg", False),
        "surgical_icu": ("Surgical ICU admission, %", True),
        "neuro_icu_dx": ("Neurologic/neurosurgical indication, %", True),
        "liver_disease_base": ("Baseline liver disease / bilirubin >= 2, %", True),
        "cr_baseline": ("Baseline serum creatinine, mg/dL", False),
        "vasopressor_base": ("Baseline vasopressor support, %", True),
        "mech_vent_base": ("Baseline invasive mechanical ventilation, %", True),
        "nephrotoxin_base": ("Concomitant nephrotoxic antimicrobial, %", True),
        "loop_diuretic_base": ("Baseline loop diuretic exposure, %", True),
        "min_platelets_base": ("Baseline minimum platelets, 10^9/L", False),
        "max_bilirubin_base": ("Baseline peak total bilirubin, mg/dL", False),
        "max_lactate_base": ("Baseline peak blood lactate, mmol/L", False),
        "apache_iv": ("APACHE IV severity score", False),
        "urgent_adm": ("Urgent / emergency ICU admission, %", True),
        "era_2010_2016": ("Admission era 2010-2016 (vs 2003-2009), %", True),
    }

    trial_specs = [
        ("Trial1_Levetiracetam_vs_ComparatorAED", "Trial 1: Levetiracetam vs Conventional AEDs"),
        ("Trial2_Propofol_vs_Etomidate", "Trial 2: Propofol vs Etomidate"),
        ("Trial3_Simvastatin_vs_Atorvastatin_Falsification", "Trial 3: Simvastatin vs Atorvastatin (Falsification)"),
    ]
    cohort_specs = [
        ("eICU_NorthAmerica", "North America (eICU-CRD)"),
        ("AmsterdamUMCdb_Europe", "Europe (AmsterdamUMCdb)"),
        ("INSPIRE_Asia", "Asia (INSPIRE)"),
    ]

    rows = []
    for tid, tshort in trial_specs:
        for cid, cshort in cohort_specs:
            ne = eff[(eff["trial_id"] == tid) & (eff["cohort"] == cid) & (eff["endpoint"] == "severe_sa_aki_7d_scr")]
            if ne.empty:
                continue
            n_trt = int(ne["n_sim"].iloc[0])
            n_cmp = int(ne["n_cmp"].iloc[0])
            n_sw = int(ne["n_switchers_retained_itt"].iloc[0]) if "n_switchers_retained_itt" in ne.columns else 0
            sub_s = smd[(smd["trial_id"] == tid) & (smd["cohort"] == cid)]
            for cov_key, (cov_lbl, is_pct) in cov_names.items():
                r = sub_s[sub_s["covariate"] == cov_key]
                if r.empty:
                    continue
                row = r.iloc[0]
                rows.append({
                    "Trial": tshort,
                    "Continent_Cohort": cshort,
                    "Treated_n": n_trt,
                    "Comparator_n": n_cmp,
                    "Switchers_Retained_ITT": n_sw,
                    "Covariate": cov_lbl,
                    "Is_Proportion": is_pct,
                    "Missing_pct": float(row.get("missing_pct", 0.0)),
                    "Treated_Unweighted_Mean": float(row["mean_simvastatin_unw"]),
                    "Treated_Unweighted_SD": float(row.get("sd_treated_unw", 0.0)),
                    "Comparator_Unweighted_Mean": float(row["mean_comparator_unw"]),
                    "Comparator_Unweighted_SD": float(row.get("sd_comparator_unw", 0.0)),
                    "Treated_OW_Mean": float(row.get("mean_treated_ow", row["mean_simvastatin_unw"])),
                    "Comparator_OW_Mean": float(row.get("mean_comparator_ow", row["mean_comparator_unw"])),
                    "Unweighted_SMD": float(row["smd_unweighted"]),
                    "Overlap_Weighted_SMD": float(row["smd_overlap_weighted"]),
                    "Stabilized_IPTW_SMD": float(row["smd_stabilized_iptw"]),
                })

    t1 = pd.DataFrame(rows)
    t1.to_csv(TBL_DIR / "Table1_Baseline_Characteristics_3Continents.csv", index=False, encoding="utf-8-sig")

    # Build full clinical Markdown Table 1 (Summary Balance + Full Arm-Level Clinical Baselines)
    md_lines = [
        "# Table 1: Cross-Continental Active-Comparator TTE Cohort Reconciliation, Clinical Baselines & Exact Overlap Balance",
        "",
    ]
    if rec:
        md_lines.append(
            f"**Patient Reconciliation (Time-Zero ITT):** Across all three target trials and three continents, "
            f"**{rec['grand_unique_icu_stays']:,} unique adult sepsis ICU admissions** contributed "
            f"**{rec['grand_sum_trial_enrollments']:,} trial-arm enrollments** "
            f"({rec['grand_cross_trial_overlaps']:,} patients eligible for more than one drug-class trial across continents: "
            f"eICU-CRD {rec['cohorts']['eICU_NorthAmerica']['unique_icu_stays']:,} unique / {rec['cohorts']['eICU_NorthAmerica']['sum_trial_enrollments']:,} enrollments; "
            f"AmsterdamUMCdb {rec['cohorts']['AmsterdamUMCdb_Europe']['unique_icu_stays']:,} unique / {rec['cohorts']['AmsterdamUMCdb_Europe']['sum_trial_enrollments']:,} enrollments; "
            f"INSPIRE {rec['cohorts']['INSPIRE_Asia']['unique_icu_stays']:,} unique / {rec['cohorts']['INSPIRE_Asia']['sum_trial_enrollments']:,} enrollments)."
        )
        md_lines.append("")

    # Part A: Cohort Sizes & Balance Summary
    agg_bal = (
        t1.groupby(["Trial", "Continent_Cohort", "Treated_n", "Comparator_n", "Switchers_Retained_ITT"])
        .agg(
            Max_Abs_Unweighted_SMD=("Unweighted_SMD", lambda s: round(float(s.abs().max()), 4)),
            Max_Abs_OverlapWeighted_SMD=("Overlap_Weighted_SMD", lambda s: round(float(s.abs().max()), 6)),
        )
        .reset_index()
    )
    md_lines.extend([
        "## Part A. Cohort Sample Sizes, ITT Switchers Retained, and Maximum Covariate Imbalance",
        "",
        "| Trial | Continent / Database | Candidate Arm (n) | Comparator Arm (n) | Dual-Drug Switchers Retained (ITT) | Max Unweighted |SMD| | Max Overlap-Weighted |SMD| |",
        "| :--- | :--- | ---: | ---: | ---: | ---: | ---: |",
    ])
    for _, r in agg_bal.iterrows():
        md_lines.append(
            f"| {r['Trial']} | {r['Continent_Cohort']} | {int(r['Treated_n']):,} | {int(r['Comparator_n']):,} "
            f"| {int(r['Switchers_Retained_ITT']):,} | {r['Max_Abs_Unweighted_SMD']:.4f} | {r['Max_Abs_OverlapWeighted_SMD']:.6f} |"
        )

    # Part B: Full Per-Covariate Clinical Baseline Characteristics
    md_lines.extend([
        "",
        "## Part B. Arm-Level Baseline Clinical & Laboratory Characteristics (Unweighted vs Overlap-Weighted)",
        "",
    ])
    for tid, tshort in trial_specs:
        md_lines.append(f"### {tshort}")
        md_lines.append("")
        for cid, cshort in cohort_specs:
            sub = t1[(t1["Trial"] == tshort) & (t1["Continent_Cohort"] == cshort)]
            if sub.empty:
                continue
            n_t = int(sub["Treated_n"].iloc[0])
            n_c = int(sub["Comparator_n"].iloc[0])
            md_lines.append(f"**{cshort}** (Candidate n = {n_t:,}; Comparator n = {n_c:,})")
            md_lines.append("")
            md_lines.append("| Baseline Covariate | Missing (%) | Candidate Unw | Comparator Unw | Candidate OW | Comparator OW | Unw SMD | OW SMD |")
            md_lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
            for _, r in sub.iterrows():
                if r["Is_Proportion"]:
                    cu = f"{r['Treated_Unweighted_Mean']*100:.1f}%"
                    mu = f"{r['Comparator_Unweighted_Mean']*100:.1f}%"
                    co = f"{r['Treated_OW_Mean']*100:.1f}%"
                    mo = f"{r['Comparator_OW_Mean']*100:.1f}%"
                else:
                    cu = f"{r['Treated_Unweighted_Mean']:.2f} ({r['Treated_Unweighted_SD']:.2f})"
                    mu = f"{r['Comparator_Unweighted_Mean']:.2f} ({r['Comparator_Unweighted_SD']:.2f})"
                    co = f"{r['Treated_OW_Mean']:.2f}"
                    mo = f"{r['Comparator_OW_Mean']:.2f}"
                md_lines.append(
                    f"| {r['Covariate']} | {r['Missing_pct']:.1f}% | {cu} | {mu} | {co} | {mo} "
                    f"| {r['Unweighted_SMD']:+.4f} | {r['Overlap_Weighted_SMD']:+.6f} |"
                )
            md_lines.append("")

    (TBL_DIR / "Table1_Baseline_Characteristics_3Continents.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")


def build_table2() -> None:
    eff = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_cohort_effects.csv")
    meta = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_meta_analysis.csv")
    lm_meta = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_landmark24_meta.csv")

    meta.to_csv(TBL_DIR / "Table2_ThreeContinent_TTE_MetaAnalysis.csv", index=False, encoding="utf-8-sig")
    eff.to_csv(TBL_DIR / "Table2B_CohortSpecific_TTE_Effects.csv", index=False, encoding="utf-8-sig")
    lm_meta.to_csv(TBL_DIR / "Table2C_Landmark24h_Sensitivity_MetaAnalysis.csv", index=False, encoding="utf-8-sig")

    md_lines = [
        "# Table 2: Three-Continent Overlap-Weighted Time-Zero ITT Target Trial Emulation & Meta-Analysis",
        "",
        "*Note: Primary pooled estimates use DerSimonian-Laird Random-Effects (RE); Fixed-Effect (FE) is shown as sensitivity only when I2 <= 50%. E-values apply VanderWeele & Ding (2017) common-outcome sqrt(OR) conversion whenever pooled or arm event incidence exceeds 15% (flagged `sqrt`). Numerators/denominators reflect strictly the `k` evaluable cohorts included in pooling.*",
        "",
        "| Trial | Endpoint | k | Candidate Events / N | Comparator Events / N | Primary RE OR (95% CI) | RE P | FE OR (95% CI) | I2 (%) | E_point / E_CI (Formula) |",
        "| :--- | :--- | ---: | ---: | ---: | :--- | ---: | :--- | ---: | :--- |",
    ]
    ep_order = ["severe_sa_aki_7d_scr", "stage3_or_rrt_7d", "make30", "death_30d"]
    ep_short = {
        "severe_sa_aki_7d_scr": "7-day Severe SA-AKI (Stage 2-3)",
        "stage3_or_rrt_7d": "7-day Stage 3 SA-AKI or RRT",
        "make30": "MAKE30 Composite",
        "death_30d": "30-day All-Cause Mortality",
    }
    for tid, tlbl in [
        ("Trial1_Levetiracetam_vs_ComparatorAED", "Trial 1: Levetiracetam vs Conventional AEDs"),
        ("Trial2_Propofol_vs_Etomidate", "Trial 2: Propofol vs Etomidate"),
        ("Trial3_Simvastatin_vs_Atorvastatin_Falsification", "Trial 3: Simvastatin vs Atorvastatin (Falsification)"),
    ]:
        for ep in ep_order:
            sub = meta[(meta["trial_id"] == tid) & (meta["endpoint"] == ep)]
            if sub.empty:
                continue
            r = sub.iloc[0]
            fml = "sqrt" if bool(r.get("e_value_common_sqrt", False)) else "rare"
            excl_raw = r.get("excluded_sparse_cohorts", None)
            excl_note = (
                f" (excl {excl_raw})"
                if pd.notna(excl_raw) and str(excl_raw).strip() not in ("", "None", "nan")
                else ""
            )
            fe_str = (
                f"{r['pooled_FE_effect']:.3f} ({r['pooled_FE_CI95_lo']:.3f}-{r['pooled_FE_CI95_hi']:.3f})"
                if float(r["I2_pct"]) <= 50.0
                else "— (I2 > 50%)"
            )
            md_lines.append(
                f"| {tlbl} | {ep_short[ep]}{excl_note} | {int(r['k_cohorts'])} "
                f"| {int(r['total_events_treated']):,} / {int(r['total_treated_n']):,} "
                f"| {int(r['total_events_comparator']):,} / {int(r['total_comparator_n']):,} "
                f"| {r['pooled_RE_effect']:.3f} ({r['pooled_RE_CI95_lo']:.3f}-{r['pooled_RE_CI95_hi']:.3f}) "
                f"| {r['pooled_RE_p']:.4f} "
                f"| {fe_str} "
                f"| {r['I2_pct']:.1f} | {r['e_value_point']:.2f} / {r['e_value_ci']:.2f} ({fml}) |"
            )

    md_lines.extend([
        "",
        "## Strict 24-Hour Landmark Immortal-Time-Free Sensitivity Meta-Analysis (Trials 1-3)",
        "",
        "| Trial (24h Landmark) | Endpoint | k | Candidate Events / N | Comparator Events / N | Pooled RE OR (95% CI) | RE P | I2 (%) | E_point / E_CI |",
        "| :--- | :--- | ---: | ---: | ---: | :--- | ---: | ---: | :--- |",
    ])
    for _, r in lm_meta.iterrows():
        md_lines.append(
            f"| {r['trial_id'].replace('_Landmark24h', '')} | {r['endpoint_label']} | {int(r['k_cohorts'])} "
            f"| {int(r['total_events_treated']):,} / {int(r['total_treated_n']):,} "
            f"| {int(r['total_events_comparator']):,} / {int(r['total_comparator_n']):,} "
            f"| {r['pooled_RE_effect']:.3f} ({r['pooled_RE_CI95_lo']:.3f}-{r['pooled_RE_CI95_hi']:.3f}) "
            f"| {r['pooled_RE_p']:.4f} | {r['I2_pct']:.1f} | {r['e_value_point']:.2f} / {r['e_value_ci']:.2f} |"
        )
    (TBL_DIR / "Table2_ThreeContinent_TTE_MetaAnalysis.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")


def build_supplementary_tables() -> None:
    lb = pd.read_csv(PROJECT_ROOT / "03_cellgemma_screen/outputs/cellgemma_drug_dual_axis_leaderboard.csv")
    lb.to_csv(TBL_DIR / "TableS1_CellGemma_104Drug_DualAxis_Leaderboard.csv", index=False, encoding="utf-8-sig")

    mr = pd.read_csv(PROJECT_ROOT / "04_transcriptomics_mr/outputs/drug_target_cis_mr_finngen_r12.csv")
    mr.to_csv(TBL_DIR / "TableS2_CisMR_17HarmonizedTargets_FinnGenR12.csv", index=False, encoding="utf-8-sig")
    old_s2 = TBL_DIR / "TableS2_CisMR_18Targets_FinnGenR12.csv"
    if old_s2.exists():
        old_s2.unlink()

    mr_sens_path = PROJECT_ROOT / "04_transcriptomics_mr/outputs/drug_target_cis_mr_tissue_sensitivity.csv"
    if mr_sens_path.exists():
        pd.read_csv(mr_sens_path).to_csv(
            TBL_DIR / "TableS2B_CisMR_MultiTissue_Sensitivity.csv", index=False, encoding="utf-8-sig"
        )

    tx = json.loads((PROJECT_ROOT / "04_transcriptomics_mr/outputs/transcriptomic_bridging_summary.json").read_text(encoding="utf-8"))
    tx_rows = [
        {
            "Signature": "Levetiracetam Dual-Axis Reversed Module (Regime I)",
            "MARS_Sepsis_vs_HC_AUC": tx["Levetiracetam_DualAxis_Signature"]["MARS_GSE65682_Blood"]["sepsis_vs_healthy_auc"],
            "MARS_28d_Adj_Cox_HR": tx["Levetiracetam_DualAxis_Signature"]["MARS_GSE65682_Blood"]["cox_adjusted_HR_per_SD"],
            "MARS_28d_Adj_Cox_P": tx["Levetiracetam_DualAxis_Signature"]["MARS_GSE65682_Blood"]["cox_adjusted_p"],
            "MARS_KM_Tertile_LogRank_P": tx["Levetiracetam_DualAxis_Signature"]["MARS_GSE65682_Blood"]["km_tertile_logrank_p"],
            "VANISH_SRS1_AUC": tx["Levetiracetam_DualAxis_Signature"]["VANISH_EMTAB7581_SepticShock_RCT"]["srs1_vs_srs2_auc"],
            "VANISH_SRS1_P": tx["Levetiracetam_DualAxis_Signature"]["VANISH_EMTAB7581_SepticShock_RCT"]["srs1_vs_srs2_p"],
            "VANISH_APACHEII_Pearson_r": tx["Levetiracetam_DualAxis_Signature"]["VANISH_EMTAB7581_SepticShock_RCT"]["apache_ii_pearson_r"],
            "GSE30718_AllograftAKI_AUC": tx["Levetiracetam_DualAxis_Signature"]["Human_AKI_KidneyBiopsy_GSE30718"]["aki_vs_control_auc"],
            "GSE30718_AllograftAKI_Cohen_d": tx["Levetiracetam_DualAxis_Signature"]["Human_AKI_KidneyBiopsy_GSE30718"]["aki_vs_control_cohen_d"],
            "GSE30718_AllograftAKI_Welch_P": tx["Levetiracetam_DualAxis_Signature"]["Human_AKI_KidneyBiopsy_GSE30718"]["aki_vs_control_welch_p"],
            "GSE30718_AllograftAKI_MWU_P": tx["Levetiracetam_DualAxis_Signature"]["Human_AKI_KidneyBiopsy_GSE30718"]["aki_vs_control_mwu_p"],
        },
        {
            "Signature": "Simvastatin Reversed Module (Regime II Control)",
            "MARS_Sepsis_vs_HC_AUC": tx["MARS_GSE65682_Blood"]["sepsis_vs_healthy_auc"],
            "MARS_28d_Adj_Cox_HR": tx["MARS_GSE65682_Blood"]["cox_adjusted_HR_per_SD"],
            "MARS_28d_Adj_Cox_P": tx["MARS_GSE65682_Blood"]["cox_adjusted_p"],
            "MARS_KM_Tertile_LogRank_P": tx["MARS_GSE65682_Blood"]["km_tertile_logrank_p"],
            "VANISH_SRS1_AUC": tx["VANISH_EMTAB7581_SepticShock_RCT"]["srs1_vs_srs2_auc"],
            "VANISH_SRS1_P": tx["VANISH_EMTAB7581_SepticShock_RCT"]["srs1_vs_srs2_p"],
            "VANISH_APACHEII_Pearson_r": tx["VANISH_EMTAB7581_SepticShock_RCT"]["apache_ii_pearson_r"],
            "GSE30718_AllograftAKI_AUC": tx["Human_AKI_KidneyBiopsy_GSE30718"]["aki_vs_control_auc"],
            "GSE30718_AllograftAKI_Cohen_d": tx["Human_AKI_KidneyBiopsy_GSE30718"]["aki_vs_control_cohen_d"],
            "GSE30718_AllograftAKI_Welch_P": tx["Human_AKI_KidneyBiopsy_GSE30718"]["aki_vs_control_welch_p"],
            "GSE30718_AllograftAKI_MWU_P": tx["Human_AKI_KidneyBiopsy_GSE30718"]["aki_vs_control_mwu_p"],
        },
    ]
    pd.DataFrame(tx_rows).to_csv(TBL_DIR / "TableS3_Clinical_Transcriptomic_Bridging_3Cohorts.csv", index=False, encoding="utf-8-sig")

    sc_audit_path = PROJECT_ROOT / "02_sc_signatures/outputs/scrna_rigor_sensitivity_audit.json"
    if sc_audit_path.exists():
        sca = json.loads(sc_audit_path.read_text(encoding="utf-8"))
        lodo_rows = []
        for ct, vals in sca["gse210622_leave_one_donor_out_concordance"].items():
            lodo_rows.append({
                "Dataset": "GSE210622_Kidney_Biopsy",
                "Compartment": ct,
                "Audit_Type": "Strict Leave-One-Donor-Out (P3sepsis vs other 3 AKI donors)",
                "N_Case_Donors": vals["n_aki_donors_total"],
                "N_Ctrl_Donors": vals["n_ctrl_donors"],
                "Primary_Metric_Name": "LODO_Pearson_r / Spearman_rho (All Expressed)",
                "Primary_Metric_Value": f"r={vals['p3sepsis_vs_other3_LODO_pearson_r']:.4f} / rho={vals['p3sepsis_vs_other3_LODO_spearman_rho']:.4f}",
                "Sensitivity_Metric_Name": "Out-of-Sample Top-300 r / Direction Agreement",
                "Sensitivity_Metric_Value": f"r={vals['top300_out_of_sample_LODO_pearson_r']:.4f} / {vals['top300_out_of_sample_direction_agreement_pct']:.1f}%",
                "Original_PartWhole_Reference": f"r={vals['p3sepsis_vs_all4_part_whole_pearson_r']:.4f}",
            })
        d16 = sca["gse167363_donor_level_deduplication_and_lmm"]
        lodo_rows.append({
            "Dataset": "GSE167363_Sepsis_PBMC",
            "Compartment": "CD14_MS1_Monocytes",
            "Audit_Type": "5-Unique-Donor Collapse + Donor-Random-Intercept LMM",
            "N_Case_Donors": d16["n_unique_sepsis_donors"],
            "N_Ctrl_Donors": d16["n_unique_healthy_donors"],
            "Primary_Metric_Name": "Donor-Collapsed MS1 Welch P / LMM P",
            "Primary_Metric_Value": f"Welch P={d16['donor_collapsed_ms1_welch_p']:.4g} / LMM P={d16['lmm_ms1_p']:.3e}",
            "Sensitivity_Metric_Name": "log2FC Invariance (10-sample vs 5-donor / T0-only)",
            "Sensitivity_Metric_Value": f"5-donor r={d16['transcriptome_log2FC_orig_vs_5donor_pearson_r']:.5f} / T0-only r={d16['transcriptome_log2FC_orig_vs_T0only_pearson_r']:.5f}",
            "Original_PartWhole_Reference": f"MHC-II Welch P={d16['donor_collapsed_mhc2_welch_p']:.4g} / LMM P={d16['lmm_mhc2_p']:.3e}",
        })
        pd.DataFrame(lodo_rows).to_csv(
            TBL_DIR / "TableS3B_SingleCell_LODO_and_DonorLevel_Audit.csv", index=False, encoding="utf-8-sig"
        )

    st_sens = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/tte_cross_continental_meta_analysis.csv")
    st_sens.loc[
        (st_sens["endpoint"] != "severe_sa_aki_7d_full") & (st_sens["k_cohorts"] == 2),
        "cohorts_included",
    ] = "US+EU (KR sparse <5 events)"
    st_sens.to_csv(TBL_DIR / "TableS4_Statin_Sensitivity_and_Landmark_MetaAnalysis.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    build_table1()
    build_table2()
    build_supplementary_tables()
    print("ALL REVISED PUBLICATION TABLES (Full Table 1, Table 2, Table 2C Landmark, Tables S1-S4) GENERATED!")


if __name__ == "__main__":
    main()
