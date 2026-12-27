"""
Stage 4D (Round-2 Peer-Review Remediation): Deep Clinical & Causal Rigor Audit
Consumes the enriched Time-Zero ITT weighted parquets produced by `03_extract_and_model_dual_axis_trials.py`
and executes every clinical/epidemiological audit requested by Reviewers 1-3:
  1. Trial 1 exact active-comparator drug composition breakdown across US, EU, and KR.
  2. Trial 1 comparator-specific sensitivities (ITT & 24h Landmark):
       - Phenytoin/Fosphenytoin excluded (Valproate + Carbamazepine + Lamotrigine)
       - Strict Regime IV only (Valproate + Carbamazepine; excludes Phenytoin & Regime II Lamotrigine)
       - Pairwise Levetiracetam vs Valproate alone
       - Pairwise Levetiracetam vs Phenytoin/Fosphenytoin alone
  3. Trial 1 prespecified clinical subgroups with formal interaction P-values (ITT & 24h Landmark):
       - Neurologic/Neurosurgical vs Non-Neurologic Sepsis
       - Vasopressor Shock vs No Baseline Vasopressor
       - Surgical ICU vs Medical ICU
       - Age >= 65 yr vs < 65 yr
       - Baseline SCr >= 1.0 vs < 1.0 mg/dL
  4. eICU-CRD HICL imputation fraction per arm + Non-NULL explicit drug name sensitivity.
  5. Observed ICU Levetiracetam dosing, route, and order duration profile across US, EU, and KR.
  6. Formal cross-trial Wald interaction tests comparing Trials 1, 2, and 3 (AKI & 30d mortality).
  7. Exports clean publication tables:
       - Table1_Baseline_Characteristics_3Continents.csv/.md (harmonized covariates + ESS summary)
       - Table2_ThreeContinent_TTE_MetaAnalysis.csv/.md (with REML/HKSJ, uniform E-values, cluster SEs)
       - Table2B_CohortSpecific_TTE_Effects.csv (generic candidate/comparator columns, Regime III label)
       - Table2C_Landmark24h_Sensitivity_MetaAnalysis.csv (with Stage 3/RRT, REML/HKSJ, uniform E-values)
       - Table2D_Landmark24h_CohortSpecific_and_Balance.csv (per-continent 24h landmark + refit SMD/ESS)
       - TableS4_Statin_Sensitivity_and_Landmark_MetaAnalysis.csv (uniform E-values)
       - TableS5_Trial1_Comparator_Subgroups_and_RigorousSensitivities.csv
"""

from __future__ import annotations

import os

import importlib.util
import json
from pathlib import Path
from typing import Any

import duckdb
import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
OUT_DIR = PROJECT_ROOT / "05_multicenter_tte" / "outputs"
TBL_DIR = PROJECT_ROOT / "06_figures_tables" / "tables"

EICU_DIR = Path(os.environ.get("SA_AKI_EICU_DIR", PROJECT_ROOT / "data_controlled" / "eicu")).as_posix()
AUMC_DIR = Path(os.environ.get("SA_AKI_AMSTERDAM_DIR", PROJECT_ROOT / "data_controlled" / "amsterdamUMCdb")).as_posix()
INSP_DIR = Path(os.environ.get("SA_AKI_INSPIRE_DIR", PROJECT_ROOT / "data_controlled" / "inspire")).as_posix()

_spec = importlib.util.spec_from_file_location(
    "causal_engine", PROJECT_ROOT / "05_multicenter_tte" / "02_run_tte_causal_models.py"
)
ce = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(ce)


def load_trial_parquets(trial_prefix: str) -> dict[str, pd.DataFrame]:
    out = {}
    for cid in ["eICU_NorthAmerica", "AmsterdamUMCdb_Europe", "INSPIRE_Asia"]:
        p = OUT_DIR / f"weighted_{trial_prefix}_{cid.lower()}.parquet"
        if p.exists():
            out[cid] = pd.read_parquet(p)
    return out


def pool_subset_across_cohorts(
    cohort_map: dict[str, pd.DataFrame],
    mask_fn,
    endpoint: str,
    refit_ps: bool = True,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    c_rows = []
    for cid, df in cohort_map.items():
        sub = df[mask_fn(df)].copy().reset_index(drop=True)
        n1 = int((sub["arm_treated"] == 1).sum())
        n0 = int((sub["arm_treated"] == 0).sum())
        if n1 < 12 or n0 < 12:
            continue
        if refit_ps:
            try:
                _ps, ow, _siptw, smds, X_std = ce.fit_propensity_weights(sub, trt_col="arm_treated")
                max_smd = max(abs(r["smd_overlap_weighted"]) for r in smds)
            except Exception:
                ow = sub["ow"].to_numpy(dtype=float)
                X_std = None
                max_smd = np.nan
        else:
            ow = sub["ow"].to_numpy(dtype=float)
            X_std = None
            max_smd = np.nan
        cl_vec = sub["hospitalid"].to_numpy() if (cid == "eICU_NorthAmerica" and "hospitalid" in sub.columns) else None
        est = ce.estimate_binary_treatment_effect(sub, endpoint, ow, X_std if refit_ps else None, trt_col="arm_treated", cluster_ids=cl_vec)
        c_rows.append({"cohort": cid, "max_ow_smd": round(float(max_smd), 6) if pd.notna(max_smd) else np.nan, **est})

    if not c_rows:
        return {}, []
    cdf = pd.DataFrame(c_rows)
    valid = cdf[cdf["log_or"].notna() & (cdf["se_log_or"] > 0)]
    if valid.empty:
        return {}, c_rows
    tot_tr = int(valid["n_sim"].sum())
    tot_cm = int(valid["n_cmp"].sum())
    ev_tr = int(valid["events_sim"].sum())
    ev_cm = int(valid["events_cmp"].sum())
    pooled_prev = (ev_tr + ev_cm) / max(1, tot_tr + tot_cm)
    max_arm_prev = max(ev_tr / max(1, tot_tr), ev_cm / max(1, tot_cm))
    is_common = max(pooled_prev, max_arm_prev) > 0.15
    m = ce.random_effects_meta(valid["log_or"].tolist(), valid["se_log_or"].tolist(), common_outcome=is_common)
    m_cl = ce.random_effects_meta(valid["log_or"].tolist(), valid["se_cluster"].tolist(), common_outcome=is_common)
    return {
        "k_cohorts": m["k_cohorts"],
        "cohorts_used": ";".join(valid["cohort"].tolist()),
        "n_candidate": tot_tr,
        "events_candidate": ev_tr,
        "n_comparator": tot_cm,
        "events_comparator": ev_cm,
        "pooled_RE_log_or": m["pooled_RE_log_or"],
        "pooled_RE_se": m["pooled_RE_se"],
        "pooled_RE_OR": m["pooled_RE_effect"],
        "CI95_lo": m["pooled_RE_CI95_lo"],
        "CI95_hi": m["pooled_RE_CI95_hi"],
        "p_value": m["pooled_RE_p"],
        "HKSJ_CI95_lo": m["pooled_HKSJ_CI95_lo"],
        "HKSJ_CI95_hi": m["pooled_HKSJ_CI95_hi"],
        "HKSJ_p": m["pooled_HKSJ_p"],
        "cluster_p": m_cl.get("pooled_RE_p"),
        "I2_pct": m["I2_pct"],
        "e_value_common_sqrt": m["e_value_common_sqrt"],
        "e_value_point": m["e_value_point"],
        "e_value_ci": m["e_value_ci"],
    }, c_rows


def audit_levetiracetam_dosing(t1_map: dict[str, pd.DataFrame]) -> dict[str, Any]:
    con = duckdb.connect()
    con.execute("SET memory_limit='3.0GB'; SET threads=4;")
    dosing: dict[str, Any] = {}

    # 1. eICU-CRD Levetiracetam arm dosing
    e_ids = t1_map["eICU_NorthAmerica"].loc[t1_map["eICU_NorthAmerica"]["arm_treated"] == 1, ["stay_id"]].copy()
    con.register("t1_eicu_lev", e_ids)
    e_df = con.execute(f"""
        SELECT m.patientunitstayid, m.dosage, m.routeadmin, m.frequency,
               (m.drugstopoffset - m.drugstartoffset) / 1440.0 AS order_dur_days
        FROM read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true) m
        JOIN t1_eicu_lev s ON m.patientunitstayid = s.stay_id
        WHERE coalesce(m.drugordercancelled, false) = false
          AND (m.drughiclseqno IN (20952,38373) OR regexp_matches(lower(coalesce(m.drugname,'')), 'levetiracetam|keppra'))
    """).df()
    e_mg = pd.to_numeric(e_df["dosage"].astype(str).str.extract(r"(\d+(?:\.\d+)?)")[0], errors="coerce")
    e_mg = e_mg[(e_mg >= 100) & (e_mg <= 4000)]
    e_dur = e_df.groupby("patientunitstayid")["order_dur_days"].max()
    e_dur = e_dur[(e_dur > 0) & (e_dur <= 60)]
    dosing["eICU_NorthAmerica"] = {
        "n_lev_patients": int(len(e_ids)),
        "n_orders": int(len(e_df)),
        "top_routes": e_df["routeadmin"].fillna("Unknown").value_counts().head(5).to_dict(),
        "single_dose_mg_median": round(float(e_mg.median()), 1) if len(e_mg) else None,
        "single_dose_mg_iqr": [round(float(e_mg.quantile(0.25)), 1), round(float(e_mg.quantile(0.75)), 1)] if len(e_mg) else None,
        "order_duration_days_median": round(float(e_dur.median()), 2) if len(e_dur) else None,
        "order_duration_days_iqr": [round(float(e_dur.quantile(0.25)), 2), round(float(e_dur.quantile(0.75)), 2)] if len(e_dur) else None,
    }

    # 2. AmsterdamUMCdb Levetiracetam arm dosing
    a_ids = t1_map["AmsterdamUMCdb_Europe"].loc[t1_map["AmsterdamUMCdb_Europe"]["arm_treated"] == 1, ["stay_id"]].copy()
    con.register("t1_aumc_lev", a_ids)
    a_df = con.execute(f"""
        SELECT d.admissionid, d.dose, d.doseunit, d.ordercategory,
               (d.stop - d.start) / 86400000.0 AS dur_days, d.start, d.stop
        FROM read_csv_auto('{AUMC_DIR}/drugitems.csv', ignore_errors=true) d
        JOIN t1_aumc_lev s ON d.admissionid = s.stay_id
        WHERE lower(d.item) SIMILAR TO '.*(levetiracetam|keppra).*'
    """).df()
    a_mg = pd.to_numeric(a_df["dose"], errors="coerce")
    a_mg = a_mg[(a_mg >= 100) & (a_mg <= 4000)]
    a_span = a_df.groupby("admissionid").apply(lambda g: (g["stop"].max() - g["start"].min()) / 86400000.0, include_groups=False)
    a_span = a_span[(a_span >= 0) & (a_span <= 60)]
    dosing["AmsterdamUMCdb_Europe"] = {
        "n_lev_patients": int(len(a_ids)),
        "n_orders": int(len(a_df)),
        "top_categories": a_df["ordercategory"].fillna("Unknown").value_counts().head(5).to_dict(),
        "single_dose_mg_median": round(float(a_mg.median()), 1) if len(a_mg) else None,
        "single_dose_mg_iqr": [round(float(a_mg.quantile(0.25)), 1), round(float(a_mg.quantile(0.75)), 1)] if len(a_mg) else None,
        "treatment_span_days_median": round(float(a_span.median()), 2) if len(a_span) else None,
        "treatment_span_days_iqr": [round(float(a_span.quantile(0.25)), 2), round(float(a_span.quantile(0.75)), 2)] if len(a_span) else None,
    }

    # 3. INSPIRE Levetiracetam arm route & span
    i_ids = t1_map["INSPIRE_Asia"].loc[t1_map["INSPIRE_Asia"]["arm_treated"] == 1, ["stay_id"]].copy()
    con.register("t1_insp_lev", i_ids)
    i_df = con.execute(f"""
        SELECT m.subject_id, m.route, m.drug_name, m.chart_time
        FROM read_csv_auto('{INSP_DIR}/medications.csv.gz', ignore_errors=true) m
        JOIN t1_insp_lev s ON m.subject_id = s.stay_id
        WHERE regexp_matches(lower(coalesce(m.drug_name,'')), 'levetiracetam|keppra')
    """).df()
    i_span = i_df.groupby("subject_id")["chart_time"].apply(lambda s: (s.max() - s.min()) / 1440.0)
    i_span = i_span[(i_span >= 0) & (i_span <= 60)]
    dosing["INSPIRE_Asia"] = {
        "n_lev_patients": int(len(i_ids)),
        "n_records": int(len(i_df)),
        "top_routes": i_df["route"].fillna("Unknown").value_counts().head(5).to_dict(),
        "treatment_span_days_median": round(float(i_span.median()), 2) if len(i_span) else None,
        "treatment_span_days_iqr": [round(float(i_span.quantile(0.25)), 2), round(float(i_span.quantile(0.75)), 2)] if len(i_span) else None,
    }
    return dosing


def rebuild_publication_tables(
    comp_rows: list[dict[str, Any]],
    sg_rows: list[dict[str, Any]],
    x_rows: list[dict[str, Any]],
) -> None:
    """Re-exports clean, fully harmonized main & supplementary TTE tables into 06_figures_tables/tables/."""
    smd_df = pd.read_csv(OUT_DIR / "unified_3trial_smd_balance.csv")
    meta_df = pd.read_csv(OUT_DIR / "unified_3trial_meta_analysis.csv")
    eff_df = pd.read_csv(OUT_DIR / "unified_3trial_cohort_effects.csv")
    lm_meta_df = pd.read_csv(OUT_DIR / "unified_3trial_landmark24_meta.csv")
    lm_eff_df = pd.read_csv(OUT_DIR / "unified_3trial_landmark24_cohort_effects.csv")
    ess_df = pd.read_csv(OUT_DIR / "unified_3trial_ess_and_balance_summary.csv")
    t4_df = pd.read_csv(OUT_DIR / "tte_cross_continental_meta_analysis.csv")

    # 1. Generic column naming for Table 2B (fixes R3-m6: no legacy n_sim on Trial 1/2)
    rename_map = {
        "n_sim": "n_candidate",
        "events_sim": "events_candidate",
        "rate_sim_raw": "rate_candidate_raw",
        "rate_sim_weighted": "rate_candidate_weighted",
        "n_cmp": "n_comparator",
        "events_cmp": "events_comparator",
        "rate_cmp_raw": "rate_comparator_raw",
        "rate_cmp_weighted": "rate_comparator_weighted",
    }
    eff_clean = eff_df.rename(columns=rename_map)
    lm_eff_clean = lm_eff_df.rename(columns=rename_map)

    eff_clean.to_csv(TBL_DIR / "Table2B_CohortSpecific_TTE_Effects.csv", index=False, encoding="utf-8-sig")
    lm_eff_clean.to_csv(TBL_DIR / "Table2D_Landmark24h_CohortSpecific_and_Balance.csv", index=False, encoding="utf-8-sig")
    meta_df.to_csv(TBL_DIR / "Table2_ThreeContinent_TTE_MetaAnalysis.csv", index=False, encoding="utf-8-sig")
    lm_meta_df.to_csv(TBL_DIR / "Table2C_Landmark24h_Sensitivity_MetaAnalysis.csv", index=False, encoding="utf-8-sig")
    t4_df.to_csv(TBL_DIR / "TableS4_Statin_Sensitivity_and_Landmark_MetaAnalysis.csv", index=False, encoding="utf-8-sig")
    ess_df.to_csv(TBL_DIR / "TableS5B_ESS_and_HigherMoment_Balance_18Strata.csv", index=False, encoding="utf-8-sig")

    # Rebuild Table 1 CSV & MD cleanly with ESS, variance ratios, and harmonized INSPIRE platelets
    trial_name_map = {
        "Trial1_Levetiracetam_vs_ComparatorAED": "Trial 1: Levetiracetam vs Conventional AEDs",
        "Trial2_Propofol_vs_Etomidate": "Trial 2: Propofol vs Etomidate",
        "Trial3_Simvastatin_vs_Atorvastatin_Falsification": "Trial 3: Simvastatin vs Atorvastatin (Falsification)",
    }
    coh_name_map = {
        "eICU_NorthAmerica": "North America (eICU-CRD)",
        "AmsterdamUMCdb_Europe": "Europe (AmsterdamUMCdb)",
        "INSPIRE_Asia": "Asia (INSPIRE)",
    }
    cov_labels = {
        "age": ("Age (years)", False),
        "male": ("Male sex (%)", True),
        "weight_kg": ("Body weight (kg)", False),
        "surgical_icu": ("Surgical ICU admission (%)", True),
        "neuro_icu_dx": ("Neurologic / neurosurgical diagnosis (%)", True),
        "liver_disease_base": ("Baseline liver disease / bilirubin >= 2.0 (%)", True),
        "cr_baseline": ("Baseline serum creatinine (mg/dL)", False),
        "vasopressor_base": ("Baseline vasopressor use (%)", True),
        "mech_vent_base": ("Invasive mechanical ventilation (%)", True),
        "nephrotoxin_base": ("Baseline nephrotoxin exposure (%)", True),
        "loop_diuretic_base": ("Baseline loop diuretic use (%)", True),
        "min_platelets_base": ("Baseline platelet count (x10^9/L)", False),
        "max_bilirubin_base": ("Baseline total bilirubin (mg/dL)", False),
        "max_lactate_base": ("Baseline serum lactate (mmol/L)", False),
        "apache_iv": ("APACHE IV severity score", False),
        "urgent_adm": ("Urgent / emergency admission (%)", True),
        "era_2010_2016": ("Admission era 2010-2016 (%)", True),
    }

    t1_rows = []
    # Map N & switchers per trial x cohort
    n_lookup = eff_clean[eff_clean["endpoint"] == "severe_sa_aki_7d_scr"].set_index(["trial_id", "cohort"])
    for _, r in smd_df.iterrows():
        tid, cid, cov = r["trial_id"], r["cohort"], r["covariate"]
        lbl, is_prop = cov_labels.get(cov, (cov, False))
        nr = n_lookup.loc[(tid, cid)]
        t1_rows.append({
            "Trial": trial_name_map.get(tid, tid),
            "Continent_Cohort": coh_name_map.get(cid, cid),
            "Treated_n": int(nr["n_candidate"]),
            "Comparator_n": int(nr["n_comparator"]),
            "ESS_Candidate": round(float(r["ess_treated"]), 1),
            "ESS_Comparator": round(float(r["ess_comparator"]), 1),
            "Switchers_Retained_ITT": int(nr["n_switchers_retained_itt"]),
            "Covariate": lbl,
            "Is_Proportion": is_prop,
            "Missing_pct": r["missing_pct"],
            "Treated_Unweighted_Mean": r["mean_simvastatin_unw"],
            "Treated_Unweighted_SD": r["sd_treated_unw"],
            "Comparator_Unweighted_Mean": r["mean_comparator_unw"],
            "Comparator_Unweighted_SD": r["sd_comparator_unw"],
            "Treated_OW_Mean": r["mean_treated_ow"],
            "Comparator_OW_Mean": r["mean_comparator_ow"],
            "Variance_Ratio_OW": r["variance_ratio_ow"],
            "Unweighted_SMD": r["smd_unweighted"],
            "Overlap_Weighted_SMD": r["smd_overlap_weighted"],
            "Stabilized_IPTW_SMD": r["smd_stabilized_iptw"],
        })
    t1_df = pd.DataFrame(t1_rows)
    t1_df.to_csv(TBL_DIR / "Table1_Baseline_Characteristics_3Continents.csv", index=False, encoding="utf-8-sig")

    # Render clean Table 1 Markdown
    md1 = [
        "# Table 1. Baseline Clinical Characteristics, Covariate Missingness, Effective Sample Size (ESS), and Propensity Overlap-Weighting Balance Across Three Continents (Time-Zero First-Drug ITT)",
        "",
        "## Part A. Cohort Summary, Effective Sample Size (ESS), and Maximum Standardized Mean Differences (|SMD|)",
        "",
        "| Trial | Continent / Database | Candidate Arm n (ESS) | Comparator Arm n (ESS) | Dual-Arm Switchers Retained (ITT) | Covariates Modeled | Max Unweighted |SMD| | Max Overlap-Weighted |SMD| | Max Missingness-Ind |SMD| | Max Stabilized IPTW |SMD| |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    ess_itt = ess_df[ess_df["design"] == "TimeZero_ITT"].set_index(["trial_id", "cohort"])
    for tid in ["Trial1_Levetiracetam_vs_ComparatorAED", "Trial2_Propofol_vs_Etomidate", "Trial3_Simvastatin_vs_Atorvastatin_Falsification"]:
        for cid in ["eICU_NorthAmerica", "AmsterdamUMCdb_Europe", "INSPIRE_Asia"]:
            nr = n_lookup.loc[(tid, cid)]
            er = ess_itt.loc[(tid, cid)]
            g_s = smd_df[(smd_df["trial_id"] == tid) & (smd_df["cohort"] == cid)]
            md1.append(
                f"| {trial_name_map[tid]} | {coh_name_map[cid]} | {int(nr['n_candidate']):,} ({er['ess_candidate']:.1f}) | "
                f"{int(nr['n_comparator']):,} ({er['ess_comparator']:.1f}) | {int(nr['n_switchers_retained_itt']):,} | "
                f"{int(er['n_covariates'])} | {er['max_unw_smd']:.4f} | {er['max_ow_smd']:.6f} | "
                f"{er['max_missing_ind_ow_smd']:.6f} | {g_s['smd_stabilized_iptw'].abs().max():.4f} |"
            )
    md1.extend([
        "",
        "## Part B. Arm-Level Baseline Clinical Characteristics Before and After Unclipped Overlap Weighting",
        "",
        "| Trial | Continent | Covariate | Missing (%) | Candidate Unw | Comparator Unw | Candidate OW | Comparator OW | VR (OW) | Unw SMD | OW SMD |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for _, r in t1_df.iterrows():
        if r["Is_Proportion"]:
            cu = f"{r['Treated_Unweighted_Mean']*100:.1f}%"
            au = f"{r['Comparator_Unweighted_Mean']*100:.1f}%"
            cw = f"{r['Treated_OW_Mean']*100:.1f}%"
            aw = f"{r['Comparator_OW_Mean']*100:.1f}%"
            vr = "—"
        else:
            cu = f"{r['Treated_Unweighted_Mean']:.2f} ({r['Treated_Unweighted_SD']:.2f})"
            au = f"{r['Comparator_Unweighted_Mean']:.2f} ({r['Comparator_Unweighted_SD']:.2f})"
            cw = f"{r['Treated_OW_Mean']:.2f}"
            aw = f"{r['Comparator_OW_Mean']:.2f}"
            vr = f"{r['Variance_Ratio_OW']:.2f}" if pd.notna(r["Variance_Ratio_OW"]) else "—"
        md1.append(
            f"| {r['Trial'].split(':')[0]} | {r['Continent_Cohort'].split('(')[0].strip()} | {r['Covariate']} | "
            f"{r['Missing_pct']:.1f}% | {cu} | {au} | {cw} | {aw} | {vr} | {r['Unweighted_SMD']:+.3f} | {r['Overlap_Weighted_SMD']:+.6f} |"
        )
    md1.extend([
        "",
        "*Note: Continuous covariates are reported as mean (SD) before weighting and overlap-weighted mean with weighted variance ratio VR (OW) after weighting; binary covariates are percentages. Missing continuous labs/APACHE IV were imputed at the cohort median paired with explicit missingness indicator covariates in logistic propensity-score estimation (with missingness-indicator post-weighting |SMD| = 0.000000 in all strata). Trial 3 (statin falsification) uses 11-14 general critical-care covariates (excluding neurologic ICU diagnosis, which is non-indication for oral statins, and omitting IMV in INSPIRE where ventilation is not tabulated). Full 24-hour landmark refit SMDs and ESS are reported in `Table2D_Landmark24h_CohortSpecific_and_Balance.csv` and `TableS5B_ESS_and_HigherMoment_Balance_18Strata.csv`.*",
    ])
    (TBL_DIR / "Table1_Baseline_Characteristics_3Continents.md").write_text("\n".join(md1), encoding="utf-8")

    # Render clean Table 2 Markdown (Primary ITT + Full KDIGO + Competing Risk + 24h Landmark with HKSJ & uniform E-values!)
    md2 = [
        "# Table 2. Three-Continent Target Trial Emulation Random-Effects Meta-Analysis (Primary Time-Zero ITT, Full KDIGO, Competing-Risk, Hospital-Clustered, and 24-Hour Landmark)",
        "",
        "## Part A. Primary Time-Zero First-Drug ITT Analysis (North America + Europe + Asia)",
        "",
        "| Trial (CellGemma Regime) | Endpoint | k | Candidate Events/N | Comparator Events/N | Pooled DL RE OR (95% CI) | DL P | HKSJ 95% CI (P) | Cluster-SE P | I^2 (%) | E-val Point / CI (Rule; sqrt(OR)) |",
        "|---|---|---:|---:|---:|---|---:|---|---:|---:|---|",
    ]
    for _, r in meta_df.iterrows():
        excl = f" (excl {r['excluded_sparse_cohorts']})" if str(r["excluded_sparse_cohorts"]) not in ("None", "nan", "") else ""
        rule_lbl = "sqrt" if bool(r["e_value_common_sqrt"]) else "rare"
        ev_str = f"{r['e_value_point']:.2f} / {r['e_value_ci']:.2f} ({rule_lbl}; sqrt {r['e_value_sqrt_point']:.2f}/{r['e_value_sqrt_ci']:.2f})"
        md2.append(
            f"| {r['trial_id'].split('_')[0]} ({r['regime'].split(':')[0]}) | {r['endpoint_label']} | {int(r['k_cohorts'])}{excl} | "
            f"{int(r['total_events_treated']):,}/{int(r['total_treated_n']):,} | {int(r['total_events_comparator']):,}/{int(r['total_comparator_n']):,} | "
            f"**{r['pooled_RE_effect']:.3f}** ({r['pooled_RE_CI95_lo']:.3f}–{r['pooled_RE_CI95_hi']:.3f}) | {r['pooled_RE_p']:.4f} | "
            f"{r['pooled_HKSJ_CI95_lo']:.3f}–{r['pooled_HKSJ_CI95_hi']:.3f} ({r['pooled_HKSJ_p']:.4f}) | "
            f"{r['cluster_pooled_RE_p']:.4f} | {r['I2_pct']:.1f}% | {ev_str} |"
        )
    md2.extend([
        "",
        "## Part B. Strict 24-Hour Landmark Immortal-Time-Free Sensitivity (Propensity Scores Refit Inside Each Landmark Cohort)",
        "",
        "| Trial | 24h Landmark Endpoint | k | Candidate Events/N | Comparator Events/N | Pooled DL RE OR (95% CI) | DL P | HKSJ 95% CI (P) | Cluster-SE P | I^2 (%) | E-val Point / CI (Rule; sqrt(OR)) |",
        "|---|---|---:|---:|---:|---|---:|---|---:|---:|---|",
    ])
    for _, r in lm_meta_df.iterrows():
        excl = f" (excl {r['excluded_sparse_cohorts']})" if str(r["excluded_sparse_cohorts"]) not in ("None", "nan", "") else ""
        rule_lbl = "sqrt" if bool(r["e_value_common_sqrt"]) else "rare"
        ev_str = f"{r['e_value_point']:.2f} / {r['e_value_ci']:.2f} ({rule_lbl}; sqrt {r['e_value_sqrt_point']:.2f}/{r['e_value_sqrt_ci']:.2f})"
        md2.append(
            f"| {r['trial_id'].split('_')[0]} | {r['endpoint_label']} | {int(r['k_cohorts'])}{excl} | "
            f"{int(r['total_events_treated']):,}/{int(r['total_treated_n']):,} | {int(r['total_events_comparator']):,}/{int(r['total_comparator_n']):,} | "
            f"**{r['pooled_RE_effect']:.3f}** ({r['pooled_RE_CI95_lo']:.3f}–{r['pooled_RE_CI95_hi']:.3f}) | {r['pooled_RE_p']:.4f} | "
            f"{r['pooled_HKSJ_CI95_lo']:.3f}–{r['pooled_HKSJ_CI95_hi']:.3f} ({r['pooled_HKSJ_p']:.4f}) | "
            f"{r['cluster_pooled_RE_p']:.4f} | {r['I2_pct']:.1f}% | {ev_str} |"
        )
    md2.extend([
        "",
        "*Note: DL RE = DerSimonian-Laird random-effects meta-analysis; HKSJ = REML + Hartung-Knapp-Sidik-Jonkman small-sample t-distribution 95% CI (df = k - 1); Cluster-SE P incorporates 208-hospital Liang-Zeger CR1 cluster-robust sandwich SEs in `eICU-CRD`. Uniform VanderWeele E-value rule across all trials and endpoints: common-outcome `sqrt(OR)` conversion is triggered strictly when pooled total or pooled arm incidence exceeds 15%; conservative `sqrt(OR)` E-values are also shown explicitly for every row. `MAKE30` = Major Adverse Kidney Events within 30 days (all-cause death within 30 days [hospital mortality in `eICU-CRD`], new renal replacement therapy, or last recorded serum creatinine >= 2.0x baseline). Full KDIGO (`SCr + UO + RRT`) is restricted to `k = 2` US+EU cohorts where hourly urine output is charted.*",
    ])
    (TBL_DIR / "Table2_ThreeContinent_TTE_MetaAnalysis.md").write_text("\n".join(md2), encoding="utf-8")

    # Export consolidated Table S5 (comparator splits, subgroups + interaction P, cross-trial interaction tests)
    s5_df = pd.DataFrame(comp_rows + sg_rows + x_rows)
    s5_df.to_csv(TBL_DIR / "TableS5_Trial1_Comparator_Subgroups_and_RigorousSensitivities.csv", index=False, encoding="utf-8-sig")


def main() -> None:
    t1_map = load_trial_parquets("trial1_levetiracetam_vs_comparatoraed")
    t2_map = load_trial_parquets("trial2_propofol_vs_etomidate")

    # 1. Exact Trial 1 comparator drug composition breakdown + eICU HICL imputation rate
    comp_breakdown: dict[str, Any] = {}
    for cid, df in t1_map.items():
        cmp_df = df[df["arm_treated"] == 0]
        n_c = len(cmp_df)
        entry: dict[str, Any] = {
            "n_comparator": int(n_c),
            "valproate_n": int(cmp_df["cmp_valproate"].sum()),
            "valproate_pct": round(float(cmp_df["cmp_valproate"].mean() * 100.0), 1),
            "carbamazepine_n": int(cmp_df["cmp_carbamazepine"].sum()),
            "carbamazepine_pct": round(float(cmp_df["cmp_carbamazepine"].mean() * 100.0), 1),
            "phenytoin_fosphenytoin_n": int(cmp_df["cmp_phenytoin"].sum()),
            "phenytoin_fosphenytoin_pct": round(float(cmp_df["cmp_phenytoin"].mean() * 100.0), 1),
            "lamotrigine_n": int(cmp_df["cmp_lamotrigine"].sum()),
            "lamotrigine_pct": round(float(cmp_df["cmp_lamotrigine"].mean() * 100.0), 1),
        }
        if "hicl_only_imputed" in df.columns:
            entry["eicu_hicl_only_lev_pct"] = round(float(df.loc[df["arm_treated"] == 1, "hicl_only_imputed"].mean() * 100.0), 2)
            entry["eicu_hicl_only_cmp_pct"] = round(float(df.loc[df["arm_treated"] == 0, "hicl_only_imputed"].mean() * 100.0), 2)
        comp_breakdown[cid] = entry
    if "hicl_only_imputed" in t2_map["eICU_NorthAmerica"].columns:
        t2e = t2_map["eICU_NorthAmerica"]
        comp_breakdown["Trial2_eICU_HICL"] = {
            "eicu_hicl_only_propofol_pct": round(float(t2e.loc[t2e["arm_treated"] == 1, "hicl_only_imputed"].mean() * 100.0), 2),
            "eicu_hicl_only_etomidate_pct": round(float(t2e.loc[t2e["arm_treated"] == 0, "hicl_only_imputed"].mean() * 100.0), 2),
        }

    # 2. Comparator-specific sensitivities + Non-NULL HICL sensitivity (ITT & 24h Landmark)
    comp_specs = [
        ("T1_Phenytoin_Excluded", lambda d: (d["arm_treated"] == 1) | (d["cmp_phenytoin"] == 0)),
        ("T1_Strict_RegimeIV_Valp_or_CBZ_Only", lambda d: (d["arm_treated"] == 1) | (((d["cmp_valproate"] == 1) | (d["cmp_carbamazepine"] == 1)) & (d["cmp_phenytoin"] == 0) & (d["cmp_lamotrigine"] == 0))),
        ("T1_Pairwise_vs_Valproate_Only", lambda d: (d["arm_treated"] == 1) | ((d["cmp_valproate"] == 1) & (d["cmp_phenytoin"] == 0) & (d["cmp_carbamazepine"] == 0) & (d["cmp_lamotrigine"] == 0))),
        ("T1_Pairwise_vs_Phenytoin_Only", lambda d: (d["arm_treated"] == 1) | (d["cmp_phenytoin"] == 1)),
        ("T1_eICU_NonNULL_DrugName_Only", lambda d: (d.get("hicl_only_imputed", pd.Series(0, index=d.index)) == 0)),
    ]
    comp_rows = []
    for label, mfn in comp_specs:
        for design, ep, lm_req in [
            ("TimeZero_ITT", "severe_sa_aki_7d_scr", False),
            ("Landmark_24h", "landmark24_severe_aki_scr", True),
        ]:
            def _f(d, _m=mfn, _lm=lm_req):
                base_m = _m(d)
                return (base_m & (d["eligible_landmark_24h"] == 1)) if _lm else base_m

            res, _ = pool_subset_across_cohorts(t1_map, _f, ep, refit_ps=True)
            if res:
                comp_rows.append({"category": "Trial1_Comparator_Sensitivity", "analysis": f"{label}_{design}", "endpoint": ep, **res})

    # 3. Trial 1 Prespecified Clinical Subgroups with formal interaction P-values (ITT & 24h Landmark)
    sg_pairs = [
        ("Neurologic_Indication", "Neurologic / Neurosurgical ICU", lambda d: d["neuro_icu_dx"] == 1, "Non-Neurologic Sepsis", lambda d: d["neuro_icu_dx"] == 0),
        ("Vasopressor_Shock", "Vasopressor Shock", lambda d: d["vasopressor_base"] == 1, "No Baseline Vasopressor", lambda d: d["vasopressor_base"] == 0),
        ("ICU_Type", "Surgical ICU", lambda d: d["surgical_icu"] == 1, "Medical ICU", lambda d: d["surgical_icu"] == 0),
        ("Age_Group", "Age >= 65 yr", lambda d: d["age"] >= 65, "Age < 65 yr", lambda d: d["age"] < 65),
        ("Baseline_SCr", "Baseline SCr >= 1.0 mg/dL", lambda d: d["cr_baseline"] >= 1.0, "Baseline SCr < 1.0 mg/dL", lambda d: d["cr_baseline"] < 1.0),
    ]
    sg_rows = []
    for domain, lbl_a, fn_a, lbl_b, fn_b in sg_pairs:
        for design, ep, lm_req in [
            ("TimeZero_ITT", "severe_sa_aki_7d_scr", False),
            ("Landmark_24h", "landmark24_severe_aki_scr", True),
        ]:
            fa = (lambda d, _f=fn_a: _f(d) & (d["eligible_landmark_24h"] == 1)) if lm_req else fn_a
            fb = (lambda d, _f=fn_b: _f(d) & (d["eligible_landmark_24h"] == 1)) if lm_req else fn_b
            ra, _ = pool_subset_across_cohorts(t1_map, fa, ep, refit_ps=False)
            rb, _ = pool_subset_across_cohorts(t1_map, fb, ep, refit_ps=False)
            p_int = np.nan
            if ra and rb:
                diff = ra["pooled_RE_log_or"] - rb["pooled_RE_log_or"]
                se_d = np.sqrt(ra["pooled_RE_se"] ** 2 + rb["pooled_RE_se"] ** 2)
                p_int = round(float(2.0 * stats.norm.sf(abs(diff / max(1e-9, se_d)))), 4)
            if ra:
                sg_rows.append({"category": f"Trial1_Subgroup_{design}", "analysis": f"{domain}: {lbl_a}", "endpoint": ep, "p_interaction": p_int, **ra})
            if rb:
                sg_rows.append({"category": f"Trial1_Subgroup_{design}", "analysis": f"{domain}: {lbl_b}", "endpoint": ep, "p_interaction": p_int, **rb})

    # Also include Trial 3 MAKE30 subgroup backing summary (Fig. 5c transparency, fixes R1-m3/R3-M4)
    t3_sg = pd.read_csv(OUT_DIR / "tte_subgroup_effects.csv")
    for sg_lbl, grp in t3_sg.groupby("subgroup"):
        v = grp[grp["log_or"].notna() & (grp["se_log_or"] > 0)]
        if len(v):
            m = ce.random_effects_meta(v["log_or"].tolist(), v["se_log_or"].tolist(), common_outcome=True)
            sg_rows.append({
                "category": "Trial3_MAKE30_Subgroup_Backing",
                "analysis": str(sg_lbl),
                "endpoint": "make30",
                "k_cohorts": m["k_cohorts"],
                "cohorts_used": ";".join(v["cohort"].tolist()),
                "n_candidate": int(v["n_sim"].sum()),
                "events_candidate": int(v["events_sim"].sum()),
                "n_comparator": int(v["n_cmp"].sum()),
                "events_comparator": int(v["events_cmp"].sum()),
                "pooled_RE_log_or": m["pooled_RE_log_or"],
                "pooled_RE_se": m["pooled_RE_se"],
                "pooled_RE_OR": m["pooled_RE_effect"],
                "CI95_lo": m["pooled_RE_CI95_lo"],
                "CI95_hi": m["pooled_RE_CI95_hi"],
                "p_value": m["pooled_RE_p"],
                "I2_pct": m["I2_pct"],
            })

    # 4. Formal Cross-Trial Interaction Wald Tests (fixes R1-M1)
    meta_itt = pd.read_csv(OUT_DIR / "unified_3trial_meta_analysis.csv").set_index(["trial_id", "endpoint"])
    meta_lm = pd.read_csv(OUT_DIR / "unified_3trial_landmark24_meta.csv").set_index(["trial_id", "endpoint"])
    x_rows = []
    for tag, mdf, ep_aki in [
        ("TimeZero_ITT", meta_itt, "severe_sa_aki_7d_scr"),
        ("Landmark_24h", meta_lm, "landmark24_severe_aki_scr"),
    ]:
        suf = "_Landmark24h" if tag == "Landmark_24h" else ""
        t1k = f"Trial1_Levetiracetam_vs_ComparatorAED{suf}"
        t2k = f"Trial2_Propofol_vs_Etomidate{suf}"
        t3k = f"Trial3_Simvastatin_vs_Atorvastatin_Falsification{suf}"
        for cname, k1, k2, ep in [
            ("Trial1_vs_Trial2_SevereAKI", t1k, t2k, ep_aki),
            ("Trial1_vs_Trial3_SevereAKI", t1k, t3k, ep_aki),
            ("Trial2_vs_Trial1_Death30d", t2k, t1k, "death_30d"),
            ("Trial2_vs_Trial3_Death30d", t2k, t3k, "death_30d"),
        ]:
            r1, r2 = mdf.loc[(k1, ep)], mdf.loc[(k2, ep)]
            d = float(r1["pooled_RE_log_or"] - r2["pooled_RE_log_or"])
            se = float(np.sqrt(r1["pooled_RE_se"] ** 2 + r2["pooled_RE_se"] ** 2))
            z = d / max(1e-9, se)
            pv = float(2.0 * stats.norm.sf(abs(z)))
            x_rows.append({
                "category": f"CrossTrial_Interaction_{tag}",
                "analysis": cname,
                "endpoint": ep,
                "pooled_RE_log_or": round(d, 4),
                "pooled_RE_se": round(se, 4),
                "pooled_RE_OR": round(float(np.exp(d)), 4),
                "p_interaction": round(pv, 4),
            })

    # 5. Observed ICU Levetiracetam dosing/route/duration profile (fixes R3-M1)
    dosing = audit_levetiracetam_dosing(t1_map)

    # 6. Rebuild clean harmonized publication tables
    rebuild_publication_tables(comp_rows, sg_rows, x_rows)

    summary = {
        "trial1_comparator_breakdown_and_hicl": comp_breakdown,
        "trial1_levetiracetam_dosing_profile": dosing,
        "trial1_comparator_sensitivities": comp_rows,
        "trial1_and_trial3_subgroups": sg_rows,
        "cross_trial_interaction_tests": x_rows,
    }
    (OUT_DIR / "round2_tte_deep_sensitivity_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("=== TRIAL 1 COMPARATOR BREAKDOWN & HICL ===")
    print(json.dumps(comp_breakdown, indent=2))
    print("\n=== TRIAL 1 LEVETIRACETAM ICU DOSING PROFILE ===")
    print(json.dumps(dosing, indent=2))
    print("\n=== TRIAL 1 COMPARATOR SENSITIVITIES ===")
    print(pd.DataFrame(comp_rows)[["analysis", "k_cohorts", "n_candidate", "events_candidate", "n_comparator", "events_comparator", "pooled_RE_OR", "CI95_lo", "CI95_hi", "p_value", "cluster_p"]].to_string(index=False))
    print("\n=== TRIAL 1 CLINICAL SUBGROUPS & INTERACTION P ===")
    print(pd.DataFrame([r for r in sg_rows if "Trial1_" in r["category"]])[["category", "analysis", "n_candidate", "events_candidate", "n_comparator", "events_comparator", "pooled_RE_OR", "CI95_lo", "CI95_hi", "p_value", "p_interaction"]].to_string(index=False))
    print("\n=== FORMAL CROSS-TRIAL INTERACTION TESTS ===")
    print(pd.DataFrame(x_rows)[["category", "analysis", "pooled_RE_OR", "p_interaction"]].to_string(index=False))


if __name__ == "__main__":
    main()
