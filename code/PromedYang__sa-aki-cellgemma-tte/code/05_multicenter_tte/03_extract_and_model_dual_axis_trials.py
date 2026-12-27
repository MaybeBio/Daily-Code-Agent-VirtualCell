"""
Stage 4C (Revised): Unified Three-Continent Active-Comparator Target Trial Emulation
Implements strict Time-Zero First-Drug Intention-To-Treat (ITT) assignment across
North America (`eICU-CRD`), Europe (`AmsterdamUMCdb`), and Asia (`INSPIRE`):
  - Trial 1 (Dual-Axis Positive Candidate):
      Levetiracetam vs Conventional Non-Levetiracetam Antiepileptics
      (Valproate, Carbamazepine, Phenytoin/Fosphenytoin, Lamotrigine)
      + Neuro-ICU/neurosurgical indication & liver-disease propensity adjustment
      + Strict 24h Landmark immortal-time-free sensitivity
  - Trial 2 (Immune-Dominant vs Endothelial-Toxic ICU Sedation Comparator):
      Propofol vs Etomidate (strict Time-Zero first-drug ITT eliminating post-time-zero
      switcher selection bias, with unclipped exact propensity score overlap weights)
      + Strict 24h Landmark immortal-time-free sensitivity
  - Trial 3 (Pre-Specified Single-Axis Falsification Control):
      Simvastatin vs Atorvastatin (baseline SCr < 2.0 mg/dL incident cohort)
      + Strict 24h Landmark sensitivity

Outputs:
  - unified_3trial_cohort_effects.csv (primary Time-Zero ITT)
  - unified_3trial_meta_analysis.csv (with common-outcome sqrt(OR) E_point & E_CI)
  - unified_3trial_smd_balance.csv (full clinical Table 1 unweighted/weighted means, SDs, missingness, SMDs)
  - unified_3trial_landmark24_meta.csv (24h immortal-time-free landmark sensitivity for Trials 1-3)
  - unified_3trial_patient_reconciliation.json (exact unique ICU stays vs trial enrollments)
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

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
COHORT_DIR = PROJECT_ROOT / "05_multicenter_tte" / "cohorts"
OUT_DIR = PROJECT_ROOT / "05_multicenter_tte" / "outputs"

EICU_DIR = Path(os.environ.get("SA_AKI_EICU_DIR", PROJECT_ROOT / "data_controlled" / "eicu")).as_posix()
AUMC_DIR = Path(os.environ.get("SA_AKI_AMSTERDAM_DIR", PROJECT_ROOT / "data_controlled" / "amsterdamUMCdb")).as_posix()
INSP_DIR = Path(os.environ.get("SA_AKI_INSPIRE_DIR", PROJECT_ROOT / "data_controlled" / "inspire")).as_posix()

_spec = importlib.util.spec_from_file_location(
    "causal_engine", PROJECT_ROOT / "05_multicenter_tte" / "02_run_tte_causal_models.py"
)
ce = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(ce)


def get_duckdb() -> duckdb.DuckDBPyConnection:
    con = duckdb.connect()
    _duck_tmp = Path(os.environ.get("SA_AKI_DUCKDB_TMP", PROJECT_ROOT / ".cache" / "duckdb_tmp")); _duck_tmp.mkdir(parents=True, exist_ok=True); con.execute(f"SET memory_limit='4.0GB'; SET threads=6; SET temp_directory='{_duck_tmp.as_posix()}';")
    return con


def extract_eicu_pair_itt(
    con: duckdb.DuckDBPyConnection,
    trial_id: str,
    a_regex: str,
    a_hicls: str,
    b_regex: str,
    b_hicls: str,
    include_infusion: bool = False,
) -> pd.DataFrame:
    inf_union = ""
    if include_infusion:
        inf_union = f"""
        UNION ALL
        SELECT
            i.patientunitstayid,
            CASE
                WHEN regexp_matches(lower(coalesce(i.drugname,'')), '{a_regex}') THEN 'arm_A'
                WHEN regexp_matches(lower(coalesce(i.drugname,'')), '{b_regex}') THEN 'arm_B'
                ELSE NULL
            END AS arm_lbl,
            0 AS is_hicl_only,
            0 AS is_valp, 0 AS is_cbz, 0 AS is_pht, 0 AS is_ltg,
            i.infusionoffset AS start_min
        FROM read_csv_auto('{EICU_DIR}/infusionDrug.csv.gz', ignore_errors=true) i
        JOIN sepsis_stays s ON i.patientunitstayid = s.patientunitstayid
        WHERE i.infusionoffset BETWEEN -1440 AND 2880
        """

    df = con.execute(f"""
    WITH adult_first_stays AS (
        SELECT
            patientunitstayid, uniquepid, hospitalid,
            CASE WHEN trim(age) = '> 89' THEN 90.0 ELSE TRY_CAST(age AS DOUBLE) END AS age,
            CASE WHEN lower(gender) = 'male' THEN 1.0 ELSE 0.0 END AS male,
            CASE WHEN admissionweight BETWEEN 30 AND 250 THEN admissionweight ELSE 78.0 END AS weight_kg,
            CASE WHEN lower(unittype) SIMILAR TO '.*(surg|csicu|cticu).*' THEN 1.0 ELSE 0.0 END AS surgical_icu,
            CASE WHEN lower(unittype) LIKE '%neuro%' THEN 1.0 ELSE 0.0 END AS neuro_unit,
            unitdischargeoffset, hospitaldischargeoffset,
            CASE WHEN upper(coalesce(hospitaldischargestatus, unitdischargestatus, '')) = 'EXPIRED' THEN 1 ELSE 0 END AS hosp_expired,
            ROW_NUMBER() OVER (PARTITION BY coalesce(uniquepid, CAST(patientunitstayid AS VARCHAR)) ORDER BY hospitaladmitoffset DESC, patientunitstayid ASC) AS rn
        FROM read_csv_auto('{EICU_DIR}/patient.csv.gz', ignore_errors=true)
        WHERE coalesce(unitdischargeoffset, 0) >= 720
    ),
    eligible_patients AS (SELECT * FROM adult_first_stays WHERE rn = 1 AND age >= 18.0),
    sepsis_stays AS (
        SELECT DISTINCT patientunitstayid FROM read_csv_auto('{EICU_DIR}/admissionDx.csv.gz', ignore_errors=true)
        WHERE lower(admitdxpath) LIKE '%sepsis%' OR lower(admitdxname) LIKE '%sepsis%' OR lower(admitdxname) LIKE '%septic%' OR lower(admitdxpath) LIKE '%infection%'
        UNION
        SELECT DISTINCT patientunitstayid FROM read_csv_auto('{EICU_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE diagnosisoffset <= 1440
          AND (lower(diagnosisstring) LIKE '%sepsis%' OR lower(diagnosisstring) LIKE '%septic%' OR lower(diagnosisstring) LIKE '%infectious%' OR lower(diagnosisstring) LIKE '%pneumonia%' OR lower(diagnosisstring) LIKE '%bacteremia%' OR lower(diagnosisstring) LIKE '%pyelonephritis%' OR lower(diagnosisstring) LIKE '%peritonitis%')
    ),
    neuro_dx AS (
        SELECT DISTINCT patientunitstayid FROM read_csv_auto('{EICU_DIR}/admissionDx.csv.gz', ignore_errors=true)
        WHERE regexp_matches(lower(coalesce(admitdxpath,'') || ' ' || coalesce(admitdxname,'')), 'neuro|seizure|epilep|stroke|cva|hemorrhage|subarachnoid|subdural|craniotom|brain|meningit|encephal')
        UNION
        SELECT DISTINCT patientunitstayid FROM read_csv_auto('{EICU_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE diagnosisoffset <= 1440 AND regexp_matches(lower(coalesce(diagnosisstring,'')), 'neuro|seizure|epilep|stroke|cva|hemorrhage|subarachnoid|subdural|craniotom|brain|meningit|encephal')
    ),
    liver_dx AS (
        SELECT DISTINCT patientunitstayid FROM read_csv_auto('{EICU_DIR}/pastHistory.csv.gz', ignore_errors=true)
        WHERE regexp_matches(lower(coalesce(pasthistorypath,'')), 'cirrhosis|hepatic failure|liver failure')
        UNION
        SELECT DISTINCT patientunitstayid FROM read_csv_auto('{EICU_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE diagnosisoffset <= 1440 AND regexp_matches(lower(coalesce(diagnosisstring,'')), 'cirrhosis|hepatic failure|liver failure')
    ),
    drug_orders AS (
        SELECT
            m.patientunitstayid,
            CASE
                WHEN m.drughiclseqno IN ({a_hicls}) OR regexp_matches(lower(coalesce(m.drugname,'')), '{a_regex}') THEN 'arm_A'
                WHEN m.drughiclseqno IN ({b_hicls}) OR regexp_matches(lower(coalesce(m.drugname,'')), '{b_regex}') THEN 'arm_B'
                ELSE NULL
            END AS arm_lbl,
            CASE
                WHEN (m.drughiclseqno IN ({a_hicls}) AND NOT regexp_matches(lower(coalesce(m.drugname,'')), '{a_regex}'))
                  OR (m.drughiclseqno IN ({b_hicls}) AND NOT regexp_matches(lower(coalesce(m.drugname,'')), '{b_regex}'))
                THEN 1 ELSE 0
            END AS is_hicl_only,
            CASE WHEN m.drughiclseqno IN (1882,1883) OR regexp_matches(lower(coalesce(m.drugname,'')), 'valproic|valproate|depakote|depakene') THEN 1 ELSE 0 END AS is_valp,
            CASE WHEN m.drughiclseqno IN (1893) OR regexp_matches(lower(coalesce(m.drugname,'')), 'carbamazepine|tegretol') THEN 1 ELSE 0 END AS is_cbz,
            CASE WHEN m.drughiclseqno IN (1877,1878,1879,11679) OR regexp_matches(lower(coalesce(m.drugname,'')), 'phenytoin|dilantin|fosphenytoin|cerebyx') THEN 1 ELSE 0 END AS is_pht,
            CASE WHEN m.drughiclseqno IN (7378) OR regexp_matches(lower(coalesce(m.drugname,'')), 'lamotrigine|lamictal') THEN 1 ELSE 0 END AS is_ltg,
            m.drugstartoffset AS start_min
        FROM read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true) m
        JOIN sepsis_stays s ON m.patientunitstayid = s.patientunitstayid
        WHERE coalesce(m.drugordercancelled, false) = false
          AND m.drugstartoffset BETWEEN -1440 AND 2880
        {inf_union}
    ),
    first_times AS (
        SELECT
            patientunitstayid,
            MIN(CASE WHEN arm_lbl = 'arm_A' THEN start_min ELSE NULL END) AS t_first_A,
            MIN(CASE WHEN arm_lbl = 'arm_B' THEN start_min ELSE NULL END) AS t_first_B,
            MIN(CASE WHEN arm_lbl = 'arm_A' THEN is_hicl_only ELSE NULL END) AS hicl_only_A,
            MIN(CASE WHEN arm_lbl = 'arm_B' THEN is_hicl_only ELSE NULL END) AS hicl_only_B,
            MAX(is_valp) AS cmp_valproate,
            MAX(is_cbz) AS cmp_carbamazepine,
            MAX(is_pht) AS cmp_phenytoin,
            MAX(is_ltg) AS cmp_lamotrigine
        FROM drug_orders
        WHERE arm_lbl IS NOT NULL
        GROUP BY 1
    ),
    itt_assign AS (
        -- Strict Time-Zero First-Drug ITT assignment (excludes only simultaneous exact-minute ties)
        SELECT
            patientunitstayid,
            CASE
                WHEN t_first_A IS NOT NULL AND (t_first_B IS NULL OR t_first_A < t_first_B) THEN 'arm_A'
                WHEN t_first_B IS NOT NULL AND (t_first_A IS NULL OR t_first_B < t_first_A) THEN 'arm_B'
                ELSE NULL
            END AS arm_lbl,
            CASE
                WHEN t_first_A IS NOT NULL AND (t_first_B IS NULL OR t_first_A < t_first_B) THEN t_first_A
                WHEN t_first_B IS NOT NULL AND (t_first_A IS NULL OR t_first_B < t_first_A) THEN t_first_B
                ELSE NULL
            END AS t_first_min,
            CASE
                WHEN t_first_A IS NOT NULL AND (t_first_B IS NULL OR t_first_A < t_first_B) THEN coalesce(hicl_only_A, 0)
                WHEN t_first_B IS NOT NULL AND (t_first_A IS NULL OR t_first_B < t_first_A) THEN coalesce(hicl_only_B, 0)
                ELSE 0
            END AS hicl_only_imputed,
            cmp_valproate, cmp_carbamazepine, cmp_phenytoin, cmp_lamotrigine,
            CASE WHEN t_first_A IS NOT NULL AND t_first_B IS NOT NULL THEN 0 ELSE 1 END AS monotherapy_no_switch
        FROM first_times
    ),
    esrd_excl AS (
        SELECT DISTINCT patientunitstayid FROM read_csv_auto('{EICU_DIR}/treatment.csv.gz', ignore_errors=true) WHERE lower(treatmentstring) LIKE '%chronic renal failure%'
        UNION
        SELECT DISTINCT patientunitstayid FROM read_csv_auto('{EICU_DIR}/pastHistory.csv.gz', ignore_errors=true) WHERE lower(pasthistorypath) SIMILAR TO '.*(renal failure|dialysis).*'
    ),
    core AS (
        SELECT p.*, ia.arm_lbl, ia.t_first_min, GREATEST(0, ia.t_first_min) AS t_fup_min,
               ia.monotherapy_no_switch, ia.hicl_only_imputed,
               ia.cmp_valproate, ia.cmp_carbamazepine, ia.cmp_phenytoin, ia.cmp_lamotrigine
        FROM eligible_patients p
        JOIN itt_assign ia ON p.patientunitstayid = ia.patientunitstayid
        LEFT JOIN esrd_excl ex ON p.patientunitstayid = ex.patientunitstayid
        WHERE ia.arm_lbl IS NOT NULL
          AND ex.patientunitstayid IS NULL
          AND p.unitdischargeoffset > GREATEST(0, ia.t_first_min)
    ),
    ap AS (
        SELECT patientunitstayid, max(CASE WHEN apachescore > 0 THEN apachescore ELSE NULL END) AS apache_iv
        FROM read_csv_auto('{EICU_DIR}/apachePatientResult.csv.gz', ignore_errors=true) GROUP BY 1
    ),
    comed AS (
        SELECT c.patientunitstayid,
            MAX(CASE WHEN lower(coalesce(m.drugname,'')) SIMILAR TO '.*(norepinephrine|levophed|epinephrine|dopamine|vasopressin|phenylephrine).*' OR m.drughiclseqno IN (37410,36346,2051,37407,39089,36437,2050,2060,2059,38884,38883,2839,37028,35517,2087) THEN 1.0 ELSE 0.0 END) AS vasopressor_base,
            MAX(CASE WHEN lower(coalesce(m.drugname,'')) SIMILAR TO '.*(vancomycin|vancocin|gentamicin|tobramycin|amikacin).*' THEN 1.0 ELSE 0.0 END) AS nephrotoxin_base,
            MAX(CASE WHEN lower(coalesce(m.drugname,'')) SIMILAR TO '.*(furosemide|lasix|bumetanide|bumex).*' THEN 1.0 ELSE 0.0 END) AS loop_diuretic_base
        FROM core c
        LEFT JOIN read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true) m
          ON c.patientunitstayid = m.patientunitstayid AND coalesce(m.drugordercancelled, false) = false AND m.drugstartoffset BETWEEN -1440 AND 1440
        GROUP BY 1
    ),
    inf_24h AS (
        SELECT c.patientunitstayid,
            MAX(CASE WHEN regexp_matches(lower(coalesce(i.drugname,'')), 'norepinephrine|epinephrine|dopamine|vasopressin|phenylephrine') THEN 1.0 ELSE 0.0 END) AS vasopressor_inf
        FROM core c
        LEFT JOIN read_csv_auto('{EICU_DIR}/infusionDrug.csv.gz', ignore_errors=true) i
          ON c.patientunitstayid = i.patientunitstayid AND i.infusionoffset BETWEEN -1440 AND 1440
        GROUP BY 1
    ),
    trt AS (
        SELECT c.patientunitstayid,
            MAX(CASE WHEN t.treatmentoffset <= 1440 AND (lower(t.treatmentstring) LIKE '%mechanical ventilation%' OR lower(t.treatmentstring) LIKE '%intubation%' OR lower(t.treatmentstring) LIKE '%endotracheal%') THEN 1.0 ELSE 0.0 END) AS mech_vent_base,
            MIN(CASE WHEN (lower(t.treatmentstring) LIKE '%dialysis%' OR lower(t.treatmentstring) LIKE '%c v v h%' OR lower(t.treatmentstring) LIKE '%ultrafiltration%' OR lower(t.treatmentstring) LIKE '%hemofiltration%') THEN t.treatmentoffset ELSE NULL END) AS first_rrt_min
        FROM core c LEFT JOIN read_csv_auto('{EICU_DIR}/treatment.csv.gz', ignore_errors=true) t ON c.patientunitstayid = t.patientunitstayid
        GROUP BY 1
    ),
    labs AS (
        SELECT c.patientunitstayid,
            MIN(CASE WHEN lower(trim(l.labname))='creatinine' AND l.labresultoffset BETWEEN -2880 AND GREATEST(360, c.t_fup_min) AND l.labresult BETWEEN 0.1 AND 15.0 THEN l.labresult ELSE NULL END) AS cr_base1,
            MIN(CASE WHEN lower(trim(l.labname))='creatinine' AND l.labresultoffset BETWEEN -2880 AND 1440 AND l.labresult BETWEEN 0.1 AND 15.0 THEN l.labresult ELSE NULL END) AS cr_base2,
            MAX(CASE WHEN lower(trim(l.labname))='creatinine' AND l.labresultoffset > c.t_fup_min AND l.labresultoffset <= c.t_fup_min + 10080 AND l.labresult BETWEEN 0.1 AND 20.0 THEN l.labresult ELSE NULL END) AS cr_peak_7d,
            MAX(CASE WHEN lower(trim(l.labname))='creatinine' AND l.labresultoffset > 1440 AND l.labresultoffset <= 11520 AND l.labresult BETWEEN 0.1 AND 20.0 THEN l.labresult ELSE NULL END) AS cr_peak_lm24_7d,
            ARG_MAX(l.labresult, CASE WHEN lower(trim(l.labname))='creatinine' AND l.labresultoffset <= 43200 AND l.labresult BETWEEN 0.1 AND 20.0 THEN l.labresultoffset ELSE NULL END) AS cr_last_30d,
            MIN(CASE WHEN lower(trim(l.labname))='platelets x 1000' AND l.labresultoffset <= 1440 THEN l.labresult ELSE NULL END) AS min_platelets_base,
            MAX(CASE WHEN lower(trim(l.labname))='total bilirubin' AND l.labresultoffset <= 1440 THEN l.labresult ELSE NULL END) AS max_bilirubin_base,
            MAX(CASE WHEN lower(trim(l.labname))='lactate' AND l.labresultoffset <= 1440 THEN l.labresult ELSE NULL END) AS max_lactate_base
        FROM core c JOIN read_csv_auto('{EICU_DIR}/lab.csv.gz', ignore_errors=true) l ON c.patientunitstayid = l.patientunitstayid
        WHERE l.labresult > 0 AND l.labresultoffset BETWEEN -2880 AND 43200
          AND lower(trim(l.labname)) IN ('creatinine','platelets x 1000','total bilirubin','lactate')
        GROUP BY 1
    ),
    uo_daily AS (
        SELECT c.patientunitstayid,
               CAST(FLOOR((io.intakeoutputoffset - c.t_fup_min) / 1440.0) AS INT) AS fup_day,
               SUM(io.cellvaluenumeric) AS uo_24h_ml
        FROM core c
        JOIN read_csv_auto('{EICU_DIR}/intakeOutput.csv.gz', ignore_errors=true) io
          ON c.patientunitstayid = io.patientunitstayid
        WHERE io.intakeoutputoffset > c.t_fup_min
          AND io.intakeoutputoffset <= c.t_fup_min + 10080
          AND lower(coalesce(io.celllabel,'')) LIKE '%urine%'
          AND io.cellvaluenumeric > 0 AND io.cellvaluenumeric < 10000
        GROUP BY 1, 2
    ),
    uo_min_agg AS (
        SELECT patientunitstayid, MIN(uo_24h_ml) AS min_daily_uo_ml_7d, COUNT(*) AS n_uo_days
        FROM uo_daily GROUP BY 1
    )
    SELECT
        c.patientunitstayid AS stay_id, c.hospitalid, c.age, c.male, c.weight_kg, c.surgical_icu,
        GREATEST(c.neuro_unit, CASE WHEN nd.patientunitstayid IS NOT NULL THEN 1.0 ELSE 0.0 END) AS neuro_icu_dx,
        CASE WHEN ld.patientunitstayid IS NOT NULL OR coalesce(lb.max_bilirubin_base, 0.0) >= 2.0 THEN 1.0 ELSE 0.0 END AS liver_disease_base,
        CASE WHEN c.arm_lbl = 'arm_A' THEN 1 ELSE 0 END AS arm_treated,
        c.monotherapy_no_switch, c.hicl_only_imputed,
        c.cmp_valproate, c.cmp_carbamazepine, c.cmp_phenytoin, c.cmp_lamotrigine,
        c.t_first_min / 60.0 AS t_first_drug_hr,
        c.unitdischargeoffset / 1440.0 AS icu_los_days,
        coalesce(c.hospitaldischargeoffset, c.unitdischargeoffset) / 1440.0 AS hosp_fup_days,
        ap.apache_iv,
        GREATEST(coalesce(cm.vasopressor_base, 0.0), coalesce(inf.vasopressor_inf, 0.0)) AS vasopressor_base,
        coalesce(tr.mech_vent_base, 0.0) AS mech_vent_base,
        coalesce(cm.nephrotoxin_base, 0.0) AS nephrotoxin_base,
        coalesce(cm.loop_diuretic_base, 0.0) AS loop_diuretic_base,
        coalesce(lb.cr_base1, lb.cr_base2) AS cr_baseline,
        coalesce(lb.cr_peak_7d, coalesce(lb.cr_base1, lb.cr_base2)) AS cr_peak_7d,
        coalesce(lb.cr_peak_lm24_7d, coalesce(lb.cr_base1, lb.cr_base2)) AS cr_peak_lm24_7d,
        coalesce(lb.cr_last_30d, lb.cr_peak_7d, coalesce(lb.cr_base1, lb.cr_base2)) AS cr_last_30d,
        lb.min_platelets_base, lb.max_bilirubin_base, lb.max_lactate_base,
        ua.min_daily_uo_ml_7d, coalesce(ua.n_uo_days, 0) AS n_uo_days,
        tr.first_rrt_min,
        CASE WHEN tr.first_rrt_min IS NOT NULL AND tr.first_rrt_min > c.t_fup_min AND tr.first_rrt_min <= c.t_fup_min + 10080 THEN 1 ELSE 0 END AS rrt_7d,
        CASE WHEN tr.first_rrt_min IS NOT NULL AND tr.first_rrt_min > 1440 AND tr.first_rrt_min <= 11520 THEN 1 ELSE 0 END AS rrt_lm24_7d,
        CASE WHEN tr.first_rrt_min IS NOT NULL AND tr.first_rrt_min > c.t_fup_min AND tr.first_rrt_min <= c.t_fup_min + 43200 THEN 1 ELSE 0 END AS rrt_30d,
        CASE WHEN c.hosp_expired = 1 AND coalesce(c.hospitaldischargeoffset, c.unitdischargeoffset) <= 10080 THEN 1 ELSE 0 END AS death_7d,
        CASE WHEN c.hosp_expired = 1 AND coalesce(c.hospitaldischargeoffset, c.unitdischargeoffset) <= 43200 THEN 1 ELSE 0 END AS death_30d
    FROM core c
    LEFT JOIN neuro_dx nd ON c.patientunitstayid = nd.patientunitstayid
    LEFT JOIN liver_dx ld ON c.patientunitstayid = ld.patientunitstayid
    LEFT JOIN ap ON c.patientunitstayid = ap.patientunitstayid
    LEFT JOIN comed cm ON c.patientunitstayid = cm.patientunitstayid
    LEFT JOIN inf_24h inf ON c.patientunitstayid = inf.patientunitstayid
    LEFT JOIN trt tr ON c.patientunitstayid = tr.patientunitstayid
    LEFT JOIN uo_min_agg ua ON c.patientunitstayid = ua.patientunitstayid
    JOIN labs lb ON c.patientunitstayid = lb.patientunitstayid
    WHERE coalesce(lb.cr_base1, lb.cr_base2) IS NOT NULL
      AND coalesce(lb.cr_base1, lb.cr_base2) < 2.0
      AND (tr.first_rrt_min IS NULL OR tr.first_rrt_min > c.t_fup_min)
    """).df()
    df["severe_sa_aki_7d_scr"] = (((df["cr_peak_7d"] / np.maximum(df["cr_baseline"], 0.2)) >= 2.0) | (df["rrt_7d"] == 1)).astype(int)
    uo_rate_24h = pd.to_numeric(df["min_daily_uo_ml_7d"], errors="coerce") / (np.maximum(df["weight_kg"].to_numpy(dtype=float), 30.0) * 24.0)
    uo_aki = ((df["n_uo_days"] >= 1) & uo_rate_24h.notna() & (uo_rate_24h < 0.5)).astype(int)
    df["severe_sa_aki_7d_full"] = ((df["severe_sa_aki_7d_scr"] == 1) | (uo_aki == 1)).astype(int)
    df["competing_aki_or_death_7d"] = ((df["severe_sa_aki_7d_scr"] == 1) | (df["death_7d"] == 1)).astype(int)
    df["stage3_or_rrt_7d"] = (((df["cr_peak_7d"] / np.maximum(df["cr_baseline"], 0.2)) >= 3.0) | (df["rrt_7d"] == 1)).astype(int)
    df["make30"] = ((df["death_30d"] == 1) | (df["rrt_30d"] == 1) | ((df["cr_last_30d"] / np.maximum(df["cr_baseline"], 0.2)) >= 2.0)).astype(int)
    alive_24h = (df["icu_los_days"] >= 1.0) & ((df["death_30d"] == 0) | (df["hosp_fup_days"] > 1.0))
    rrt_free_24h = df["first_rrt_min"].isna() | (df["first_rrt_min"] > 1440.0)
    df["eligible_landmark_24h"] = ((df["t_first_drug_hr"] <= 24.0) & alive_24h & rrt_free_24h).fillna(False).astype(int)
    df["landmark24_severe_aki_scr"] = (((df["cr_peak_lm24_7d"] / np.maximum(df["cr_baseline"], 0.2)) >= 2.0) | (df["rrt_lm24_7d"] == 1)).astype(int)
    df["landmark24_stage3_or_rrt"] = (((df["cr_peak_lm24_7d"] / np.maximum(df["cr_baseline"], 0.2)) >= 3.0) | (df["rrt_lm24_7d"] == 1)).astype(int)
    df["cohort"] = "eICU_NorthAmerica"
    df["trial_id"] = trial_id
    return df


def extract_aumc_dual_pairs_itt(con: duckdb.DuckDBPyConnection) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Extracts Trial 1 and Trial 2 under strict Time-Zero First-Drug ITT in ONE single scan of AmsterdamUMCdb."""
    stays = con.execute(f"""
    WITH first_adm AS (
        SELECT admissionid, admittedat, dischargedat, dateofdeath,
               CASE agegroup WHEN '18-39' THEN 30.0 WHEN '40-49' THEN 45.0 WHEN '50-59' THEN 55.0 WHEN '60-69' THEN 65.0 WHEN '70-79' THEN 75.0 WHEN '80+' THEN 84.0 ELSE 65.0 END AS age,
               CASE WHEN lower(coalesce(gender,''))='man' THEN 1.0 ELSE 0.0 END AS male,
               CASE weightgroup WHEN '59-' THEN 55.0 WHEN '60-69' THEN 65.0 WHEN '70-79' THEN 75.0 WHEN '80-89' THEN 85.0 WHEN '90-99' THEN 95.0 ELSE 78.0 END AS weight_kg,
               CASE WHEN lower(coalesce(specialty,'')) SIMILAR TO '.*(chir|cardiochir|neurochir|ortho|trauma|uro|gyn|vaat).*' THEN 1.0 ELSE 0.0 END AS surgical_icu,
               CASE WHEN lower(coalesce(specialty,'')) LIKE '%neuro%' THEN 1.0 ELSE 0.0 END AS neuro_icu_dx,
               CASE WHEN lower(coalesce(specialty,'')) LIKE '%lever%' THEN 1.0 ELSE 0.0 END AS liver_spec,
               coalesce(urgency, 0) AS urgent_adm,
               CASE WHEN coalesce(admissionyeargroup,'')='2010-2016' THEN 1.0 ELSE 0.0 END AS era_2010_2016
        FROM read_csv_auto('{AUMC_DIR}/admissions.csv', ignore_errors=true)
        WHERE admissioncount = 1 AND (dischargedat - admittedat) >= 43200000
    ),
    true_sepsis AS (
        SELECT DISTINCT d.admissionid
        FROM read_csv_auto('{AUMC_DIR}/drugitems.csv', ignore_errors=true) d
        JOIN first_adm a ON d.admissionid = a.admissionid
        WHERE (d.start - a.admittedat) <= 86400000
          AND lower(coalesce(d.ordercategory,'')) LIKE '%injecties antimicrob%'
          AND lower(d.item) NOT LIKE '%cefazoline%'
          AND lower(d.item) NOT LIKE '%mupirocine%'
          AND lower(d.item) NOT LIKE '%chloorhexidine%'
          AND lower(d.item) NOT LIKE '%sdd %'
    ),
    dtimes AS (
        SELECT a.admissionid,
            MIN(CASE WHEN lower(d.item) SIMILAR TO '.*(levetiracetam|keppra).*' THEN (d.start - a.admittedat) ELSE NULL END) AS t_lev_ms,
            MIN(CASE WHEN lower(d.item) SIMILAR TO '.*(valproinezuur|orfiril|carbamazepine|tegretol|lamotrigine|lamictal|fenytoine|diphantoine).*' THEN (d.start - a.admittedat) ELSE NULL END) AS t_aed_ms,
            MAX(CASE WHEN lower(d.item) SIMILAR TO '.*(valproinezuur|orfiril).*' THEN 1 ELSE 0 END) AS cmp_valproate,
            MAX(CASE WHEN lower(d.item) SIMILAR TO '.*(carbamazepine|tegretol).*' THEN 1 ELSE 0 END) AS cmp_carbamazepine,
            MAX(CASE WHEN lower(d.item) SIMILAR TO '.*(fenytoine|diphantoine).*' THEN 1 ELSE 0 END) AS cmp_phenytoin,
            MAX(CASE WHEN lower(d.item) SIMILAR TO '.*(lamotrigine|lamictal).*' THEN 1 ELSE 0 END) AS cmp_lamotrigine,
            MIN(CASE WHEN lower(d.item) SIMILAR TO '.*(propofol|diprivan).*' THEN (d.start - a.admittedat) ELSE NULL END) AS t_prop_ms,
            MIN(CASE WHEN lower(d.item) SIMILAR TO '.*(etomidaat|hypnomidate).*' THEN (d.start - a.admittedat) ELSE NULL END) AS t_etom_ms,
            MAX(CASE WHEN (d.start - a.admittedat) <= 86400000 AND lower(d.item) SIMILAR TO '.*(noradrenaline|norepinefrine|adrenaline|epinefrine|dopamine).*' THEN 1.0 ELSE 0.0 END) AS vasopressor_base,
            MAX(CASE WHEN (d.start - a.admittedat) <= 86400000 AND lower(d.item) SIMILAR TO '.*(vancomycine|gentamicine|tobramycine|amikacine).*' THEN 1.0 ELSE 0.0 END) AS nephrotoxin_base,
            MAX(CASE WHEN (d.start - a.admittedat) <= 86400000 AND lower(d.item) SIMILAR TO '.*(furosemide|lasix|bumetanide|burinex).*' THEN 1.0 ELSE 0.0 END) AS loop_diuretic_base
        FROM first_adm a
        JOIN true_sepsis s ON a.admissionid = s.admissionid
        JOIN read_csv_auto('{AUMC_DIR}/drugitems.csv', ignore_errors=true) d ON a.admissionid = d.admissionid
        WHERE (d.start - a.admittedat) BETWEEN -86400000 AND 172800000
        GROUP BY 1
    ),
    proc AS (
        SELECT admissionid,
            MAX(CASE WHEN itemid IN (9328, 10740) AND start <= 86400000 THEN 1.0 ELSE 0.0 END) AS mech_vent_base,
            MIN(CASE WHEN itemid IN (12465, 16363, 9161, 9162, 9163) THEN start ELSE NULL END) AS first_rrt_ms
        FROM read_csv_auto('{AUMC_DIR}/processitems.csv', ignore_errors=true) GROUP BY 1
    )
    SELECT a.*, dt.t_lev_ms, dt.t_aed_ms, dt.t_prop_ms, dt.t_etom_ms,
           dt.cmp_valproate, dt.cmp_carbamazepine, dt.cmp_phenytoin, dt.cmp_lamotrigine,
           dt.vasopressor_base, dt.nephrotoxin_base, dt.loop_diuretic_base,
           coalesce(p.mech_vent_base, 0.0) AS mech_vent_base,
           (p.first_rrt_ms - a.admittedat) AS rel_rrt_ms
    FROM first_adm a
    JOIN dtimes dt ON a.admissionid = dt.admissionid
    LEFT JOIN proc p ON a.admissionid = p.admissionid
    WHERE (dt.t_lev_ms IS NOT NULL OR dt.t_aed_ms IS NOT NULL OR dt.t_prop_ms IS NOT NULL OR dt.t_etom_ms IS NOT NULL)
    """).df()

    con.register("aumc_dual_itt_stays", stays[["admissionid", "admittedat"]])
    cache_pq = COHORT_DIR / "aumc_dual_trials_itt_numerics.parquet"
    if not cache_pq.exists():
        print(f"  Streaming AmsterdamUMCdb labs once for {len(stays):,} Time-Zero ITT Trial 1 & Trial 2 patients...")
        con.execute(f"""
        COPY (
            SELECT n.admissionid, n.itemid, n.value, (n.measuredat - s.admittedat) AS rel_ms
            FROM read_csv_auto('{AUMC_DIR}/numericitems.csv', ignore_errors=true, parallel=true) n
            JOIN aumc_dual_itt_stays s ON n.admissionid = s.admissionid
            WHERE n.itemid IN (6836,9941,14216, 6797,9964,10409,14252, 6813,9945, 10053)
              AND n.value IS NOT NULL
              AND (n.measuredat - s.admittedat) BETWEEN -172800000 AND 2592000000
        ) TO '{cache_pq.as_posix()}' (FORMAT PARQUET)
        """)

    uo_cache_pq = COHORT_DIR / "aumc_dual_trials_itt_uo.parquet"
    if not uo_cache_pq.exists():
        print(f"  Streaming AmsterdamUMCdb hourly urine output once for {len(stays):,} ITT Trial 1 & Trial 2 patients...")
        con.execute(f"""
        COPY (
            SELECT n.admissionid, n.itemid, n.value, (n.measuredat - s.admittedat) AS rel_ms
            FROM read_csv_auto('{AUMC_DIR}/numericitems.csv', ignore_errors=true, parallel=true) n
            JOIN aumc_dual_itt_stays s ON n.admissionid = s.admissionid
            WHERE n.itemid IN (8794, 8796, 8798, 8800, 8803)
              AND n.value IS NOT NULL AND n.value > 0 AND n.value < 10000
              AND (n.measuredat - s.admittedat) BETWEEN 43200000 AND 604800000
        ) TO '{uo_cache_pq.as_posix()}' (FORMAT PARQUET)
        """)

    labs = con.execute(f"""
    SELECT admissionid,
        MIN(CASE WHEN itemid IN (6836,9941,14216) AND rel_ms <= 86400000 AND (value/88.4) BETWEEN 0.1 AND 15.0 THEN (value/88.4) ELSE NULL END) AS cr_baseline,
        MAX(CASE WHEN itemid IN (6836,9941,14216) AND rel_ms > 43200000 AND rel_ms <= 604800000 AND (value/88.4) BETWEEN 0.1 AND 20.0 THEN (value/88.4) ELSE NULL END) AS cr_peak_7d,
        MAX(CASE WHEN itemid IN (6836,9941,14216) AND rel_ms > 86400000 AND rel_ms <= 691200000 AND (value/88.4) BETWEEN 0.1 AND 20.0 THEN (value/88.4) ELSE NULL END) AS cr_peak_lm24_7d,
        ARG_MAX(value/88.4, CASE WHEN itemid IN (6836,9941,14216) AND rel_ms <= 2592000000 AND (value/88.4) BETWEEN 0.1 AND 20.0 THEN rel_ms ELSE NULL END) AS cr_last_30d,
        MIN(CASE WHEN itemid IN (6797,9964,10409,14252) AND rel_ms <= 86400000 AND value > 0 THEN value ELSE NULL END) AS min_platelets_base,
        MAX(CASE WHEN itemid IN (6813,9945) AND rel_ms <= 86400000 AND value > 0 THEN (value/17.1) ELSE NULL END) AS max_bilirubin_base,
        MAX(CASE WHEN itemid = 10053 AND rel_ms <= 86400000 AND value BETWEEN 0.1 AND 30.0 THEN value ELSE NULL END) AS max_lactate_base
    FROM read_parquet('{cache_pq.as_posix()}')
    GROUP BY 1
    """).df()

    uo_df = con.execute(f"""
    WITH uo_d AS (
        SELECT admissionid,
               CAST(FLOOR((rel_ms - 43200000) / 86400000.0) AS INT) AS fup_day,
               SUM(value) AS uo_24h_ml
        FROM read_parquet('{uo_cache_pq.as_posix()}')
        WHERE rel_ms > 43200000 AND rel_ms <= 604800000
        GROUP BY 1, 2
    )
    SELECT admissionid, MIN(uo_24h_ml) AS min_daily_uo_ml_7d, COUNT(*) AS n_uo_days
    FROM uo_d GROUP BY 1
    """).df()

    m = pd.merge(stays, labs, on="admissionid")
    m = pd.merge(m, uo_df, on="admissionid", how="left")
    m["n_uo_days"] = m["n_uo_days"].fillna(0).astype(int)
    m = m[m["cr_baseline"].notna() & (m["cr_baseline"] < 2.0)].copy()
    m = m[m["rel_rrt_ms"].isna() | (m["rel_rrt_ms"] > 43200000)].copy()
    m["stay_id"] = m["admissionid"]
    m["liver_disease_base"] = ((m["liver_spec"] == 1.0) | (m["max_bilirubin_base"].fillna(0.0) >= 2.0)).astype(float)
    m["cr_peak_7d"] = m["cr_peak_7d"].fillna(m["cr_baseline"])
    m["cr_peak_lm24_7d"] = m["cr_peak_lm24_7d"].fillna(m["cr_baseline"])
    m["cr_last_30d"] = m["cr_last_30d"].fillna(m["cr_peak_7d"])
    m["rrt_7d"] = (m["rel_rrt_ms"].notna() & (m["rel_rrt_ms"] > 43200000) & (m["rel_rrt_ms"] <= 604800000)).astype(int)
    m["rrt_lm24_7d"] = (m["rel_rrt_ms"].notna() & (m["rel_rrt_ms"] > 86400000) & (m["rel_rrt_ms"] <= 691200000)).astype(int)
    m["rrt_30d"] = (m["rel_rrt_ms"].notna() & (m["rel_rrt_ms"] > 43200000) & (m["rel_rrt_ms"] <= 2592000000)).astype(int)
    m["death_7d"] = (m["dateofdeath"].notna() & ((m["dateofdeath"] - m["admittedat"]) > 43200000) & ((m["dateofdeath"] - m["admittedat"]) <= 604800000)).astype(int)
    m["death_30d"] = (m["dateofdeath"].notna() & ((m["dateofdeath"] - m["admittedat"]) > 43200000) & ((m["dateofdeath"] - m["admittedat"]) <= 2592000000)).astype(int)
    m["severe_sa_aki_7d_scr"] = (((m["cr_peak_7d"] / np.maximum(m["cr_baseline"], 0.2)) >= 2.0) | (m["rrt_7d"] == 1)).astype(int)
    uo_rate = pd.to_numeric(m["min_daily_uo_ml_7d"], errors="coerce") / (np.maximum(m["weight_kg"].to_numpy(dtype=float), 30.0) * 24.0)
    uo_aki = ((m["n_uo_days"] >= 1) & uo_rate.notna() & (uo_rate < 0.5)).astype(int)
    m["severe_sa_aki_7d_full"] = ((m["severe_sa_aki_7d_scr"] == 1) | (uo_aki == 1)).astype(int)
    m["competing_aki_or_death_7d"] = ((m["severe_sa_aki_7d_scr"] == 1) | (m["death_7d"] == 1)).astype(int)
    m["stage3_or_rrt_7d"] = (((m["cr_peak_7d"] / np.maximum(m["cr_baseline"], 0.2)) >= 3.0) | (m["rrt_7d"] == 1)).astype(int)
    m["make30"] = ((m["death_30d"] == 1) | (m["rrt_30d"] == 1) | ((m["cr_last_30d"] / np.maximum(m["cr_baseline"], 0.2)) >= 2.0)).astype(int)
    m["landmark24_severe_aki_scr"] = (((m["cr_peak_lm24_7d"] / np.maximum(m["cr_baseline"], 0.2)) >= 2.0) | (m["rrt_lm24_7d"] == 1)).astype(int)
    m["landmark24_stage3_or_rrt"] = (((m["cr_peak_lm24_7d"] / np.maximum(m["cr_baseline"], 0.2)) >= 3.0) | (m["rrt_lm24_7d"] == 1)).astype(int)
    alive_24h = ((m["dischargedat"] - m["admittedat"]) >= 86400000) & (m["dateofdeath"].isna() | ((m["dateofdeath"] - m["admittedat"]) > 86400000))
    rrt_free_24h = m["rel_rrt_ms"].isna() | (m["rel_rrt_ms"] > 86400000)
    m["cohort"] = "AmsterdamUMCdb_Europe"

    def _split_itt(df_in: pd.DataFrame, col_a: str, col_b: str, tid: str) -> pd.DataFrame:
        ta = df_in[col_a]
        tb = df_in[col_b]
        is_a = ta.notna() & (tb.isna() | (ta < tb))
        is_b = tb.notna() & (ta.isna() | (tb < ta))
        sub = df_in[is_a | is_b].copy()
        sub["arm_treated"] = is_a[is_a | is_b].astype(int)
        sub["monotherapy_no_switch"] = (sub[col_a].isna() | sub[col_b].isna()).astype(int)
        t_first_ms = np.where(sub["arm_treated"] == 1, sub[col_a], sub[col_b])
        sub["t_first_drug_hr"] = t_first_ms / 3600000.0
        sub["eligible_landmark_24h"] = ((sub["t_first_drug_hr"] <= 24.0) & alive_24h.loc[sub.index] & rrt_free_24h.loc[sub.index]).fillna(False).astype(int)
        sub["trial_id"] = tid
        return sub

    t1 = _split_itt(m, "t_lev_ms", "t_aed_ms", "Trial1_Levetiracetam_vs_ComparatorAED")
    t2 = _split_itt(m, "t_prop_ms", "t_etom_ms", "Trial2_Propofol_vs_Etomidate")
    return t1, t2


def extract_inspire_pair_itt(con: duckdb.DuckDBPyConnection, trial_id: str, a_regex: str, b_regex: str) -> pd.DataFrame:
    df = con.execute(f"""
    WITH first_icu AS (
        SELECT subject_id, TRY_CAST(age AS DOUBLE) AS age,
               CASE WHEN upper(coalesce(sex,''))='M' THEN 1.0 ELSE 0.0 END AS male,
               CASE WHEN TRY_CAST(weight AS DOUBLE) BETWEEN 30 AND 200 THEN TRY_CAST(weight AS DOUBLE) ELSE 65.0 END AS weight_kg,
               1.0 AS surgical_icu,
               CASE WHEN upper(coalesce(department,'')) = 'NS' THEN 1.0 ELSE 0.0 END AS neuro_dept,
               coalesce(TRY_CAST(emop AS DOUBLE), 0.0) AS urgent_adm,
               icuin_time, icuout_time, inhosp_death_time, allcause_death_time,
               ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY icuin_time ASC) AS rn
        FROM read_csv_auto('{INSP_DIR}/operations.csv.gz', ignore_errors=true)
        WHERE icuin_time IS NOT NULL AND TRY_CAST(age AS DOUBLE) >= 18.0
    ),
    stays AS (SELECT * FROM first_icu WHERE rn = 1),
    sep AS (
        SELECT DISTINCT s.subject_id FROM stays s JOIN read_csv_auto('{INSP_DIR}/medications.csv.gz', ignore_errors=true) m ON s.subject_id=m.subject_id
        WHERE (m.chart_time - s.icuin_time) BETWEEN -1440 AND 2880
          AND (coalesce(m.atc_code,'') SIMILAR TO '(J01DH|J01CR05|J01XA|J01DD|J01DE|J02A).*' OR lower(coalesce(m.drug_name,'')) SIMILAR TO '.*(meropenem|imipenem|ertapenem|piperacillin|vancomycin|teicoplanin|linezolid|cefepime|ceftriaxone|cefotaxime|ceftazidime).*')
        UNION
        SELECT DISTINCT s.subject_id FROM stays s JOIN read_csv_auto('{INSP_DIR}/diagnosis.csv.gz', ignore_errors=true) d ON s.subject_id=d.subject_id
        WHERE upper(coalesce(d.icd10_cm,'')) SIMILAR TO '(A40|A41|R65|J1[2-8]|K65|N390|T814).*'
    ),
    neuro_icd AS (
        SELECT DISTINCT subject_id FROM read_csv_auto('{INSP_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE upper(coalesce(icd10_cm,'')) SIMILAR TO '(G40|G41|I60|I61|I62|I63|S06|C71|D32).*'
    ),
    liver_icd AS (
        SELECT DISTINCT subject_id FROM read_csv_auto('{INSP_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE upper(coalesce(icd10_cm,'')) SIMILAR TO '(K70|K72|K74|K76).*'
    ),
    esrd AS (
        SELECT DISTINCT subject_id FROM read_csv_auto('{INSP_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE upper(coalesce(icd10_cm,'')) SIMILAR TO '(N185|N186|Z992).*'
    ),
    orders AS (
        SELECT s.subject_id,
            CASE
                WHEN regexp_matches(lower(coalesce(m.drug_name,'')), '{a_regex}') THEN 'arm_A'
                WHEN regexp_matches(lower(coalesce(m.drug_name,'')), '{b_regex}') THEN 'arm_B'
                ELSE NULL
            END AS arm_lbl,
            CASE WHEN regexp_matches(lower(coalesce(m.drug_name,'')), 'valpro') THEN 1 ELSE 0 END AS is_valp,
            CASE WHEN regexp_matches(lower(coalesce(m.drug_name,'')), 'carbamazepine|tegretol') THEN 1 ELSE 0 END AS is_cbz,
            CASE WHEN regexp_matches(lower(coalesce(m.drug_name,'')), 'phenytoin') THEN 1 ELSE 0 END AS is_pht,
            CASE WHEN regexp_matches(lower(coalesce(m.drug_name,'')), 'lamotrigine') THEN 1 ELSE 0 END AS is_ltg,
            (m.chart_time - s.icuin_time) AS rel_min
        FROM stays s JOIN sep sp ON s.subject_id=sp.subject_id
        JOIN read_csv_auto('{INSP_DIR}/medications.csv.gz', ignore_errors=true) m ON s.subject_id=m.subject_id
        WHERE (m.chart_time - s.icuin_time) BETWEEN -2880 AND 2880
    ),
    ft AS (
        SELECT subject_id,
            MIN(CASE WHEN arm_lbl = 'arm_A' THEN rel_min ELSE NULL END) AS t_first_A,
            MIN(CASE WHEN arm_lbl = 'arm_B' THEN rel_min ELSE NULL END) AS t_first_B,
            MAX(is_valp) AS cmp_valproate,
            MAX(is_cbz) AS cmp_carbamazepine,
            MAX(is_pht) AS cmp_phenytoin,
            MAX(is_ltg) AS cmp_lamotrigine
        FROM orders WHERE arm_lbl IS NOT NULL GROUP BY 1
    ),
    itt AS (
        SELECT subject_id,
            CASE
                WHEN t_first_A IS NOT NULL AND (t_first_B IS NULL OR t_first_A < t_first_B) THEN 'arm_A'
                WHEN t_first_B IS NOT NULL AND (t_first_A IS NULL OR t_first_B < t_first_A) THEN 'arm_B'
                ELSE NULL
            END AS arm_lbl,
            CASE
                WHEN t_first_A IS NOT NULL AND (t_first_B IS NULL OR t_first_A < t_first_B) THEN t_first_A
                WHEN t_first_B IS NOT NULL AND (t_first_A IS NULL OR t_first_B < t_first_A) THEN t_first_B
                ELSE NULL
            END AS t_first_min,
            cmp_valproate, cmp_carbamazepine, cmp_phenytoin, cmp_lamotrigine,
            CASE WHEN t_first_A IS NOT NULL AND t_first_B IS NOT NULL THEN 0 ELSE 1 END AS monotherapy_no_switch
        FROM ft
    ),
    comed AS (
        SELECT s.subject_id,
            MAX(CASE WHEN lower(coalesce(m.drug_name,'')) SIMILAR TO '.*(norepinephrine|epinephrine|dopamine|vasopressin|phenylephrine).*' THEN 1.0 ELSE 0.0 END) AS vasopressor_base,
            MAX(CASE WHEN lower(coalesce(m.drug_name,'')) SIMILAR TO '.*(vancomycin|gentamicin|tobramycin|amikacin).*' THEN 1.0 ELSE 0.0 END) AS nephrotoxin_base,
            MAX(CASE WHEN lower(coalesce(m.drug_name,'')) SIMILAR TO '.*(furosemide|bumetanide).*' THEN 1.0 ELSE 0.0 END) AS loop_diuretic_base
        FROM stays s JOIN itt ia ON s.subject_id=ia.subject_id
        LEFT JOIN read_csv_auto('{INSP_DIR}/medications.csv.gz', ignore_errors=true) m ON s.subject_id=m.subject_id AND (m.chart_time - s.icuin_time) BETWEEN -1440 AND 1440
        WHERE ia.arm_lbl IS NOT NULL
        GROUP BY 1
    ),
    labs AS (
        SELECT s.subject_id,
            MIN(CASE WHEN l.item_name='creatinine' AND (l.chart_time - s.icuin_time) BETWEEN -10080 AND 1440 AND l.value BETWEEN 0.1 AND 15.0 THEN l.value ELSE NULL END) AS cr_baseline,
            MAX(CASE WHEN l.item_name='creatinine' AND (l.chart_time - s.icuin_time) > 720 AND (l.chart_time - s.icuin_time) <= 10080 AND l.value BETWEEN 0.1 AND 20.0 THEN l.value ELSE NULL END) AS cr_peak_7d,
            MAX(CASE WHEN l.item_name='creatinine' AND (l.chart_time - s.icuin_time) > 1440 AND (l.chart_time - s.icuin_time) <= 11520 AND l.value BETWEEN 0.1 AND 20.0 THEN l.value ELSE NULL END) AS cr_peak_lm24_7d,
            ARG_MAX(l.value, CASE WHEN l.item_name='creatinine' AND (l.chart_time - s.icuin_time) > 720 AND (l.chart_time - s.icuin_time) <= 43200 AND l.value BETWEEN 0.1 AND 20.0 THEN l.chart_time ELSE NULL END) AS cr_last_30d,
            MIN(CASE WHEN lower(l.item_name) IN ('plt','platelet','platelets') AND (l.chart_time - s.icuin_time) BETWEEN -2880 AND 1440 AND l.value > 0 THEN l.value ELSE NULL END) AS min_platelets_base,
            MAX(CASE WHEN l.item_name='total_bilirubin' AND (l.chart_time - s.icuin_time) BETWEEN -2880 AND 1440 THEN l.value ELSE NULL END) AS max_bilirubin_base,
            MAX(CASE WHEN l.item_name IN ('lacate','lactate') AND (l.chart_time - s.icuin_time) BETWEEN -2880 AND 1440 THEN l.value ELSE NULL END) AS max_lactate_base
        FROM stays s JOIN itt ia ON s.subject_id=ia.subject_id
        JOIN read_csv_auto('{INSP_DIR}/labs.csv.gz', ignore_errors=true) l ON s.subject_id=l.subject_id
        WHERE ia.arm_lbl IS NOT NULL
        GROUP BY 1
    )
    SELECT
        s.subject_id AS stay_id, s.age, s.male, s.weight_kg, s.surgical_icu, s.urgent_adm,
        GREATEST(s.neuro_dept, CASE WHEN ni.subject_id IS NOT NULL THEN 1.0 ELSE 0.0 END) AS neuro_icu_dx,
        CASE WHEN li.subject_id IS NOT NULL OR coalesce(lb.max_bilirubin_base, 0.0) >= 2.0 THEN 1.0 ELSE 0.0 END AS liver_disease_base,
        CASE WHEN ia.arm_lbl = 'arm_A' THEN 1 ELSE 0 END AS arm_treated,
        ia.monotherapy_no_switch,
        ia.cmp_valproate, ia.cmp_carbamazepine, ia.cmp_phenytoin, ia.cmp_lamotrigine,
        ia.t_first_min / 60.0 AS t_first_drug_hr,
        coalesce(s.icuout_time - s.icuin_time, 2880) / 1440.0 AS icu_los_days,
        CASE WHEN coalesce(s.inhosp_death_time, s.allcause_death_time) IS NULL THEN 30.0 ELSE (coalesce(s.inhosp_death_time, s.allcause_death_time) - s.icuin_time) / 1440.0 END AS death_rel_days,
        coalesce(cm.vasopressor_base, 0.0) AS vasopressor_base,
        0.0 AS mech_vent_base,
        coalesce(cm.nephrotoxin_base, 0.0) AS nephrotoxin_base,
        coalesce(cm.loop_diuretic_base, 0.0) AS loop_diuretic_base,
        lb.cr_baseline,
        coalesce(lb.cr_peak_7d, lb.cr_baseline) AS cr_peak_7d,
        coalesce(lb.cr_peak_lm24_7d, lb.cr_baseline) AS cr_peak_lm24_7d,
        coalesce(lb.cr_last_30d, lb.cr_peak_7d, lb.cr_baseline) AS cr_last_30d,
        lb.min_platelets_base,
        lb.max_bilirubin_base, lb.max_lactate_base,
        0 AS rrt_7d, 0 AS rrt_30d,
        CASE WHEN coalesce(s.inhosp_death_time, s.allcause_death_time) IS NOT NULL AND (coalesce(s.inhosp_death_time, s.allcause_death_time) - s.icuin_time) BETWEEN 1 AND 10080 THEN 1 ELSE 0 END AS death_7d,
        CASE WHEN coalesce(s.inhosp_death_time, s.allcause_death_time) IS NOT NULL AND (coalesce(s.inhosp_death_time, s.allcause_death_time) - s.icuin_time) BETWEEN 1 AND 43200 THEN 1 ELSE 0 END AS death_30d
    FROM stays s
    JOIN itt ia ON s.subject_id = ia.subject_id
    LEFT JOIN neuro_icd ni ON s.subject_id = ni.subject_id
    LEFT JOIN liver_icd li ON s.subject_id = li.subject_id
    LEFT JOIN esrd ex ON s.subject_id = ex.subject_id
    LEFT JOIN comed cm ON s.subject_id = cm.subject_id
    JOIN labs lb ON s.subject_id = lb.subject_id
    WHERE ia.arm_lbl IS NOT NULL AND ex.subject_id IS NULL AND lb.cr_baseline IS NOT NULL AND lb.cr_baseline < 2.0
    """).df()
    df["severe_sa_aki_7d_scr"] = ((df["cr_peak_7d"] / np.maximum(df["cr_baseline"], 0.2)) >= 2.0).astype(int)
    df["severe_sa_aki_7d_full"] = df["severe_sa_aki_7d_scr"]
    df["competing_aki_or_death_7d"] = ((df["severe_sa_aki_7d_scr"] == 1) | (df["death_7d"] == 1)).astype(int)
    df["stage3_or_rrt_7d"] = ((df["cr_peak_7d"] / np.maximum(df["cr_baseline"], 0.2)) >= 3.0).astype(int)
    df["make30"] = ((df["death_30d"] == 1) | ((df["cr_last_30d"] / np.maximum(df["cr_baseline"], 0.2)) >= 2.0)).astype(int)
    df["eligible_landmark_24h"] = ((df["t_first_drug_hr"] <= 24.0) & (df["icu_los_days"] >= 1.0) & (df["death_rel_days"] > 1.0)).fillna(False).astype(int)
    df["landmark24_severe_aki_scr"] = ((df["cr_peak_lm24_7d"] / np.maximum(df["cr_baseline"], 0.2)) >= 2.0).astype(int)
    df["landmark24_stage3_or_rrt"] = ((df["cr_peak_lm24_7d"] / np.maximum(df["cr_baseline"], 0.2)) >= 3.0).astype(int)
    df["cohort"] = "INSPIRE_Asia"
    df["trial_id"] = trial_id
    return df


def evaluate_trial_across_cohorts(
    trial_id: str,
    trial_title: str,
    regime: str,
    cohort_dfs: list[pd.DataFrame],
    endpoints: list[tuple[str, str]],
    save_weighted: bool = True,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    eff_rows, meta_rows, smd_rows = [], [], []

    for df in cohort_dfs:
        cid = str(df["cohort"].iloc[0])
        sub = df.copy().reset_index(drop=True)
        if (sub["arm_treated"] == 1).sum() < 15 or (sub["arm_treated"] == 0).sum() < 15:
            continue
        sub["arm_simvastatin"] = sub["arm_treated"]
        ps, ow, siptw, smds, X_std = ce.fit_propensity_weights(sub, trt_col="arm_treated")
        sub["ps"] = ps
        sub["ow"] = ow
        if save_weighted:
            sub.to_parquet(OUT_DIR / f"weighted_{trial_id.lower()}_{cid.lower()}.parquet", index=False)

        n_sw = int((sub.get("monotherapy_no_switch", pd.Series(1, index=sub.index)) == 0).sum())
        for sr in smds:
            smd_rows.append({"trial_id": trial_id, "cohort": cid, **sr})

        cl_vec = sub["hospitalid"].to_numpy() if (cid == "eICU_NorthAmerica" and "hospitalid" in sub.columns) else None
        for ep_col, ep_lbl in endpoints:
            if ep_col not in sub.columns:
                continue
            if ep_col == "severe_sa_aki_7d_full" and cid == "INSPIRE_Asia":
                continue
            est = ce.estimate_binary_treatment_effect(sub, ep_col, ow, X_std, trt_col="arm_treated", cluster_ids=cl_vec)
            est_iptw = ce.estimate_binary_treatment_effect(sub, ep_col, siptw, X_std, trt_col="arm_treated")
            eff_rows.append({
                "trial_id": trial_id,
                "trial_title": trial_title,
                "regime": regime,
                "cohort": cid,
                "endpoint": ep_col,
                "endpoint_label": ep_lbl,
                "n_switchers_retained_itt": n_sw,
                "ess_candidate": smds[0]["ess_treated"] if smds else np.nan,
                "ess_comparator": smds[0]["ess_comparator"] if smds else np.nan,
                "max_ow_smd": round(max(abs(r["smd_overlap_weighted"]) for r in smds), 6) if smds else np.nan,
                **est,
                "iptw_OR": est_iptw["OR"],
                "iptw_p": est_iptw["p_value"],
            })

    eff_df = pd.DataFrame(eff_rows)
    if eff_df.empty:
        return eff_rows, meta_rows, smd_rows

    for (ep_col, ep_lbl), grp in eff_df.groupby(["endpoint", "endpoint_label"]):
        # Strictly sum N & events ONLY across cohorts actually pooled in the meta-analysis (fixes R1-m4)
        valid_g = grp[grp["log_or"].notna() & (grp["se_log_or"] > 0)]
        excl_cohorts = sorted(set(grp["cohort"]) - set(valid_g["cohort"]))
        tot_trt = int(valid_g["n_sim"].sum())
        tot_cmp = int(valid_g["n_cmp"].sum())
        ev_trt = int(valid_g["events_sim"].sum())
        ev_cmp = int(valid_g["events_cmp"].sum())
        pooled_prev = (ev_trt + ev_cmp) / max(1, tot_trt + tot_cmp)
        max_arm_prev = max(ev_trt / max(1, tot_trt), ev_cmp / max(1, tot_cmp))
        # Uniform VanderWeele common-outcome threshold across all trials & endpoints (fixes R2-AUD-04)
        is_common_meta = max(pooled_prev, max_arm_prev) > 0.15
        m3 = ce.random_effects_meta(valid_g["log_or"].tolist(), valid_g["se_log_or"].tolist(), common_outcome=is_common_meta)
        m3_cl = ce.random_effects_meta(valid_g["log_or"].tolist(), valid_g["se_cluster"].tolist(), common_outcome=is_common_meta)
        meta_rows.append({
            "trial_id": trial_id,
            "trial_title": trial_title,
            "regime": regime,
            "endpoint": ep_col,
            "endpoint_label": ep_lbl,
            "total_treated_n": tot_trt,
            "total_comparator_n": tot_cmp,
            "total_events_treated": ev_trt,
            "total_events_comparator": ev_cmp,
            "excluded_sparse_cohorts": ";".join(excl_cohorts) if excl_cohorts else "None",
            **m3,
            "cluster_pooled_RE_effect": m3_cl.get("pooled_RE_effect"),
            "cluster_pooled_RE_CI95_lo": m3_cl.get("pooled_RE_CI95_lo"),
            "cluster_pooled_RE_CI95_hi": m3_cl.get("pooled_RE_CI95_hi"),
            "cluster_pooled_RE_p": m3_cl.get("pooled_RE_p"),
        })
    return eff_rows, meta_rows, smd_rows


def main() -> None:
    con = get_duckdb()

    # 1. Trial 1: Levetiracetam vs Conventional Non-Levetiracetam AEDs (Strict Time-Zero ITT)
    print("Building Trial 1 (Strict Time-Zero ITT: Levetiracetam vs Conventional AEDs)...")
    t1_eicu = extract_eicu_pair_itt(
        con,
        "Trial1_Levetiracetam_vs_ComparatorAED",
        a_regex="levetiracetam|keppra",
        a_hicls="20952,38373",
        b_regex="valproic|valproate|depakote|depakene|carbamazepine|tegretol|phenytoin|dilantin|fosphenytoin|cerebyx|lamotrigine|lamictal",
        b_hicls="1882,1883,1893,7378,1879,1877,1878,11679",
        include_infusion=False,
    )
    t1_aumc, t2_aumc = extract_aumc_dual_pairs_itt(con)
    t1_insp = extract_inspire_pair_itt(
        con,
        "Trial1_Levetiracetam_vs_ComparatorAED",
        a_regex="levetiracetam|keppra",
        b_regex="valpro|carbamazepine|tegretol|phenytoin|lamotrigine",
    )

    # 2. Trial 2: Propofol vs Etomidate (Strict Time-Zero ITT)
    print("Building Trial 2 (Strict Time-Zero ITT: Propofol vs Etomidate)...")
    t2_eicu = extract_eicu_pair_itt(
        con,
        "Trial2_Propofol_vs_Etomidate",
        a_regex="propofol|diprivan",
        a_hicls="4842",
        b_regex="etomidate|amidate",
        b_hicls="1554",
        include_infusion=True,
    )
    t2_insp = extract_inspire_pair_itt(
        con,
        "Trial2_Propofol_vs_Etomidate",
        a_regex="propofol|diprivan",
        b_regex="etomidate|hypnomidate",
    )

    # 3. Trial 3: Simvastatin vs Atorvastatin (Pre-Specified Single-Axis Falsification Control)
    print("Loading Trial 3 (Single-Axis Falsification Control: Simvastatin vs Atorvastatin)...")
    t3_cohorts = []
    for fn in [
        "eicu_northamerica_statin_tte.parquet",
        "amsterdamumcdb_europe_statin_tte.parquet",
        "inspire_asia_statin_tte.parquet",
    ]:
        d = pd.read_parquet(COHORT_DIR / fn)
        d = d[d["drug_specific"].isin(["simvastatin", "atorvastatin"]) & (d["baseline_severe_renal"] == 0)].copy()
        d["arm_treated"] = d["arm_simvastatin"].astype(int)
        d["monotherapy_no_switch"] = 1
        d["death_7d"] = ((d["death_30d"] == 1) & (d["fup_days_30d"] <= 7.0)).astype(int)
        d["competing_aki_or_death_7d"] = ((d["severe_sa_aki_7d_scr"] == 1) | (d["death_7d"] == 1)).astype(int)
        d["landmark24_stage3_or_rrt"] = (((d["cr_peak_landmark24_7d"] / np.maximum(d["cr_baseline"], 0.2)) >= 3.0) | (d["new_rrt_7d"] == 1)).astype(int)
        d["trial_id"] = "Trial3_Simvastatin_vs_Atorvastatin_Falsification"
        t3_cohorts.append(d)

    # Exact Patient Reconciliation (Unique ICU Stays vs Trial Enrollments; fixes AUD-01)
    reconcil: dict[str, Any] = {"cohorts": {}}
    all_trial_map = {
        "Trial1": [t1_eicu, t1_aumc, t1_insp],
        "Trial2": [t2_eicu, t2_aumc, t2_insp],
        "Trial3": t3_cohorts,
    }
    grand_enroll = 0
    grand_unique = 0
    for cid in ["eICU_NorthAmerica", "AmsterdamUMCdb_Europe", "INSPIRE_Asia"]:
        sets_by_t = {}
        for tk, dlist in all_trial_map.items():
            for d in dlist:
                if str(d["cohort"].iloc[0]) == cid:
                    id_col = "stay_id" if "stay_id" in d.columns else "admissionid"
                    sets_by_t[tk] = set(d[id_col].dropna().astype(int).tolist())
        u_set = set().union(*sets_by_t.values()) if sets_by_t else set()
        s_enr = sum(len(v) for v in sets_by_t.values())
        reconcil["cohorts"][cid] = {
            "trial_counts": {k: len(v) for k, v in sets_by_t.items()},
            "sum_trial_enrollments": s_enr,
            "unique_icu_stays": len(u_set),
            "cross_trial_overlaps": s_enr - len(u_set),
        }
        grand_enroll += s_enr
        grand_unique += len(u_set)
    reconcil["grand_sum_trial_enrollments"] = grand_enroll
    reconcil["grand_unique_icu_stays"] = grand_unique
    reconcil["grand_cross_trial_overlaps"] = grand_enroll - grand_unique
    (OUT_DIR / "unified_3trial_patient_reconciliation.json").write_text(json.dumps(reconcil, indent=2), encoding="utf-8")

    primary_endpoints = [
        ("severe_sa_aki_7d_scr", "Incident Severe SA-AKI within 7d (KDIGO Stage 2-3 SCr/RRT)"),
        ("severe_sa_aki_7d_full", "Incident Severe SA-AKI within 7d (US+EU Full KDIGO SCr+UO+RRT)"),
        ("competing_aki_or_death_7d", "7-Day Competing-Risk Composite (Severe SA-AKI or 7-Day Death)"),
        ("stage3_or_rrt_7d", "KDIGO Stage 3 SA-AKI or New RRT within 7d"),
        ("make30", "MAKE30 (30-Day Death, New RRT, or Persistent Renal Doubling)"),
        ("death_30d", "30-Day / Hospital All-Cause Mortality"),
    ]
    lm_endpoints = [
        ("landmark24_severe_aki_scr", "24h Landmark Immortal-Time-Free Severe SA-AKI (7d post-24h)"),
        ("landmark24_stage3_or_rrt", "24h Landmark Stage 3 SA-AKI or New RRT (7d post-24h)"),
        ("make30", "24h Landmark MAKE30"),
        ("death_30d", "24h Landmark 30-Day / Hospital All-Cause Mortality"),
    ]

    all_eff, all_meta, all_smd = [], [], []
    lm_eff, lm_meta, lm_smd = [], [], []
    mono_meta = []

    trial_configs = [
        (
            "Trial1_Levetiracetam_vs_ComparatorAED",
            "Levetiracetam vs Conventional Antiepileptics (Dual-Axis Positive Candidate)",
            "Regime I: Dual-Axis (MS1+ & Renal+)",
            [t1_eicu, t1_aumc, t1_insp],
        ),
        (
            "Trial2_Propofol_vs_Etomidate",
            "Propofol vs Etomidate (Immune-Only vs Endothelial-Toxic Sedation Comparator)",
            "Regime III: Immune-Only (MS1+ & Renal-)",
            [t2_eicu, t2_aumc, t2_insp],
        ),
        (
            "Trial3_Simvastatin_vs_Atorvastatin_Falsification",
            "Simvastatin vs Atorvastatin (Single-Axis Renal-Only Falsification Control)",
            "Regime II: Renal-Only (MS1- & Renal+)",
            t3_cohorts,
        ),
    ]

    for tid, title, reg, c_list in trial_configs:
        ef, mt, sm = evaluate_trial_across_cohorts(tid, title, reg, c_list, primary_endpoints, save_weighted=True)
        all_eff.extend(ef)
        all_meta.extend(mt)
        all_smd.extend(sm)

        # Strict 24-hour Landmark sensitivity for ALL THREE trials (refitting PS inside each landmark cohort!)
        lm_list = [d[d["eligible_landmark_24h"] == 1].copy() for d in c_list]
        lef, lmt, lsm = evaluate_trial_across_cohorts(tid + "_Landmark24h", title + " [24h Landmark]", reg, lm_list, lm_endpoints, save_weighted=False)
        lm_eff.extend(lef)
        lm_meta.extend(lmt)
        lm_smd.extend(lsm)

        # Monotherapy sensitivity (for Trials 1 & 2, comparing against Time-Zero ITT)
        if tid != "Trial3_Simvastatin_vs_Atorvastatin_Falsification":
            mo_list = [d[d["monotherapy_no_switch"] == 1].copy() for d in c_list]
            _, mmt, _ = evaluate_trial_across_cohorts(tid + "_Monotherapy", title + " [No-Switch Monotherapy]", reg, mo_list, primary_endpoints[:1], save_weighted=False)
            mono_meta.extend(mmt)

    eff_df = pd.DataFrame(all_eff)
    meta_df = pd.DataFrame(all_meta)
    smd_df = pd.DataFrame(all_smd)
    lm_eff_df = pd.DataFrame(lm_eff)
    lm_meta_df = pd.DataFrame(lm_meta)
    lm_smd_df = pd.DataFrame(lm_smd)
    mono_meta_df = pd.DataFrame(mono_meta)

    eff_df.to_csv(OUT_DIR / "unified_3trial_cohort_effects.csv", index=False, encoding="utf-8-sig")
    meta_df.to_csv(OUT_DIR / "unified_3trial_meta_analysis.csv", index=False, encoding="utf-8-sig")
    smd_df.to_csv(OUT_DIR / "unified_3trial_smd_balance.csv", index=False, encoding="utf-8-sig")
    lm_meta_df.to_csv(OUT_DIR / "unified_3trial_landmark24_meta.csv", index=False, encoding="utf-8-sig")
    lm_eff_df.to_csv(OUT_DIR / "unified_3trial_landmark24_cohort_effects.csv", index=False, encoding="utf-8-sig")
    lm_smd_df.to_csv(OUT_DIR / "unified_3trial_landmark24_smd_balance.csv", index=False, encoding="utf-8-sig")
    mono_meta_df.to_csv(OUT_DIR / "unified_3trial_monotherapy_sensitivity.csv", index=False, encoding="utf-8-sig")

    # Export unified ESS & higher-moment variance-ratio balance summary for ALL 18 ITT + Landmark strata
    ess_rows = []
    for tag, sdf in [("TimeZero_ITT", smd_df), ("Landmark_24h", lm_smd_df)]:
        for (tid_s, cid_s), g in sdf.groupby(["trial_id", "cohort"]):
            vr_s = g["variance_ratio_ow"].dropna()
            ess_rows.append({
                "design": tag,
                "trial_id": tid_s,
                "cohort": cid_s,
                "n_covariates": int(len(g)),
                "ess_candidate": float(g["ess_treated"].iloc[0]),
                "ess_comparator": float(g["ess_comparator"].iloc[0]),
                "max_unw_smd": round(float(g["smd_unweighted"].abs().max()), 4),
                "max_ow_smd": round(float(g["smd_overlap_weighted"].abs().max()), 6),
                "max_missing_ind_ow_smd": round(float(g["max_missing_ind_ow_smd"].iloc[0]), 6),
                "min_continuous_vr_ow": round(float(vr_s.min()), 3) if len(vr_s) else np.nan,
                "max_continuous_vr_ow": round(float(vr_s.max()), 3) if len(vr_s) else np.nan,
            })
    pd.DataFrame(ess_rows).to_csv(OUT_DIR / "unified_3trial_ess_and_balance_summary.csv", index=False, encoding="utf-8-sig")

    print("\n=== PATIENT RECONCILIATION (UNIQUE STAYS vs ENROLLMENTS) ===")
    print(json.dumps(reconcil, indent=2))

    print("\n=== POST-OVERLAP-WEIGHTING COVARIATE BALANCE CHECK (ALL 9 TRIAL x COHORT STRATA) ===")
    bal = smd_df.groupby(["trial_id", "cohort"]).agg(
        max_unw_smd=("smd_unweighted", lambda s: round(float(s.abs().max()), 4)),
        max_ow_smd=("smd_overlap_weighted", lambda s: round(float(s.abs().max()), 6)),
    ).reset_index()
    print(bal.to_string(index=False))

    print("\n=== PRIMARY TIME-ZERO ITT 3-CONTINENT META-ANALYSIS ===")
    cols = ["trial_id", "endpoint", "k_cohorts", "total_treated_n", "total_comparator_n", "pooled_RE_effect", "pooled_RE_CI95_lo", "pooled_RE_CI95_hi", "pooled_RE_p", "I2_pct", "e_value_common_sqrt", "e_value_point", "e_value_ci"]
    print(meta_df[cols].to_string(index=False))

    print("\n=== COHORT BREAKDOWN (SEVERE SA-AKI & MAKE30) ===")
    sub_e = eff_df[eff_df["endpoint"].isin(["severe_sa_aki_7d_scr", "make30"])]
    print(sub_e[["trial_id", "cohort", "endpoint", "n_sim", "events_sim", "rate_sim_weighted", "n_cmp", "events_cmp", "rate_cmp_weighted", "n_switchers_retained_itt", "OR", "CI95_lo", "CI95_hi", "p_value", "e_value_point", "e_value_ci"]].to_string(index=False))

    print("\n=== 24-HOUR LANDMARK IMMORTAL-TIME-FREE META-ANALYSIS (TRIALS 1-3) ===")
    print(lm_meta_df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
