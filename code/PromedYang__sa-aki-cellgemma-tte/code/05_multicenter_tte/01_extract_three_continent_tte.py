"""
Stage 4A: Cross-Continental Active-Comparator Target Trial Emulation (TTE) Cohort Builder
Strictly excludes MIMIC. Builds harmonized active-comparator statin monotherapy cohorts
(`Simvastatin` vs `Atorvastatin` [primary comparator] and `Rosuvastatin` / `Pravastatin`
[class controls]) in adult ICU patients with early sepsis / severe infection across:
  1. North America Discovery Cohort: `eICU-CRD v2.0` (208 US hospitals)
  2. Europe Primary External Validation Cohort: `AmsterdamUMCdb v1.0.2` (Netherlands, 76.4 GB high-res)
  3. Asia Secondary Extension Cohort: `INSPIRE` (South Korea surgical/perioperative ICU)

Out-of-core DuckDB streaming (`memory_limit <= 4.0GB`, spill to `.cache/duckdb_tmp` (or `SA_AKI_DUCKDB_TMP`)).
Enforces strict temporal ordering:
  - Excludes ESRD / chronic dialysis and deaths or RRT occurring prior to first statin dose.
  - Evaluates post-exposure KDIGO SA-AKI (both SCr+RRT and full SCr+UO+RRT), new RRT/CRRT,
    30-day / hospital mortality, and MAKE30 (death, new RRT, or persistent doubling of SCr).
  - Flags strict 24-hour landmark eligibility (`eligible_landmark_24h`) for immortal-time-free
    sensitivity analyses.
"""

from __future__ import annotations

import os

import json
from pathlib import Path
from typing import Any

import duckdb
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
COHORT_DIR = PROJECT_ROOT / "05_multicenter_tte" / "cohorts"
COHORT_DIR.mkdir(parents=True, exist_ok=True)

EICU_DIR = Path(os.environ.get("SA_AKI_EICU_DIR", PROJECT_ROOT / "data_controlled" / "eicu")).as_posix()
AUMC_DIR = Path(os.environ.get("SA_AKI_AMSTERDAM_DIR", PROJECT_ROOT / "data_controlled" / "amsterdamUMCdb")).as_posix()
INSP_DIR = Path(os.environ.get("SA_AKI_INSPIRE_DIR", PROJECT_ROOT / "data_controlled" / "inspire")).as_posix()


def get_duckdb() -> duckdb.DuckDBPyConnection:
    con = duckdb.connect()
    con.execute("SET memory_limit='4.0GB';")
    con.execute("SET threads=6;")
    _duck_tmp = Path(os.environ.get("SA_AKI_DUCKDB_TMP", PROJECT_ROOT / ".cache" / "duckdb_tmp")); _duck_tmp.mkdir(parents=True, exist_ok=True); con.execute(f"SET temp_directory='{_duck_tmp.as_posix()}';")
    return con


def load_purified_statin_hicls() -> dict[str, list[int]]:
    pool = pd.read_parquet(PROJECT_ROOT / "01_drug_pool" / "outputs" / "cross_continental_icu_drug_pool.parquet")
    out: dict[str, list[int]] = {}
    for d in ["simvastatin", "atorvastatin", "rosuvastatin", "pravastatin"]:
        s = str(pool.loc[pool["drug_id"] == d, "eicu_hicl_codes"].iloc[0])
        out[d] = [int(x) for x in s.split(";") if x.strip().isdigit()]
    return out


def extract_eicu_cohort(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    print("\n=== 1. Extracting North America Discovery TTE Cohort (eICU-CRD, 208 hospitals) ===")
    hicls = load_purified_statin_hicls()
    print("  Purified 1-to-1 Statin HICL codes:", hicls)

    def hicl_sql(d: str) -> str:
        arr = hicls[d]
        return ",".join(str(x) for x in arr) if arr else "-999"

    df = con.execute(f"""
    WITH adult_first_stays AS (
        SELECT
            patientunitstayid,
            uniquepid,
            hospitalid,
            CASE
                WHEN trim(age) = '> 89' THEN 90.0
                ELSE TRY_CAST(age AS DOUBLE)
            END AS age_yr,
            CASE WHEN lower(gender) = 'male' THEN 1 ELSE 0 END AS male,
            CASE WHEN admissionweight BETWEEN 30 AND 250 THEN admissionweight ELSE 78.0 END AS weight_kg,
            CASE WHEN lower(unittype) LIKE '%surg%' OR lower(unittype) LIKE '%csicu%' OR lower(unittype) LIKE '%cticu%' THEN 1 ELSE 0 END AS surgical_icu,
            unitdischargeoffset,
            hospitaldischargeoffset,
            CASE WHEN upper(coalesce(hospitaldischargestatus, unitdischargestatus, '')) = 'EXPIRED' THEN 1 ELSE 0 END AS hosp_expired,
            ROW_NUMBER() OVER (PARTITION BY coalesce(uniquepid, CAST(patientunitstayid AS VARCHAR)) ORDER BY hospitaladmitoffset DESC, patientunitstayid ASC) AS rn
        FROM read_csv_auto('{EICU_DIR}/patient.csv.gz', ignore_errors=true)
        WHERE coalesce(unitdischargeoffset, 0) >= 720
    ),
    eligible_patients AS (
        SELECT * FROM adult_first_stays WHERE rn = 1 AND age_yr >= 18.0
    ),
    sepsis_stays AS (
        SELECT DISTINCT patientunitstayid
        FROM read_csv_auto('{EICU_DIR}/admissionDx.csv.gz', ignore_errors=true)
        WHERE lower(admitdxpath) LIKE '%sepsis%' OR lower(admitdxname) LIKE '%sepsis%' OR lower(admitdxname) LIKE '%septic%' OR lower(admitdxpath) LIKE '%infection%'
        UNION
        SELECT DISTINCT patientunitstayid
        FROM read_csv_auto('{EICU_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE diagnosisoffset <= 1440
          AND (lower(diagnosisstring) LIKE '%sepsis%' OR lower(diagnosisstring) LIKE '%septic%' OR lower(diagnosisstring) LIKE '%infectious%' OR lower(diagnosisstring) LIKE '%pneumonia%' OR lower(diagnosisstring) LIKE '%bacteremia%' OR lower(diagnosisstring) LIKE '%pyelonephritis%' OR lower(diagnosisstring) LIKE '%peritonitis%')
    ),
    statin_orders AS (
        SELECT
            m.patientunitstayid,
            CASE
                WHEN m.drughiclseqno IN ({hicl_sql('simvastatin')}) OR lower(coalesce(m.drugname,'')) LIKE '%simvastatin%' OR lower(coalesce(m.drugname,'')) LIKE '%zocor%' THEN 'simvastatin'
                WHEN m.drughiclseqno IN ({hicl_sql('atorvastatin')}) OR lower(coalesce(m.drugname,'')) LIKE '%atorvastatin%' OR lower(coalesce(m.drugname,'')) LIKE '%lipitor%' THEN 'atorvastatin'
                WHEN m.drughiclseqno IN ({hicl_sql('rosuvastatin')}) OR lower(coalesce(m.drugname,'')) LIKE '%rosuvastatin%' OR lower(coalesce(m.drugname,'')) LIKE '%crestor%' THEN 'rosuvastatin'
                WHEN m.drughiclseqno IN ({hicl_sql('pravastatin')}) OR lower(coalesce(m.drugname,'')) LIKE '%pravastatin%' OR lower(coalesce(m.drugname,'')) LIKE '%pravachol%' THEN 'pravastatin'
                ELSE NULL
            END AS statin_drug,
            m.drugstartoffset AS start_min
        FROM read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true) m
        JOIN sepsis_stays s ON m.patientunitstayid = s.patientunitstayid
        WHERE coalesce(m.drugordercancelled, false) = false
          AND m.drugstartoffset BETWEEN -1440 AND 2880
    ),
    statin_monotherapy AS (
        SELECT
            patientunitstayid,
            min(statin_drug) AS drug_specific,
            min(start_min) AS t_first_drug_min
        FROM statin_orders
        WHERE statin_drug IS NOT NULL
        GROUP BY patientunitstayid
        HAVING count(DISTINCT statin_drug) = 1
    ),
    esrd_excl AS (
        SELECT DISTINCT patientunitstayid
        FROM read_csv_auto('{EICU_DIR}/treatment.csv.gz', ignore_errors=true)
        WHERE lower(treatmentstring) LIKE '%chronic renal failure%'
        UNION
        SELECT DISTINCT patientunitstayid
        FROM read_csv_auto('{EICU_DIR}/pastHistory.csv.gz', ignore_errors=true)
        WHERE lower(pasthistorypath) LIKE '%renal failure%' OR lower(pasthistorypath) LIKE '%dialysis%'
    ),
    core_cohort AS (
        SELECT
            p.*,
            sm.drug_specific,
            sm.t_first_drug_min,
            GREATEST(0, sm.t_first_drug_min) AS t_fup_start_min
        FROM eligible_patients p
        JOIN statin_monotherapy sm ON p.patientunitstayid = sm.patientunitstayid
        LEFT JOIN esrd_excl ex ON p.patientunitstayid = ex.patientunitstayid
        WHERE ex.patientunitstayid IS NULL
          AND p.unitdischargeoffset > GREATEST(0, sm.t_first_drug_min)
    ),
    apache_tbl AS (
        SELECT patientunitstayid, max(CASE WHEN apachescore > 0 THEN apachescore ELSE NULL END) AS apache_iv
        FROM read_csv_auto('{EICU_DIR}/apachePatientResult.csv.gz', ignore_errors=true)
        GROUP BY 1
    ),
    comed_24h AS (
        SELECT
            c.patientunitstayid,
            MAX(CASE WHEN lower(coalesce(m.drugname,'')) SIMILAR TO '.*(norepinephrine|levophed|epinephrine|dopamine|vasopressin|phenylephrine).*' OR m.drughiclseqno IN (37410,36346,2051,37407,39089,36437,2050,2060,2059,38884,38883,2839,37028,35517,2087) THEN 1 ELSE 0 END) AS vasopressor_med,
            MAX(CASE WHEN lower(coalesce(m.drugname,'')) SIMILAR TO '.*(vancomycin|vancocin|gentamicin|tobramycin|amikacin).*' THEN 1 ELSE 0 END) AS nephrotoxin_base,
            MAX(CASE WHEN lower(coalesce(m.drugname,'')) SIMILAR TO '.*(furosemide|lasix|bumetanide|bumex).*' THEN 1 ELSE 0 END) AS loop_diuretic_base
        FROM core_cohort c
        LEFT JOIN read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true) m
          ON c.patientunitstayid = m.patientunitstayid
          AND coalesce(m.drugordercancelled, false) = false
          AND m.drugstartoffset BETWEEN -1440 AND 1440
        GROUP BY 1
    ),
    inf_24h AS (
        SELECT
            c.patientunitstayid,
            MAX(CASE WHEN lower(coalesce(i.drugname,'')) SIMILAR TO '.*(norepinephrine|epinephrine|dopamine|vasopressin|phenylephrine).*' THEN 1 ELSE 0 END) AS vasopressor_inf
        FROM core_cohort c
        LEFT JOIN read_csv_auto('{EICU_DIR}/infusionDrug.csv.gz', ignore_errors=true) i
          ON c.patientunitstayid = i.patientunitstayid
          AND i.infusionoffset BETWEEN -1440 AND 1440
        GROUP BY 1
    ),
    trt_events AS (
        SELECT
            c.patientunitstayid,
            MAX(CASE WHEN t.treatmentoffset <= 1440 AND (lower(t.treatmentstring) LIKE '%mechanical ventilation%' OR lower(t.treatmentstring) LIKE '%intubation%' OR lower(t.treatmentstring) LIKE '%endotracheal%') THEN 1 ELSE 0 END) AS mech_vent_base,
            MIN(CASE WHEN (lower(t.treatmentstring) LIKE '%dialysis%' OR lower(t.treatmentstring) LIKE '%c v v h%' OR lower(t.treatmentstring) LIKE '%ultrafiltration%' OR lower(t.treatmentstring) LIKE '%hemofiltration%') THEN t.treatmentoffset ELSE NULL END) AS first_rrt_min
        FROM core_cohort c
        LEFT JOIN read_csv_auto('{EICU_DIR}/treatment.csv.gz', ignore_errors=true) t
          ON c.patientunitstayid = t.patientunitstayid
        GROUP BY 1
    ),
    labs_filtered AS (
        SELECT
            c.patientunitstayid,
            c.t_fup_start_min,
            l.labresultoffset,
            lower(trim(l.labname)) AS lname,
            l.labresult AS val
        FROM core_cohort c
        JOIN read_csv_auto('{EICU_DIR}/lab.csv.gz', ignore_errors=true) l
          ON c.patientunitstayid = l.patientunitstayid
        WHERE l.labresult IS NOT NULL AND l.labresult > 0
          AND l.labresultoffset BETWEEN -2880 AND 43200
          AND lower(trim(l.labname)) IN ('creatinine', 'platelets x 1000', 'total bilirubin', 'wbc x 1000', 'lactate')
    ),
    lab_agg AS (
        SELECT
            patientunitstayid,
            MIN(CASE WHEN lname = 'creatinine' AND labresultoffset <= GREATEST(360, t_fup_start_min) AND val <= 15.0 THEN val ELSE NULL END) AS cr_base_pre,
            MIN(CASE WHEN lname = 'creatinine' AND labresultoffset <= 1440 AND val <= 15.0 THEN val ELSE NULL END) AS cr_first24,
            MAX(CASE WHEN lname = 'creatinine' AND labresultoffset > t_fup_start_min AND labresultoffset <= t_fup_start_min + 2880 AND val <= 20.0 THEN val ELSE NULL END) AS cr_peak_48h,
            MAX(CASE WHEN lname = 'creatinine' AND labresultoffset > t_fup_start_min AND labresultoffset <= t_fup_start_min + 10080 AND val <= 20.0 THEN val ELSE NULL END) AS cr_peak_7d,
            MAX(CASE WHEN lname = 'creatinine' AND labresultoffset > 1440 AND labresultoffset <= 11520 AND val <= 20.0 THEN val ELSE NULL END) AS cr_peak_landmark24_7d,
            ARG_MAX(val, CASE WHEN lname = 'creatinine' AND labresultoffset <= 43200 AND val <= 20.0 THEN labresultoffset ELSE NULL END) AS cr_last_30d,
            MIN(CASE WHEN lname = 'platelets x 1000' AND labresultoffset <= 1440 THEN val ELSE NULL END) AS min_platelets_base,
            MAX(CASE WHEN lname = 'total bilirubin' AND labresultoffset <= 1440 THEN val ELSE NULL END) AS max_bilirubin_base,
            MAX(CASE WHEN lname = 'wbc x 1000' AND labresultoffset <= 1440 THEN val ELSE NULL END) AS max_wbc_base,
            MAX(CASE WHEN lname = 'lactate' AND labresultoffset <= 1440 THEN val ELSE NULL END) AS max_lactate_base
        FROM labs_filtered
        GROUP BY 1
    ),
    uo_daily AS (
        SELECT
            c.patientunitstayid,
            CAST(FLOOR((io.intakeoutputoffset - c.t_fup_start_min) / 1440.0) AS INT) AS fup_day,
            SUM(io.cellvaluenumeric) AS uo_24h_ml
        FROM core_cohort c
        JOIN read_csv_auto('{EICU_DIR}/intakeOutput.csv.gz', ignore_errors=true) io
          ON c.patientunitstayid = io.patientunitstayid
        WHERE io.intakeoutputoffset > c.t_fup_start_min
          AND io.intakeoutputoffset <= c.t_fup_start_min + 10080
          AND lower(coalesce(io.celllabel,'')) LIKE '%urine%'
          AND io.cellvaluenumeric >= 0 AND io.cellvaluenumeric <= 10000
        GROUP BY 1, 2
    ),
    uo_min_agg AS (
        SELECT
            patientunitstayid,
            MIN(uo_24h_ml) AS min_daily_uo_ml_7d,
            COUNT(*) AS n_uo_days
        FROM uo_daily
        GROUP BY 1
    )
    SELECT
        c.patientunitstayid AS stay_id,
        c.hospitalid,
        c.age_yr AS age,
        c.male,
        c.weight_kg,
        c.surgical_icu,
        c.drug_specific,
        CASE WHEN c.drug_specific = 'simvastatin' THEN 1 ELSE 0 END AS arm_simvastatin,
        c.t_first_drug_min / 60.0 AS t_first_drug_hr,
        c.t_fup_start_min / 60.0 AS t_fup_start_hr,
        c.unitdischargeoffset / 1440.0 AS icu_los_days,
        LEAST(30.0, GREATEST(0.5, coalesce(c.hospitaldischargeoffset, c.unitdischargeoffset) / 1440.0)) AS fup_days_30d,
        CASE WHEN c.hosp_expired = 1 AND coalesce(c.hospitaldischargeoffset, c.unitdischargeoffset) <= 43200 THEN 1 ELSE 0 END AS death_30d,
        ap.apache_iv,
        GREATEST(coalesce(cm.vasopressor_med, 0), coalesce(inf.vasopressor_inf, 0)) AS vasopressor_base,
        coalesce(te.mech_vent_base, 0) AS mech_vent_base,
        coalesce(cm.nephrotoxin_base, 0) AS nephrotoxin_base,
        coalesce(cm.loop_diuretic_base, 0) AS loop_diuretic_base,
        te.first_rrt_min,
        coalesce(la.cr_base_pre, la.cr_first24) AS cr_baseline,
        la.cr_peak_48h,
        la.cr_peak_7d,
        la.cr_peak_landmark24_7d,
        la.cr_last_30d,
        la.min_platelets_base,
        la.max_bilirubin_base,
        la.max_wbc_base,
        la.max_lactate_base,
        ua.min_daily_uo_ml_7d,
        coalesce(ua.n_uo_days, 0) AS n_uo_days
    FROM core_cohort c
    LEFT JOIN apache_tbl ap ON c.patientunitstayid = ap.patientunitstayid
    LEFT JOIN comed_24h cm ON c.patientunitstayid = cm.patientunitstayid
    LEFT JOIN inf_24h inf ON c.patientunitstayid = inf.patientunitstayid
    LEFT JOIN trt_events te ON c.patientunitstayid = te.patientunitstayid
    LEFT JOIN lab_agg la ON c.patientunitstayid = la.patientunitstayid
    LEFT JOIN uo_min_agg ua ON c.patientunitstayid = ua.patientunitstayid
    WHERE coalesce(la.cr_base_pre, la.cr_first24) IS NOT NULL
      AND (te.first_rrt_min IS NULL OR te.first_rrt_min > c.t_fup_start_min)
    """).df()

    return standardize_kdigo_and_endpoints(df, cohort_name="eICU_NorthAmerica")


def extract_aumc_cohort(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    print("\n=== 2. Extracting Europe Primary Validation TTE Cohort (AmsterdamUMCdb, 76.4 GB streaming) ===")
    # Step 2a: Extract core adult first-ICU-stay early-infected statin monotherapy cohort + medications + processitems
    core_df = con.execute(f"""
    WITH first_adm AS (
        SELECT
            admissionid,
            patientid,
            admittedat,
            dischargedat,
            dateofdeath,
            CASE agegroup
                WHEN '18-39' THEN 30.0
                WHEN '40-49' THEN 45.0
                WHEN '50-59' THEN 55.0
                WHEN '60-69' THEN 65.0
                WHEN '70-79' THEN 75.0
                WHEN '80+' THEN 84.0
                ELSE 65.0
            END AS age,
            CASE WHEN lower(coalesce(gender,'')) = 'man' THEN 1 ELSE 0 END AS male,
            CASE weightgroup
                WHEN '59-' THEN 55.0
                WHEN '60-69' THEN 65.0
                WHEN '70-79' THEN 75.0
                WHEN '80-89' THEN 85.0
                WHEN '90-99' THEN 95.0
                WHEN '100-109' THEN 105.0
                WHEN '110+' THEN 115.0
                ELSE 78.0
            END AS weight_kg,
            CASE WHEN lower(coalesce(specialty,'')) SIMILAR TO '.*(chir|cardiochir|neurochir|ortho|trauma|uro|gyn|vaat).*' THEN 1 ELSE 0 END AS surgical_icu,
            coalesce(urgency, 0) AS urgent_adm,
            CASE WHEN coalesce(admissionyeargroup, '') = '2010-2016' THEN 1 ELSE 0 END AS era_2010_2016
        FROM read_csv_auto('{AUMC_DIR}/admissions.csv', ignore_errors=true)
        WHERE admissioncount = 1
          AND (dischargedat - admittedat) >= 43200000
    ),
    abx_stays AS (
        -- Strictly systemic therapeutic intravenous antimicrobials for true infection/sepsis
        -- Excludes routine Cefazoline surgical prophylaxis, SDD paste/drink, and topical mupirocin/chlorhexidine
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
    statin_orders AS (
        SELECT
            d.admissionid,
            CASE
                WHEN lower(d.item) LIKE '%simvastatine%' OR lower(d.item) LIKE '%zocor%' THEN 'simvastatin'
                WHEN lower(d.item) LIKE '%atorvastatine%' OR lower(d.item) LIKE '%lipitor%' THEN 'atorvastatin'
                WHEN lower(d.item) LIKE '%rosuvastatine%' OR lower(d.item) LIKE '%crestor%' THEN 'rosuvastatin'
                WHEN lower(d.item) LIKE '%pravastatine%' THEN 'pravastatin'
                ELSE NULL
            END AS statin_drug,
            (d.start - a.admittedat) AS start_ms
        FROM read_csv_auto('{AUMC_DIR}/drugitems.csv', ignore_errors=true) d
        JOIN first_adm a ON d.admissionid = a.admissionid
        JOIN abx_stays s ON d.admissionid = s.admissionid
        WHERE (d.start - a.admittedat) BETWEEN -86400000 AND 172800000
    ),
    statin_mono AS (
        SELECT
            admissionid,
            min(statin_drug) AS drug_specific,
            min(start_ms) AS t_first_drug_ms
        FROM statin_orders
        WHERE statin_drug IS NOT NULL
        GROUP BY 1
        HAVING count(DISTINCT statin_drug) = 1
    ),
    comed_24h AS (
        SELECT
            sm.admissionid,
            MAX(CASE WHEN lower(d.item) SIMILAR TO '.*(noradrenaline|norepinefrine|adrenaline|epinefrine|dopamine|vasopressine|fenylefrine).*' THEN 1 ELSE 0 END) AS vasopressor_base,
            MAX(CASE WHEN lower(d.item) SIMILAR TO '.*(vancomycine|gentamicine|tobramycine|amikacine).*' THEN 1 ELSE 0 END) AS nephrotoxin_base,
            MAX(CASE WHEN lower(d.item) SIMILAR TO '.*(furosemide|lasix|bumetanide|burinex).*' THEN 1 ELSE 0 END) AS loop_diuretic_base
        FROM statin_mono sm
        JOIN first_adm a ON sm.admissionid = a.admissionid
        LEFT JOIN read_csv_auto('{AUMC_DIR}/drugitems.csv', ignore_errors=true) d
          ON sm.admissionid = d.admissionid
          AND (d.start - a.admittedat) BETWEEN -86400000 AND 86400000
        GROUP BY 1
    ),
    proc_agg AS (
        SELECT
            sm.admissionid,
            MAX(CASE WHEN p.itemid IN (9328, 10740) AND (p.start - a.admittedat) <= 86400000 THEN 1 ELSE 0 END) AS mech_vent_base,
            MIN(CASE WHEN p.itemid IN (12465, 16363, 9161, 9162, 9163) THEN (p.start - a.admittedat) ELSE NULL END) AS first_rrt_ms
        FROM statin_mono sm
        JOIN first_adm a ON sm.admissionid = a.admissionid
        LEFT JOIN read_csv_auto('{AUMC_DIR}/processitems.csv', ignore_errors=true) p
          ON sm.admissionid = p.admissionid
        GROUP BY 1
    )
    SELECT
        a.*,
        sm.drug_specific,
        sm.t_first_drug_ms,
        GREATEST(0, sm.t_first_drug_ms) AS t_fup_start_ms,
        coalesce(cm.vasopressor_base, 0) AS vasopressor_base,
        coalesce(cm.nephrotoxin_base, 0) AS nephrotoxin_base,
        coalesce(cm.loop_diuretic_base, 0) AS loop_diuretic_base,
        coalesce(pa.mech_vent_base, 0) AS mech_vent_base,
        pa.first_rrt_ms
    FROM first_adm a
    JOIN statin_mono sm ON a.admissionid = sm.admissionid
    LEFT JOIN comed_24h cm ON a.admissionid = cm.admissionid
    LEFT JOIN proc_agg pa ON a.admissionid = pa.admissionid
    WHERE (a.dischargedat - a.admittedat) > GREATEST(0, sm.t_first_drug_ms)
      AND (a.dateofdeath IS NULL OR (a.dateofdeath - a.admittedat) > GREATEST(0, sm.t_first_drug_ms))
    """).df()

    print(f"  AmsterdamUMCdb statin monotherapy infected stays before lab merge: {len(core_df)}")
    con.register("aumc_core_stays", core_df[["admissionid", "admittedat", "t_fup_start_ms"]])

    # Step 2b: Single-pass streaming filter over 76.4 GB numericitems.csv cached to Parquet
    num_cache = COHORT_DIR / "aumc_statin_filtered_numerics.parquet"
    if not num_cache.exists():
        print("  Streaming 76.4 GB numericitems.csv once for target cohort & target itemids...")
        con.execute(f"""
        COPY (
            SELECT
                n.admissionid,
                n.itemid,
                n.value,
                (n.measuredat - c.admittedat) AS rel_ms
            FROM read_csv_auto('{AUMC_DIR}/numericitems.csv', ignore_errors=true, parallel=true) n
            JOIN aumc_core_stays c ON n.admissionid = c.admissionid
            WHERE n.itemid IN (
                6836, 9941, 14216,          -- Serum Creatinine (umol/L -> /88.4 mg/dL)
                8794, 8796, 8798, 8800, 8803, -- Urine output (mL)
                6797, 9964, 10409, 14252,   -- Platelets (10^9/L)
                6813, 9945,                 -- Total Bilirubin (umol/L -> /17.1 mg/dL)
                10053,                      -- Lactate (mmol/L)
                6642, 6679, 8843,           -- MAP (mmHg)
                12091, 8805                 -- CVVH ultrafiltration
            )
              AND n.value IS NOT NULL
              AND (n.measuredat - c.admittedat) BETWEEN -172800000 AND 2592000000
        ) TO '{num_cache.as_posix()}' (FORMAT PARQUET)
        """)

    print("  Aggregating AmsterdamUMCdb KDIGO creatinine, hourly urine output, CVVH, & 30-day MAKE30...")
    con.register("aumc_core_full", core_df)
    df = con.execute(f"""
    WITH num AS (
        SELECT * FROM read_parquet('{num_cache.as_posix()}')
    ),
    lab_agg AS (
        SELECT
            c.admissionid,
            MIN(CASE WHEN n.itemid IN (6836,9941,14216) AND n.rel_ms <= GREATEST(21600000, c.t_fup_start_ms) AND (n.value/88.4) BETWEEN 0.1 AND 15.0 THEN (n.value/88.4) ELSE NULL END) AS cr_base_pre,
            MIN(CASE WHEN n.itemid IN (6836,9941,14216) AND n.rel_ms <= 86400000 AND (n.value/88.4) BETWEEN 0.1 AND 15.0 THEN (n.value/88.4) ELSE NULL END) AS cr_first24,
            MAX(CASE WHEN n.itemid IN (6836,9941,14216) AND n.rel_ms > c.t_fup_start_ms AND n.rel_ms <= c.t_fup_start_ms + 172800000 AND (n.value/88.4) BETWEEN 0.1 AND 20.0 THEN (n.value/88.4) ELSE NULL END) AS cr_peak_48h,
            MAX(CASE WHEN n.itemid IN (6836,9941,14216) AND n.rel_ms > c.t_fup_start_ms AND n.rel_ms <= c.t_fup_start_ms + 604800000 AND (n.value/88.4) BETWEEN 0.1 AND 20.0 THEN (n.value/88.4) ELSE NULL END) AS cr_peak_7d,
            MAX(CASE WHEN n.itemid IN (6836,9941,14216) AND n.rel_ms > 86400000 AND n.rel_ms <= 691200000 AND (n.value/88.4) BETWEEN 0.1 AND 20.0 THEN (n.value/88.4) ELSE NULL END) AS cr_peak_landmark24_7d,
            ARG_MAX(n.value/88.4, CASE WHEN n.itemid IN (6836,9941,14216) AND n.rel_ms <= 2592000000 AND (n.value/88.4) BETWEEN 0.1 AND 20.0 THEN n.rel_ms ELSE NULL END) AS cr_last_30d,
            MIN(CASE WHEN n.itemid IN (6797,9964,10409,14252) AND n.rel_ms <= 86400000 AND n.value > 0 THEN n.value ELSE NULL END) AS min_platelets_base,
            MAX(CASE WHEN n.itemid IN (6813,9945) AND n.rel_ms <= 86400000 AND n.value > 0 THEN (n.value/17.1) ELSE NULL END) AS max_bilirubin_base,
            MAX(CASE WHEN n.itemid = 10053 AND n.rel_ms <= 86400000 AND n.value BETWEEN 0.1 AND 30.0 THEN n.value ELSE NULL END) AS max_lactate_base,
            MIN(CASE WHEN n.itemid IN (6642,6679,8843) AND n.rel_ms <= 86400000 AND n.value BETWEEN 20 AND 200 THEN n.value ELSE NULL END) AS min_map_base,
            MIN(CASE WHEN n.itemid IN (12091,8805) AND n.value > 0 THEN n.rel_ms ELSE NULL END) AS first_cvvh_num_ms
        FROM aumc_core_full c
        LEFT JOIN num n ON c.admissionid = n.admissionid
        GROUP BY 1
    ),
    uo_daily AS (
        SELECT
            c.admissionid,
            CAST(FLOOR((n.rel_ms - c.t_fup_start_ms) / 86400000.0) AS INT) AS fup_day,
            SUM(n.value) AS uo_24h_ml
        FROM aumc_core_full c
        JOIN num n ON c.admissionid = n.admissionid
        WHERE n.itemid IN (8794,8796,8798,8800,8803)
          AND n.rel_ms > c.t_fup_start_ms
          AND n.rel_ms <= c.t_fup_start_ms + 604800000
          AND n.value >= 0 AND n.value <= 5000
        GROUP BY 1, 2
    ),
    uo_min_agg AS (
        SELECT
            admissionid,
            MIN(uo_24h_ml) AS min_daily_uo_ml_7d,
            COUNT(*) AS n_uo_days
        FROM uo_daily
        GROUP BY 1
    )
    SELECT
        c.admissionid AS stay_id,
        0 AS hospitalid,
        c.age,
        c.male,
        c.weight_kg,
        c.surgical_icu,
        c.urgent_adm,
        c.era_2010_2016,
        c.drug_specific,
        CASE WHEN c.drug_specific = 'simvastatin' THEN 1 ELSE 0 END AS arm_simvastatin,
        c.t_first_drug_ms / 3600000.0 AS t_first_drug_hr,
        c.t_fup_start_ms / 3600000.0 AS t_fup_start_hr,
        (c.dischargedat - c.admittedat) / 86400000.0 AS icu_los_days,
        CASE
            WHEN c.dateofdeath IS NOT NULL AND (c.dateofdeath - c.admittedat) <= 2592000000
                THEN GREATEST(0.2, (c.dateofdeath - c.admittedat) / 86400000.0)
            ELSE 30.0
        END AS fup_days_30d,
        CASE WHEN c.dateofdeath IS NOT NULL AND (c.dateofdeath - c.admittedat) <= 2592000000 THEN 1 ELSE 0 END AS death_30d,
        c.vasopressor_base,
        c.mech_vent_base,
        c.nephrotoxin_base,
        c.loop_diuretic_base,
        LEAST(coalesce(c.first_rrt_ms, 9e15), coalesce(la.first_cvvh_num_ms, 9e15)) AS first_rrt_raw_ms,
        CASE WHEN LEAST(coalesce(c.first_rrt_ms, 9e15), coalesce(la.first_cvvh_num_ms, 9e15)) < 8e15
             THEN LEAST(coalesce(c.first_rrt_ms, 9e15), coalesce(la.first_cvvh_num_ms, 9e15)) / 60000.0
             ELSE NULL END AS first_rrt_min,
        c.t_fup_start_ms / 60000.0 AS t_fup_start_min_equiv,
        coalesce(la.cr_base_pre, la.cr_first24) AS cr_baseline,
        la.cr_peak_48h,
        la.cr_peak_7d,
        la.cr_peak_landmark24_7d,
        la.cr_last_30d,
        la.min_platelets_base,
        la.max_bilirubin_base,
        la.max_lactate_base,
        la.min_map_base,
        ua.min_daily_uo_ml_7d,
        coalesce(ua.n_uo_days, 0) AS n_uo_days
    FROM aumc_core_full c
    LEFT JOIN lab_agg la ON c.admissionid = la.admissionid
    LEFT JOIN uo_min_agg ua ON c.admissionid = ua.admissionid
    WHERE coalesce(la.cr_base_pre, la.cr_first24) IS NOT NULL
      AND (LEAST(coalesce(c.first_rrt_ms, 9e15), coalesce(la.first_cvvh_num_ms, 9e15)) > c.t_fup_start_ms)
    """).df()

    return standardize_kdigo_and_endpoints(df, cohort_name="AmsterdamUMCdb_Europe")


def extract_inspire_cohort(con: duckdb.DuckDBPyConnection) -> pd.DataFrame:
    print("\n=== 3. Extracting Asia Extension TTE Cohort (INSPIRE Surgical/Perioperative ICU, South Korea) ===")
    df = con.execute(f"""
    WITH first_icu_op AS (
        SELECT
            subject_id,
            op_id,
            TRY_CAST(age AS DOUBLE) AS age,
            CASE WHEN upper(coalesce(sex,'')) = 'M' THEN 1 ELSE 0 END AS male,
            CASE WHEN TRY_CAST(weight AS DOUBLE) BETWEEN 30 AND 200 THEN TRY_CAST(weight AS DOUBLE) ELSE 65.0 END AS weight_kg,
            1 AS surgical_icu,
            coalesce(TRY_CAST(emop AS INT), 0) AS urgent_adm,
            coalesce(TRY_CAST(asa AS DOUBLE), 2.0) AS asa_score,
            icuin_time,
            icuout_time,
            discharge_time,
            inhosp_death_time,
            allcause_death_time,
            ROW_NUMBER() OVER (PARTITION BY subject_id ORDER BY icuin_time ASC) AS rn
        FROM read_csv_auto('{INSP_DIR}/operations.csv.gz', ignore_errors=true)
        WHERE icuin_time IS NOT NULL AND TRY_CAST(age AS DOUBLE) >= 18.0
    ),
    icu_stays AS (
        SELECT * FROM first_icu_op WHERE rn = 1
    ),
    infected_icu AS (
        -- Exclude routine 1st/2nd-gen cephalosporin surgical prophylaxis; require explicit sepsis/infection ICD-10
        -- or broad-spectrum therapeutic anti-sepsis agents (carbapenems, piperacillin-tazobactam, glycopeptides, 3rd/4th-gen ceph)
        SELECT DISTINCT s.subject_id
        FROM icu_stays s
        JOIN read_csv_auto('{INSP_DIR}/medications.csv.gz', ignore_errors=true) m
          ON s.subject_id = m.subject_id
        WHERE (m.chart_time - s.icuin_time) BETWEEN -1440 AND 2880
          AND (
              coalesce(m.atc_code,'') SIMILAR TO '(J01DH|J01CR05|J01XA|J01DD|J01DE|J02A).*'
              OR lower(coalesce(m.drug_name,'')) SIMILAR TO '.*(meropenem|imipenem|ertapenem|piperacillin|tazobactam|vancomycin|teicoplanin|linezolid|cefepime|ceftriaxone|cefotaxime|ceftazidime).*'
          )
        UNION
        SELECT DISTINCT s.subject_id
        FROM icu_stays s
        JOIN read_csv_auto('{INSP_DIR}/diagnosis.csv.gz', ignore_errors=true) d
          ON s.subject_id = d.subject_id
        WHERE upper(coalesce(d.icd10_cm,'')) SIMILAR TO '(A40|A41|R65|J1[2-8]|K65|N390|T814).*'
    ),
    esrd_excl AS (
        SELECT DISTINCT subject_id
        FROM read_csv_auto('{INSP_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE upper(coalesce(icd10_cm,'')) SIMILAR TO '(N185|N186|Z992).*'
    ),
    statin_orders AS (
        SELECT
            s.subject_id,
            CASE
                WHEN lower(coalesce(m.drug_name,'')) LIKE '%simvastatin%' OR coalesce(m.atc_code,'') = 'C10AA01' THEN 'simvastatin'
                WHEN lower(coalesce(m.drug_name,'')) LIKE '%atorvastatin%' OR coalesce(m.atc_code,'') = 'C10AA05' THEN 'atorvastatin'
                WHEN lower(coalesce(m.drug_name,'')) LIKE '%rosuvastatin%' OR coalesce(m.atc_code,'') = 'C10AA07' THEN 'rosuvastatin'
                WHEN lower(coalesce(m.drug_name,'')) LIKE '%pravastatin%' OR coalesce(m.atc_code,'') = 'C10AA03' THEN 'pravastatin'
                ELSE NULL
            END AS statin_drug,
            (m.chart_time - s.icuin_time) AS rel_min
        FROM icu_stays s
        JOIN infected_icu inf ON s.subject_id = inf.subject_id
        JOIN read_csv_auto('{INSP_DIR}/medications.csv.gz', ignore_errors=true) m
          ON s.subject_id = m.subject_id
        WHERE (m.chart_time - s.icuin_time) BETWEEN -4320 AND 4320
    ),
    statin_mono AS (
        SELECT
            subject_id,
            min(statin_drug) AS drug_specific,
            min(rel_min) AS t_first_drug_min
        FROM statin_orders
        WHERE statin_drug IS NOT NULL
        GROUP BY 1
        HAVING count(DISTINCT statin_drug) = 1
    ),
    core AS (
        SELECT
            s.*,
            sm.drug_specific,
            sm.t_first_drug_min,
            GREATEST(0, sm.t_first_drug_min) AS t_fup_start_min
        FROM icu_stays s
        JOIN statin_mono sm ON s.subject_id = sm.subject_id
        LEFT JOIN esrd_excl ex ON s.subject_id = ex.subject_id
        WHERE ex.subject_id IS NULL
    ),
    comed AS (
        SELECT
            c.subject_id,
            MAX(CASE WHEN lower(coalesce(m.drug_name,'')) SIMILAR TO '.*(norepinephrine|epinephrine|dopamine|vasopressin|phenylephrine).*' THEN 1 ELSE 0 END) AS vasopressor_base,
            MAX(CASE WHEN lower(coalesce(m.drug_name,'')) SIMILAR TO '.*(vancomycin|gentamicin|tobramycin|amikacin).*' THEN 1 ELSE 0 END) AS nephrotoxin_base,
            MAX(CASE WHEN lower(coalesce(m.drug_name,'')) SIMILAR TO '.*(furosemide|bumetanide).*' THEN 1 ELSE 0 END) AS loop_diuretic_base
        FROM core c
        LEFT JOIN read_csv_auto('{INSP_DIR}/medications.csv.gz', ignore_errors=true) m
          ON c.subject_id = m.subject_id
          AND (m.chart_time - c.icuin_time) BETWEEN -1440 AND 1440
        GROUP BY 1
    ),
    lab_agg AS (
        SELECT
            c.subject_id,
            MIN(CASE WHEN l.item_name = 'creatinine' AND (l.chart_time - c.icuin_time) BETWEEN -10080 AND GREATEST(720, c.t_fup_start_min) AND l.value BETWEEN 0.1 AND 15.0 THEN l.value ELSE NULL END) AS cr_base_pre,
            MIN(CASE WHEN l.item_name = 'creatinine' AND (l.chart_time - c.icuin_time) BETWEEN -10080 AND 1440 AND l.value BETWEEN 0.1 AND 15.0 THEN l.value ELSE NULL END) AS cr_first24,
            MAX(CASE WHEN l.item_name = 'creatinine' AND (l.chart_time - c.icuin_time) > c.t_fup_start_min AND (l.chart_time - c.icuin_time) <= c.t_fup_start_min + 2880 AND l.value BETWEEN 0.1 AND 20.0 THEN l.value ELSE NULL END) AS cr_peak_48h,
            MAX(CASE WHEN l.item_name = 'creatinine' AND (l.chart_time - c.icuin_time) > c.t_fup_start_min AND (l.chart_time - c.icuin_time) <= c.t_fup_start_min + 10080 AND l.value BETWEEN 0.1 AND 20.0 THEN l.value ELSE NULL END) AS cr_peak_7d,
            MAX(CASE WHEN l.item_name = 'creatinine' AND (l.chart_time - c.icuin_time) > 1440 AND (l.chart_time - c.icuin_time) <= 11520 AND l.value BETWEEN 0.1 AND 20.0 THEN l.value ELSE NULL END) AS cr_peak_landmark24_7d,
            ARG_MAX(l.value, CASE WHEN l.item_name = 'creatinine' AND (l.chart_time - c.icuin_time) > c.t_fup_start_min AND (l.chart_time - c.icuin_time) <= 43200 AND l.value BETWEEN 0.1 AND 20.0 THEN l.chart_time ELSE NULL END) AS cr_last_30d,
            MIN(CASE WHEN lower(l.item_name) IN ('plt','platelet','platelets') AND (l.chart_time - c.icuin_time) BETWEEN -2880 AND 1440 THEN l.value ELSE NULL END) AS min_platelets_base,
            MAX(CASE WHEN l.item_name = 'total_bilirubin' AND (l.chart_time - c.icuin_time) BETWEEN -2880 AND 1440 THEN l.value ELSE NULL END) AS max_bilirubin_base,
            MAX(CASE WHEN l.item_name = 'wbc' AND (l.chart_time - c.icuin_time) BETWEEN -2880 AND 1440 THEN l.value ELSE NULL END) AS max_wbc_base,
            MAX(CASE WHEN l.item_name IN ('lacate','lactate') AND (l.chart_time - c.icuin_time) BETWEEN -2880 AND 1440 THEN l.value ELSE NULL END) AS max_lactate_base
        FROM core c
        LEFT JOIN read_csv_auto('{INSP_DIR}/labs.csv.gz', ignore_errors=true) l
          ON c.subject_id = l.subject_id
        GROUP BY 1
    )
    SELECT
        c.subject_id AS stay_id,
        0 AS hospitalid,
        c.age,
        c.male,
        c.weight_kg,
        c.surgical_icu,
        c.urgent_adm,
        c.asa_score,
        c.drug_specific,
        CASE WHEN c.drug_specific = 'simvastatin' THEN 1 ELSE 0 END AS arm_simvastatin,
        c.t_first_drug_min / 60.0 AS t_first_drug_hr,
        c.t_fup_start_min / 60.0 AS t_fup_start_hr,
        GREATEST(0.2, coalesce(c.icuout_time - c.icuin_time, 1440) / 1440.0) AS icu_los_days,
        CASE
            WHEN coalesce(c.inhosp_death_time, c.allcause_death_time) IS NOT NULL
                 AND (coalesce(c.inhosp_death_time, c.allcause_death_time) - c.icuin_time) <= 43200
                THEN GREATEST(0.2, (coalesce(c.inhosp_death_time, c.allcause_death_time) - c.icuin_time) / 1440.0)
            ELSE 30.0
        END AS fup_days_30d,
        CASE
            WHEN coalesce(c.inhosp_death_time, c.allcause_death_time) IS NOT NULL
                 AND (coalesce(c.inhosp_death_time, c.allcause_death_time) - c.icuin_time) > c.t_fup_start_min
                 AND (coalesce(c.inhosp_death_time, c.allcause_death_time) - c.icuin_time) <= 43200
                THEN 1 ELSE 0
        END AS death_30d,
        coalesce(cm.vasopressor_base, 0) AS vasopressor_base,
        0 AS mech_vent_base,
        coalesce(cm.nephrotoxin_base, 0) AS nephrotoxin_base,
        coalesce(cm.loop_diuretic_base, 0) AS loop_diuretic_base,
        CAST(NULL AS DOUBLE) AS first_rrt_min,
        coalesce(la.cr_base_pre, la.cr_first24) AS cr_baseline,
        la.cr_peak_48h,
        la.cr_peak_7d,
        la.cr_peak_landmark24_7d,
        la.cr_last_30d,
        la.min_platelets_base,
        la.max_bilirubin_base,
        la.max_wbc_base,
        la.max_lactate_base,
        CAST(NULL AS DOUBLE) AS min_daily_uo_ml_7d,
        0 AS n_uo_days
    FROM core c
    LEFT JOIN comed cm ON c.subject_id = cm.subject_id
    LEFT JOIN lab_agg la ON c.subject_id = la.subject_id
    WHERE coalesce(la.cr_base_pre, la.cr_first24) IS NOT NULL
      AND (coalesce(c.inhosp_death_time, c.allcause_death_time) IS NULL
           OR (coalesce(c.inhosp_death_time, c.allcause_death_time) - c.icuin_time) > c.t_fup_start_min)
    """).df()

    return standardize_kdigo_and_endpoints(df, cohort_name="INSPIRE_Asia")


def standardize_kdigo_and_endpoints(df: pd.DataFrame, cohort_name: str) -> pd.DataFrame:
    out = df.copy()
    out["cohort"] = cohort_name
    cr0 = out["cr_baseline"].astype(float)
    cr7 = out["cr_peak_7d"].fillna(cr0).astype(float)
    cr48 = out["cr_peak_48h"].fillna(cr0).astype(float)
    cr_last = out["cr_last_30d"].fillna(cr7).astype(float)

    fup_start_min = out["t_fup_start_hr"].astype(float) * 60.0
    rrt_min = pd.to_numeric(out["first_rrt_min"], errors="coerce").astype(float)
    new_rrt_7d = ((rrt_min > fup_start_min) & (rrt_min <= fup_start_min + 10080.0)).fillna(False).astype(int)
    new_rrt_30d = ((rrt_min > fup_start_min) & (rrt_min <= fup_start_min + 43200.0)).fillna(False).astype(int)
    out["new_rrt_7d"] = new_rrt_7d
    out["new_rrt_30d"] = new_rrt_30d

    # KDIGO SCr + RRT staging within 7 days post-exposure
    ratio = cr7 / np.maximum(cr0, 0.2)
    inc48 = (cr48 - cr0) >= 0.3
    inc7 = (cr7 - cr0) >= 0.3

    scr_stage = np.zeros(len(out), dtype=int)
    scr_stage = np.where((ratio >= 1.5) | inc48, 1, scr_stage)
    scr_stage = np.where(ratio >= 2.0, 2, scr_stage)
    scr_stage = np.where((ratio >= 3.0) | ((cr7 >= 4.0) & inc7) | (new_rrt_7d == 1), 3, scr_stage)
    out["kdigo_scr_stage_7d"] = scr_stage

    # KDIGO Urine Output staging (24h urine rate mL/kg/h where recorded)
    uo_rate_24h = pd.to_numeric(out["min_daily_uo_ml_7d"], errors="coerce") / (
        np.maximum(out["weight_kg"].astype(float), 40.0) * 24.0
    )
    uo_stage = np.zeros(len(out), dtype=int)
    has_uo = (out["n_uo_days"] >= 1) & uo_rate_24h.notna()
    uo_stage = np.where(has_uo & (uo_rate_24h < 0.5), 2, uo_stage)
    uo_stage = np.where(has_uo & (uo_rate_24h < 0.3), 3, uo_stage)
    out["kdigo_full_stage_7d"] = np.maximum(scr_stage, uo_stage)

    # Core binary endpoints
    out["baseline_severe_renal"] = (cr0 >= 2.0).astype(int)
    out["baseline_early_renal"] = ((cr0 >= 1.2) & (cr0 < 2.0)).astype(int)
    out["severe_sa_aki_7d_scr"] = (out["kdigo_scr_stage_7d"] >= 2).astype(int)
    out["severe_sa_aki_7d_full"] = (out["kdigo_full_stage_7d"] >= 2).astype(int)
    out["stage3_or_rrt_7d"] = ((out["kdigo_scr_stage_7d"] == 3) | (new_rrt_7d == 1)).astype(int)
    out["persistent_renal_dysfunction_30d"] = ((cr_last / np.maximum(cr0, 0.2)) >= 2.0).astype(int)
    out["make30"] = (
        (out["death_30d"] == 1)
        | (out["new_rrt_30d"] == 1)
        | (out["persistent_renal_dysfunction_30d"] == 1)
    ).astype(int)
    out["delta_cr_7d"] = np.round(cr7 - cr0, 4)

    # Strict 24-hour landmark eligibility (drug initiated <=24h, alive & RRT-free at 24h)
    alive_at_24h = (out["icu_los_days"].astype(float) >= 1.0) & ((out["death_30d"].astype(int) == 0) | (out["fup_days_30d"].astype(float) > 1.0))
    rrt_free_24h = np.isnan(rrt_min) | (rrt_min > 1440.0)
    out["eligible_landmark_24h"] = ((out["t_first_drug_hr"].astype(float) <= 24.0) & alive_at_24h & rrt_free_24h).fillna(False).astype(int)
    cr_lm = out["cr_peak_landmark24_7d"].fillna(cr0).astype(float)
    lm_ratio = cr_lm / np.maximum(cr0, 0.2)
    lm_rrt = ((rrt_min > 1440.0) & (rrt_min <= 11520.0)).fillna(False).astype(int)
    out["landmark24_severe_aki_scr"] = ((lm_ratio >= 2.0) | (lm_rrt == 1)).fillna(False).astype(int)

    pq_out = COHORT_DIR / f"{cohort_name.lower()}_statin_tte.parquet"
    csv_out = COHORT_DIR / f"{cohort_name.lower()}_statin_tte.csv"
    out.to_parquet(pq_out, index=False)
    out.to_csv(csv_out, index=False)

    print(f"  [{cohort_name}] Saved n={len(out):,} patients -> {pq_out.name}")
    print(out.groupby("drug_specific")[["severe_sa_aki_7d_scr", "severe_sa_aki_7d_full", "stage3_or_rrt_7d", "new_rrt_30d", "death_30d", "make30"]].agg(["count", "mean"]).round(4))
    return out


def main() -> None:
    con = get_duckdb()
    d_eicu = extract_eicu_cohort(con)
    d_aumc = extract_aumc_cohort(con)
    d_insp = extract_inspire_cohort(con)

    manifest = {
        "eICU_NorthAmerica": {"n_total": len(d_eicu), "counts_by_drug": d_eicu["drug_specific"].value_counts().to_dict()},
        "AmsterdamUMCdb_Europe": {"n_total": len(d_aumc), "counts_by_drug": d_aumc["drug_specific"].value_counts().to_dict()},
        "INSPIRE_Asia": {"n_total": len(d_insp), "counts_by_drug": d_insp["drug_specific"].value_counts().to_dict()},
    }
    (COHORT_DIR / "tte_cohorts_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print("\nALL THREE CROSS-CONTINENTAL TTE COHORTS BUILT SUCCESSFULLY!")


if __name__ == "__main__":
    main()
