"""
Stage 4E (Round-2 Sensitivity): Continuous-Infusion Sedative Active Comparator
Evaluates Trial 2B: Propofol (Regime III: Immune-Only) vs Midazolam (Regime I: Dual-Axis,
continuous ICU sedative free of single-bolus emergent-intubation etomidate crossover)
across North America (eICU-CRD), Europe (AmsterdamUMCdb), and Asia (INSPIRE).
"""

from __future__ import annotations

import os

import importlib.util
import json
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
OUT_DIR = PROJECT_ROOT / "05_multicenter_tte" / "outputs"
COHORT_DIR = PROJECT_ROOT / "05_multicenter_tte" / "cohorts"
TBL_DIR = PROJECT_ROOT / "06_figures_tables" / "tables"

EICU_DIR = Path(os.environ.get("SA_AKI_EICU_DIR", PROJECT_ROOT / "data_controlled" / "eicu")).as_posix()
AUMC_DIR = Path(os.environ.get("SA_AKI_AMSTERDAM_DIR", PROJECT_ROOT / "data_controlled" / "amsterdamUMCdb")).as_posix()
INSP_DIR = Path(os.environ.get("SA_AKI_INSPIRE_DIR", PROJECT_ROOT / "data_controlled" / "inspire")).as_posix()

_spec3 = importlib.util.spec_from_file_location("t3mod", PROJECT_ROOT / "05_multicenter_tte" / "03_extract_and_model_dual_axis_trials.py")
t3 = importlib.util.module_from_spec(_spec3)
assert _spec3.loader is not None
_spec3.loader.exec_module(t3)


def main() -> None:
    con = t3.get_duckdb()
    # First check exact midazolam HICLs in eICU admissionDrug/medication
    m_hicls = con.execute(f"""
        SELECT DISTINCT drughiclseqno
        FROM read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true)
        WHERE regexp_matches(lower(coalesce(drugname,'')), 'midazolam|versed') AND drughiclseqno IS NOT NULL
    """).df()["drughiclseqno"].dropna().astype(int).tolist()
    # Verify purity >= 85%
    pure_m = []
    for h in m_hicls:
        chk = con.execute(f"""
            SELECT AVG(CASE WHEN regexp_matches(lower(coalesce(drugname,'')), 'midazolam|versed') THEN 1.0 ELSE 0.0 END) AS pur, COUNT(*) AS n
            FROM read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true)
            WHERE drughiclseqno = {h} AND drugname IS NOT NULL AND trim(drugname) != ''
        """).df().iloc[0]
        if chk["n"] >= 20 and chk["pur"] >= 0.85:
            pure_m.append(h)
    m_hicl_str = ",".join(map(str, pure_m)) if pure_m else "-1"
    print(f"Verified Midazolam eICU HICLs: {m_hicl_str}")

    # Contrast: Midazolam (Regime I, arm_A=1) vs Propofol (Regime III, arm_B=0)
    print("Extracting Trial 2B (Midazolam [Regime I] vs Propofol [Regime III]) in eICU-CRD & INSPIRE...")
    e_df = t3.extract_eicu_pair_itt(
        con,
        "Trial2B_Midazolam_vs_Propofol",
        a_regex="midazolam|versed",
        a_hicls=m_hicl_str,
        b_regex="propofol|diprivan",
        b_hicls="4842",
        include_infusion=True,
    )
    i_df = t3.extract_inspire_pair_itt(
        con,
        "Trial2B_Midazolam_vs_Propofol",
        a_regex="midazolam|dormicum",
        b_regex="propofol|diprivan",
    )

    # Also extract AmsterdamUMCdb using cached numericitems where available (or fast scan)
    print("Extracting Trial 2B (Midazolam vs Propofol) in AmsterdamUMCdb...")
    stays_a = con.execute(f"""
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
            MIN(CASE WHEN lower(d.item) SIMILAR TO '.*(midazolam|dormicum).*' THEN (d.start - a.admittedat) ELSE NULL END) AS t_mid_ms,
            MIN(CASE WHEN lower(d.item) SIMILAR TO '.*(propofol|diprivan).*' THEN (d.start - a.admittedat) ELSE NULL END) AS t_prop_ms,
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
    SELECT a.*, dt.t_mid_ms, dt.t_prop_ms,
           dt.vasopressor_base, dt.nephrotoxin_base, dt.loop_diuretic_base,
           coalesce(p.mech_vent_base, 0.0) AS mech_vent_base,
           (p.first_rrt_ms - a.admittedat) AS rel_rrt_ms
    FROM first_adm a JOIN dtimes dt ON a.admissionid = dt.admissionid
    LEFT JOIN proc p ON a.admissionid = p.admissionid
    WHERE (dt.t_mid_ms IS NOT NULL OR dt.t_prop_ms IS NOT NULL)
    """).df()

    con.register("aumc_t2b_stays", stays_a[["admissionid", "admittedat"]])
    t2b_pq = COHORT_DIR / "aumc_trial2b_midazolam_numerics.parquet"
    if not t2b_pq.exists():
        con.execute(f"""
        COPY (
            SELECT n.admissionid, n.itemid, n.value, (n.measuredat - s.admittedat) AS rel_ms
            FROM read_csv_auto('{AUMC_DIR}/numericitems.csv', ignore_errors=true, parallel=true) n
            JOIN aumc_t2b_stays s ON n.admissionid = s.admissionid
            WHERE n.itemid IN (6836,9941,14216, 6797,9964,10409,14252, 6813,9945, 10053)
              AND n.value IS NOT NULL
              AND (n.measuredat - s.admittedat) BETWEEN -172800000 AND 2592000000
        ) TO '{t2b_pq.as_posix()}' (FORMAT PARQUET)
        """)
    labs_a = con.execute(f"""
    SELECT admissionid,
        MIN(CASE WHEN itemid IN (6836,9941,14216) AND rel_ms <= 86400000 AND (value/88.4) BETWEEN 0.1 AND 15.0 THEN (value/88.4) ELSE NULL END) AS cr_baseline,
        MAX(CASE WHEN itemid IN (6836,9941,14216) AND rel_ms > 43200000 AND rel_ms <= 604800000 AND (value/88.4) BETWEEN 0.1 AND 20.0 THEN (value/88.4) ELSE NULL END) AS cr_peak_7d,
        MAX(CASE WHEN itemid IN (6836,9941,14216) AND rel_ms > 86400000 AND rel_ms <= 691200000 AND (value/88.4) BETWEEN 0.1 AND 20.0 THEN (value/88.4) ELSE NULL END) AS cr_peak_lm24_7d,
        ARG_MAX(value/88.4, CASE WHEN itemid IN (6836,9941,14216) AND rel_ms <= 2592000000 AND (value/88.4) BETWEEN 0.1 AND 20.0 THEN rel_ms ELSE NULL END) AS cr_last_30d,
        MIN(CASE WHEN itemid IN (6797,9964,10409,14252) AND rel_ms <= 86400000 AND value > 0 THEN value ELSE NULL END) AS min_platelets_base,
        MAX(CASE WHEN itemid IN (6813,9945) AND rel_ms <= 86400000 AND value > 0 THEN (value/17.1) ELSE NULL END) AS max_bilirubin_base,
        MAX(CASE WHEN itemid = 10053 AND rel_ms <= 86400000 AND value BETWEEN 0.1 AND 30.0 THEN value ELSE NULL END) AS max_lactate_base
    FROM read_parquet('{t2b_pq.as_posix()}')
    GROUP BY 1
    """).df()
    m = pd.merge(stays_a, labs_a, on="admissionid")
    m = m[m["cr_baseline"].notna() & (m["cr_baseline"] < 2.0)].copy()
    m = m[m["rel_rrt_ms"].isna() | (m["rel_rrt_ms"] > 43200000)].copy()
    is_a = m["t_mid_ms"].notna() & (m["t_prop_ms"].isna() | (m["t_mid_ms"] < m["t_prop_ms"]))
    is_b = m["t_prop_ms"].notna() & (m["t_mid_ms"].isna() | (m["t_prop_ms"] < m["t_mid_ms"]))
    a_df = m[is_a | is_b].copy()
    a_df["stay_id"] = a_df["admissionid"]
    a_df["arm_treated"] = is_a[is_a | is_b].astype(int)
    a_df["monotherapy_no_switch"] = (a_df["t_mid_ms"].isna() | a_df["t_prop_ms"].isna()).astype(int)
    a_df["liver_disease_base"] = ((a_df["liver_spec"] == 1.0) | (a_df["max_bilirubin_base"].fillna(0.0) >= 2.0)).astype(float)
    t_first = np.where(a_df["arm_treated"] == 1, a_df["t_mid_ms"], a_df["t_prop_ms"])
    a_df["t_first_drug_hr"] = t_first / 3600000.0
    a_df["cr_peak_7d"] = a_df["cr_peak_7d"].fillna(a_df["cr_baseline"])
    a_df["cr_peak_lm24_7d"] = a_df["cr_peak_lm24_7d"].fillna(a_df["cr_baseline"])
    a_df["cr_last_30d"] = a_df["cr_last_30d"].fillna(a_df["cr_peak_7d"])
    a_df["rrt_7d"] = (a_df["rel_rrt_ms"].notna() & (a_df["rel_rrt_ms"] > 43200000) & (a_df["rel_rrt_ms"] <= 604800000)).astype(int)
    a_df["rrt_lm24_7d"] = (a_df["rel_rrt_ms"].notna() & (a_df["rel_rrt_ms"] > 86400000) & (a_df["rel_rrt_ms"] <= 691200000)).astype(int)
    a_df["rrt_30d"] = (a_df["rel_rrt_ms"].notna() & (a_df["rel_rrt_ms"] > 43200000) & (a_df["rel_rrt_ms"] <= 2592000000)).astype(int)
    a_df["death_30d"] = (a_df["dateofdeath"].notna() & ((a_df["dateofdeath"] - a_df["admittedat"]) > 43200000) & ((a_df["dateofdeath"] - a_df["admittedat"]) <= 2592000000)).astype(int)
    a_df["severe_sa_aki_7d_scr"] = (((a_df["cr_peak_7d"] / np.maximum(a_df["cr_baseline"], 0.2)) >= 2.0) | (a_df["rrt_7d"] == 1)).astype(int)
    a_df["stage3_or_rrt_7d"] = (((a_df["cr_peak_7d"] / np.maximum(a_df["cr_baseline"], 0.2)) >= 3.0) | (a_df["rrt_7d"] == 1)).astype(int)
    a_df["make30"] = ((a_df["death_30d"] == 1) | (a_df["rrt_30d"] == 1) | ((a_df["cr_last_30d"] / np.maximum(a_df["cr_baseline"], 0.2)) >= 2.0)).astype(int)
    alive_24h = ((a_df["dischargedat"] - a_df["admittedat"]) >= 86400000) & (a_df["dateofdeath"].isna() | ((a_df["dateofdeath"] - a_df["admittedat"]) > 86400000))
    rrt_free_24h = a_df["rel_rrt_ms"].isna() | (a_df["rel_rrt_ms"] > 86400000)
    a_df["eligible_landmark_24h"] = ((a_df["t_first_drug_hr"] <= 24.0) & alive_24h & rrt_free_24h).fillna(False).astype(int)
    a_df["landmark24_severe_aki_scr"] = (((a_df["cr_peak_lm24_7d"] / np.maximum(a_df["cr_baseline"], 0.2)) >= 2.0) | (a_df["rrt_lm24_7d"] == 1)).astype(int)
    a_df["cohort"] = "AmsterdamUMCdb_Europe"
    a_df["trial_id"] = "Trial2B_Midazolam_vs_Propofol"

    eps = [
        ("severe_sa_aki_7d_scr", "7-Day Severe SA-AKI (SCr/RRT)"),
        ("stage3_or_rrt_7d", "Stage 3 SA-AKI or New RRT"),
        ("make30", "MAKE30"),
        ("death_30d", "30-Day / Hospital Mortality"),
    ]
    lm_eps = [
        ("landmark24_severe_aki_scr", "24h Landmark Severe SA-AKI"),
        ("death_30d", "24h Landmark 30-Day Mortality"),
    ]
    ef, mt, _ = t3.evaluate_trial_across_cohorts("Trial2B_Midazolam_vs_Propofol", "Midazolam (Regime I) vs Propofol (Regime III)", "Regime I vs Regime III", [e_df, a_df, i_df], eps, save_weighted=False)
    lm_list = [d[d["eligible_landmark_24h"] == 1].copy() for d in [e_df, a_df, i_df]]
    lef, lmt, _ = t3.evaluate_trial_across_cohorts("Trial2B_Midazolam_vs_Propofol_Landmark24h", "Midazolam vs Propofol [24h Landmark]", "Regime I vs Regime III", lm_list, lm_eps, save_weighted=False)

    out_meta = pd.DataFrame(mt + lmt)
    out_meta.to_csv(OUT_DIR / "trial2b_midazolam_vs_propofol_meta.csv", index=False, encoding="utf-8-sig")
    out_meta.to_csv(TBL_DIR / "TableS5C_ContinuousSedative_Midazolam_vs_Propofol.csv", index=False, encoding="utf-8-sig")
    print("\n=== TRIAL 2B: CONTINUOUS SEDATIVE SENSITIVITY (MIDAZOLAM [Regime I] vs PROPOFOL [Regime III]) ===")
    print(out_meta[["trial_id", "endpoint", "k_cohorts", "total_treated_n", "total_comparator_n", "pooled_RE_effect", "pooled_RE_CI95_lo", "pooled_RE_CI95_hi", "pooled_RE_p", "I2_pct"]].to_string(index=False))


if __name__ == "__main__":
    main()
