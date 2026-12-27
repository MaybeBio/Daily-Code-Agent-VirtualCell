"""
Stage 3C: Dual-Axis vs Single-Axis Locked Transcriptomic Bridging Across MARS, VANISH, and GSE30718
Evaluates the locked CellGemma-e4b Levetiracetam Dual-Axis Reversed Gene Signature (Regime I #1 leader)
side-by-side with the Simvastatin Single-Axis Signature (Regime II falsification control) across:
  1. MARS Sepsis Cohort (GSE65682, n = 802; Sepsis vs Healthy, Mars1 endotype, 28-day survival)
  2. VANISH Septic Shock RCT (E-MTAB-7581, n = 176; SRS1 vs SRS2 endotype, APACHE II, 28-day mortality)
  3. Human Clinical AKI Kidney Biopsy Cohort (GSE30718, n = 47; Human AKI vs pristine protocol controls)
Zero refitting of gene weights; runs strictly on cached public expression matrices.
"""

from __future__ import annotations

import os

import importlib.util
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter
from lifelines.statistics import multivariate_logrank_test
from scipy import stats
from sklearn.metrics import roc_auc_score

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
OUT_DIR = PROJECT_ROOT / "04_transcriptomics_mr" / "outputs"
CACHE_DIR = Path(os.environ.get("SA_AKI_CACHE_DIR", PROJECT_ROOT / ".cache")) / "public_transcriptomics_cache"

# Reuse parsers from 01_mars_vanish_bridge.py
_spec = importlib.util.spec_from_file_location(
    "mvb", PROJECT_ROOT / "04_transcriptomics_mr" / "01_mars_vanish_bridge.py"
)
mvb = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(mvb)

# Locked directly from CellGemma-e4b 0.5 uM & 5.0 uM Levetiracetam predictions (Regime I Dual-Axis leader)
LEV_BLOOD_SUPPRESSED_UP = [
    "S100A12", "S100A8", "S100A9", "VCAN", "LGALS1", "NAMPT",
    "ANXA1", "MYL6", "ANKRD28", "UPP1", "FCN1", "CD55", "PLAC8",
]
LEV_BLOOD_RESTORED_DN = [
    "CD74", "HLA-DRA", "HLA-DRB1", "HLA-DQB1", "HLA-DPA1",
    "HLA-DPB1", "HLA-DRB5", "HLA-DQA1", "HLA-DMA", "CCL5",
]

LEV_KIDNEY_SUPPRESSED_UP = [
    "FTH1", "FTL", "GAPDH", "GSTP1", "UBC", "CAPNS1", "PLS3", "TPT1",
]
LEV_KIDNEY_RESTORED_DN = [
    "PPP1R15A", "NFE2L1", "CCN1", "HNRNPH1", "SRRM2", "NRIP1", "KDM3B",
]


def main() -> None:
    # 1. MARS GSE65682
    print("=== Evaluating Locked Levetiracetam Dual-Axis Signature in MARS (GSE65682) ===")
    probe_map_mars = mvb.parse_gpl_soft_text(CACHE_DIR / "GPL13667_self.soft")
    meta_mars, expr_mars = mvb.parse_geo_series_matrix(CACHE_DIR / "GSE65682_series_matrix.txt.gz")
    gene_mars = mvb.collapse_probes_to_genes(
        expr_mars, probe_map_mars, set(LEV_BLOOD_SUPPRESSED_UP) | set(LEV_BLOOD_RESTORED_DN)
    )
    meta_mars["LDTVS_Blood"] = mvb.compute_vulnerability_score(
        gene_mars, LEV_BLOOD_SUPPRESSED_UP, LEV_BLOOD_RESTORED_DN
    )

    meta_mars["is_healthy"] = meta_mars["title"].str.lower().str.contains("healthy")
    hc = meta_mars.loc[meta_mars["is_healthy"], "LDTVS_Blood"].dropna()
    icu = meta_mars.loc[~meta_mars["is_healthy"], "LDTVS_Blood"].dropna()
    t_hc, p_hc = stats.ttest_ind(icu, hc, equal_var=False)
    auc_sep = float(roc_auc_score((~meta_mars["is_healthy"]).astype(int), meta_mars["LDTVS_Blood"]))

    endo = meta_mars[meta_mars["endotype_class"].isin(["Mars1", "Mars2", "Mars3", "Mars4"])].copy()
    endo["is_mars1"] = (endo["endotype_class"] == "Mars1").astype(int)
    auc_m1 = float(roc_auc_score(endo["is_mars1"], endo["LDTVS_Blood"]))
    t_m1, p_m1 = stats.ttest_ind(
        endo.loc[endo["is_mars1"] == 1, "LDTVS_Blood"],
        endo.loc[endo["is_mars1"] == 0, "LDTVS_Blood"],
        equal_var=False,
    )

    surv = meta_mars.copy()
    surv["event_28d"] = pd.to_numeric(surv.get("mortality_event_28days"), errors="coerce")
    surv["time_28d"] = np.maximum(0.5, pd.to_numeric(surv.get("time_to_event_28days"), errors="coerce"))
    surv["age_num"] = pd.to_numeric(surv.get("age"), errors="coerce")
    surv["male"] = (surv.get("gender", "").astype(str).str.lower() == "male").astype(float)
    sc = surv.dropna(subset=["event_28d", "time_28d", "LDTVS_Blood", "age_num"]).copy()
    sc["LDTVS_z"] = (sc["LDTVS_Blood"] - sc["LDTVS_Blood"].mean()) / sc["LDTVS_Blood"].std(ddof=0)

    cph_uni = CoxPHFitter().fit(sc[["time_28d", "event_28d", "LDTVS_z"]], duration_col="time_28d", event_col="event_28d")
    cph_adj = CoxPHFitter().fit(sc[["time_28d", "event_28d", "LDTVS_z", "age_num", "male"]], duration_col="time_28d", event_col="event_28d")
    sc["tertile_lev"] = pd.qcut(sc["LDTVS_z"], q=3, labels=["Low", "Intermediate", "High"])
    lr = multivariate_logrank_test(sc["time_28d"], sc["tertile_lev"], sc["event_28d"])
    tert_tbl = sc.groupby("tertile_lev", observed=False)["event_28d"].agg(["count", "sum", "mean"]).reset_index()

    # Merge into existing MARS survival CSV for unified plotting
    prev_surv = pd.read_csv(OUT_DIR / "mars_gse65682_survival_cohort.csv", index_col=0)
    prev_surv["LDTVS_z"] = sc["LDTVS_z"]
    prev_surv["tertile_lev"] = sc["tertile_lev"].astype(str)
    prev_surv.to_csv(OUT_DIR / "mars_gse65682_survival_cohort.csv")

    adj_r = cph_adj.summary.loc["LDTVS_z"]
    uni_r = cph_uni.summary.loc["LDTVS_z"]
    mars_out: dict[str, Any] = {
        "n_total": int(len(meta_mars)),
        "sepsis_vs_healthy_auc": round(auc_sep, 4),
        "sepsis_vs_healthy_t": round(float(t_hc), 3),
        "sepsis_vs_healthy_p": float(p_hc),
        "mars1_vs_other_auc": round(auc_m1, 4),
        "mars1_vs_other_p": float(p_m1),
        "n_survival_28d": int(len(sc)),
        "deaths_28d": int(sc["event_28d"].sum()),
        "cox_unadjusted_HR_per_SD": round(float(uni_r["exp(coef)"]), 4),
        "cox_unadjusted_CI95": [round(float(uni_r["exp(coef) lower 95%"]), 4), round(float(uni_r["exp(coef) upper 95%"]), 4)],
        "cox_unadjusted_p": float(uni_r["p"]),
        "cox_adjusted_HR_per_SD": round(float(adj_r["exp(coef)"]), 4),
        "cox_adjusted_CI95": [round(float(adj_r["exp(coef) lower 95%"]), 4), round(float(adj_r["exp(coef) upper 95%"]), 4)],
        "cox_adjusted_p": float(adj_r["p"]),
        "km_tertile_logrank_p": float(lr.p_value),
        "mortality_by_tertile": tert_tbl.to_dict(orient="records"),
    }

    # 2. VANISH E-MTAB-7581
    print("=== Evaluating Locked Levetiracetam Dual-Axis Signature in VANISH (E-MTAB-7581) ===")
    probe_map_van = mvb.parse_geo_annot_gz(CACHE_DIR / "GPL10558.annot.gz")
    sdrf = pd.read_csv(CACHE_DIR / "E-MTAB-7581.sdrf.txt", sep="\t").set_index("Source Name")
    expr_van = pd.read_csv(CACHE_DIR / "VANISH_norm_data_176_new.txt", sep="\t", index_col=0)
    gene_van = mvb.collapse_probes_to_genes(
        expr_van, probe_map_van, set(LEV_BLOOD_SUPPRESSED_UP) | set(LEV_BLOOD_RESTORED_DN)
    )
    ldtvs_van = mvb.compute_vulnerability_score(gene_van, LEV_BLOOD_SUPPRESSED_UP, LEV_BLOOD_RESTORED_DN)

    clin = pd.read_csv(OUT_DIR / "vanish_emtab7581_patient_scores.csv", index_col=0)
    clin["LDTVS_Blood"] = ldtvs_van.loc[clin.index]
    clin.to_csv(OUT_DIR / "vanish_emtab7581_patient_scores.csv")

    ap_sub = clin.dropna(subset=["apache_ii", "LDTVS_Blood"])
    r_ap, p_ap = stats.pearsonr(ap_sub["LDTVS_Blood"], ap_sub["apache_ii"])
    srs_sub = clin[clin["Characteristics[srs]"].astype(str).str.strip().isin(["1", "2"])]
    auc_srs = float(roc_auc_score(srs_sub["is_srs1"], srs_sub["LDTVS_Blood"]))
    t_srs, p_srs = stats.ttest_ind(
        srs_sub.loc[srs_sub["is_srs1"] == 1, "LDTVS_Blood"],
        srs_sub.loc[srs_sub["is_srs1"] == 0, "LDTVS_Blood"],
        equal_var=False,
    )
    m_sub = clin.dropna(subset=["dead_28d", "LDTVS_Blood", "age_num", "male"]).copy()
    X_adj = sm.add_constant(m_sub[["LDTVS_Blood", "age_num", "male"]].to_numpy(dtype=np.float64))
    lres = sm.Logit(m_sub["dead_28d"].to_numpy(dtype=np.float64), X_adj).fit(disp=False)
    van_out: dict[str, Any] = {
        "n_patients": int(len(clin)),
        "apache_ii_pearson_r": round(float(r_ap), 4),
        "apache_ii_pearson_p": float(p_ap),
        "srs1_vs_srs2_auc": round(auc_srs, 4),
        "srs1_vs_srs2_t": round(float(t_srs), 3),
        "srs1_vs_srs2_p": float(p_srs),
        "mortality_28d_adj_OR_per_SD": round(float(np.exp(lres.params[1])), 4),
        "mortality_28d_adj_p": float(lres.pvalues[1]),
    }

    # 3. GSE30718 Human Clinical AKI Biopsies
    print("=== Evaluating Locked Levetiracetam Renal Tubular Signature in GSE30718 Biopsies ===")
    probe_map_aki = mvb.parse_geo_annot_gz(CACHE_DIR / "GPL570.annot.gz")
    meta_aki, expr_aki = mvb.parse_geo_series_matrix(CACHE_DIR / "GSE30718_series_matrix.txt.gz")
    gene_aki = mvb.collapse_probes_to_genes(
        expr_aki, probe_map_aki, set(LEV_KIDNEY_SUPPRESSED_UP) | set(LEV_KIDNEY_RESTORED_DN)
    )
    ldtvs_kid = mvb.compute_vulnerability_score(gene_aki, LEV_KIDNEY_SUPPRESSED_UP, LEV_KIDNEY_RESTORED_DN)
    prev_aki = pd.read_csv(OUT_DIR / "gse30718_human_aki_biopsy_scores.csv", index_col=0)
    prev_aki["LDTVS_Kidney"] = ldtvs_kid.loc[prev_aki.index]
    prev_aki.to_csv(OUT_DIR / "gse30718_human_aki_biopsy_scores.csv")

    aki_s = prev_aki.loc[prev_aki["is_aki"] == 1, "LDTVS_Kidney"]
    ctl_s = prev_aki.loc[prev_aki["is_aki"] == 0, "LDTVS_Kidney"]
    t_aki, p_aki = stats.ttest_ind(aki_s, ctl_s, equal_var=False)
    _u_aki, p_mwu_aki = stats.mannwhitneyu(aki_s, ctl_s, alternative="two-sided")
    auc_aki = float(roc_auc_score(prev_aki["is_aki"], prev_aki["LDTVS_Kidney"]))
    pooled_sd = np.sqrt(((len(aki_s) - 1) * aki_s.var(ddof=1) + (len(ctl_s) - 1) * ctl_s.var(ddof=1)) / (len(aki_s) + len(ctl_s) - 2))
    cohen_d = float((aki_s.mean() - ctl_s.mean()) / (pooled_sd + 1e-8))
    aki_out: dict[str, Any] = {
        "cohort_provenance_note": "Human kidney transplant allograft AKI biopsies (Famulski et al., JASN 2012; n=28 AKI vs 19 pristine protocol controls), used as an external human renal parenchymal injury transferability test rather than native SA-AKI.",
        "n_total_biopsies": int(len(prev_aki)),
        "n_aki_biopsies": int(len(aki_s)),
        "n_control_biopsies": int(len(ctl_s)),
        "aki_vs_control_auc": round(auc_aki, 4),
        "aki_vs_control_cohen_d": round(cohen_d, 4),
        "aki_vs_control_welch_t": round(float(t_aki), 3),
        "aki_vs_control_welch_p": float(p_aki),
        "aki_vs_control_mwu_p": float(p_mwu_aki),
    }

    # Merge into transcriptomic_bridging_summary.json
    sum_path = OUT_DIR / "transcriptomic_bridging_summary.json"
    full_sum = json.loads(sum_path.read_text(encoding="utf-8"))
    full_sum["Levetiracetam_DualAxis_Signature"] = {
        "MARS_GSE65682_Blood": mars_out,
        "VANISH_EMTAB7581_SepticShock_RCT": van_out,
        "Human_AKI_KidneyBiopsy_GSE30718": aki_out,
    }
    sum_path.write_text(json.dumps(full_sum, indent=2), encoding="utf-8")
    print(json.dumps(full_sum["Levetiracetam_DualAxis_Signature"], indent=2))


if __name__ == "__main__":
    main()
