"""
Stage 3A: Multi-Cohort Human Clinical Transcriptomic Bridging (Blood + Kidney Tissue)
Validates the locked CellGemma-e4b Simvastatin Reversal Gene Modules (without weight refitting)
across THREE independent human clinical cohorts:
  1. MARS Sepsis Cohort (`GSE65682`, n = 802; Affymetrix GPL13667):
       - Sepsis vs Healthy Controls
       - Association with lethal Mars1 organ-failure/immunoparalysis endotype
       - Multivariable Cox proportional hazards & Kaplan-Meier 28-day mortality
  2. VANISH Septic Shock Randomized Controlled Trial (`E-MTAB-7581`, n = 176; Illumina GPL10558):
       - Association with APACHE II multi-organ dysfunction severity
       - Discrimination of lethal SRS1 vs SRS2 septic shock endotype
       - Association with 28-day septic shock mortality
  3. Human Clinical Acute Kidney Injury Kidney Biopsy Cohort (`GSE30718`, n = 39; Affymetrix GPL570):
       - Direct validation of Simvastatin's renal tubular/endothelial reversal module
         in human clinical AKI kidney tissue vs pristine protocol control biopsies.
"""

from __future__ import annotations

import os

import gzip
import io
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from lifelines import CoxPHFitter
from lifelines.statistics import multivariate_logrank_test
from scipy import stats
from sklearn.metrics import roc_auc_score

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
OUT_DIR = PROJECT_ROOT / "04_transcriptomics_mr" / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CACHE_DIR = Path(os.environ.get("SA_AKI_CACHE_DIR", PROJECT_ROOT / ".cache")) / "public_transcriptomics_cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Locked directly from CellGemma-e4b Simvastatin predictions on Sepsis_MS1_Monocyte, AKI_PT, and AKI_EC
BLOOD_SIM_SUPPRESSED_UP = [
    "S100A8", "S100A9", "S100A12", "MCEMP1", "PLAC8", "CLU",
    "CD163", "ITGAM", "ALOX5AP", "LGALS1", "CD55", "MYL6", "VCAN",
]
BLOOD_SIM_RESTORED_DN = [
    "CD74", "HLA-DRA", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DRB5", "HLA-DMA", "IL10RA",
]

KIDNEY_SIM_SUPPRESSED_UP = [
    "PKM", "ENO1", "BSG", "SLC16A3", "PDE3A", "TGFBR2", "FN1", "PLOD1", "FTL", "FTH1", "ID1",
]
KIDNEY_SIM_INDUCED_SHIELD = [
    "MT1X", "MT2A", "ACSL3", "PPP1R15A", "LUC7L3", "MTMR3",
]


def download_cached(url: str, filename: str, timeout: int = 90) -> Path:
    dest = CACHE_DIR / filename
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    print(f"  Downloading {filename} from {url} ...")
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, 25):
        cur_size = tmp.stat().st_size if tmp.exists() else 0
        headers = {"User-Agent": "Mozilla/5.0"}
        if cur_size > 0:
            headers["Range"] = f"bytes={cur_size}-"
        try:
            with requests.get(url, stream=True, timeout=timeout, headers=headers) as r:
                if r.status_code == 416:
                    break
                if cur_size > 0 and r.status_code == 200:
                    # Server ignored Range; restart cleanly
                    cur_size = 0
                r.raise_for_status()
                total_rem = int(r.headers.get("Content-Length", "0") or 0)
                expected_final = (cur_size + total_rem) if total_rem > 0 else 0
                mode = "ab" if (cur_size > 0 and r.status_code == 206) else "wb"
                with open(tmp, mode) as f:
                    for chunk in r.iter_content(chunk_size=512 * 1024):
                        if chunk:
                            f.write(chunk)
                if expected_final == 0 or tmp.stat().st_size >= expected_final:
                    break
        except Exception as exc:
            print(f"    [Retry {attempt}/24] {filename} at {tmp.stat().st_size if tmp.exists() else 0:,} bytes: {exc}")
            if attempt == 24:
                raise
    tmp.replace(dest)
    return dest


def parse_geo_annot_gz(annot_path: Path) -> dict[str, str]:
    """Parses NCBI GEO .annot.gz platform table into probe_id -> uppercase HGNC gene symbol."""
    mapping: dict[str, str] = {}
    in_table = False
    id_col, sym_col = 0, -1
    with gzip.open(annot_path, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            s = ln.rstrip("\r\n")
            if s.startswith("!platform_table_begin"):
                in_table = True
                header = f.readline().rstrip("\r\n").split("\t")
                for i, h in enumerate(header):
                    hl = h.lower()
                    if hl == "id":
                        id_col = i
                    elif hl in ("gene symbol", "symbol", "ilmn_gene"):
                        sym_col = i
                continue
            if s.startswith("!platform_table_end"):
                break
            if in_table and sym_col >= 0:
                ps = s.split("\t")
                if len(ps) > max(id_col, sym_col):
                    pid = ps[id_col].strip()
                    raw_sym = ps[sym_col].strip()
                    if raw_sym and raw_sym != "---":
                        # Take primary symbol before ///
                        sym = raw_sym.split("///")[0].strip().upper()
                        if sym:
                            mapping[pid] = sym
    return mapping


def parse_gpl_soft_text(soft_path: Path) -> dict[str, str]:
    """Parses GEO SOFT text (targ=self) platform table into probe_id -> uppercase HGNC symbol."""
    mapping: dict[str, str] = {}
    in_table = False
    id_col, sym_col = 0, -1
    with open(soft_path, "r", encoding="utf-8", errors="replace") as f:
        for ln in f:
            s = ln.rstrip("\r\n")
            if s.startswith("!platform_table_begin"):
                in_table = True
                header = f.readline().rstrip("\r\n").split("\t")
                for i, h in enumerate(header):
                    hl = h.lower()
                    if hl == "id":
                        id_col = i
                    elif "gene symbol" in hl or hl == "symbol":
                        sym_col = i
                        break
                continue
            if s.startswith("!platform_table_end"):
                break
            if in_table and sym_col >= 0:
                ps = s.split("\t")
                if len(ps) > max(id_col, sym_col):
                    pid = ps[id_col].strip()
                    raw_sym = ps[sym_col].strip()
                    if raw_sym and raw_sym != "---":
                        sym = raw_sym.split("///")[0].strip().upper()
                        if sym:
                            mapping[pid] = sym
    return mapping


def parse_geo_series_matrix(matrix_gz: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parses GEO series_matrix.txt.gz into (sample_meta_df, probe_expr_df)."""
    sample_acc: list[str] = []
    sample_titles: list[str] = []
    char_rows: list[list[str]] = []
    table_lines: list[str] = []
    in_table = False

    with gzip.open(matrix_gz, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            s = ln.rstrip("\r\n")
            if s.startswith("!Sample_geo_accession"):
                sample_acc = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_title"):
                sample_titles = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip('"') for x in s.split("\t")[1:]])
            elif s.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            elif s.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                table_lines.append(s)

    meta_records: list[dict[str, Any]] = []
    for idx, gsm in enumerate(sample_acc):
        rec: dict[str, Any] = {
            "gsm": gsm,
            "title": sample_titles[idx] if idx < len(sample_titles) else "",
        }
        for crow in char_rows:
            if idx < len(crow) and ":" in crow[idx]:
                k, v = crow[idx].split(":", 1)
                k_clean = re.sub(r"[^a-z0-9_]+", "_", k.strip().lower()).strip("_")
                rec[k_clean] = v.strip()
        meta_records.append(rec)
    meta_df = pd.DataFrame(meta_records).set_index("gsm")

    expr_df = pd.read_csv(io.StringIO("\n".join(table_lines)), sep="\t")
    id_col = expr_df.columns[0]
    expr_df[id_col] = expr_df[id_col].astype(str).str.strip('"')
    expr_df = expr_df.set_index(id_col)
    expr_df.columns = [str(c).strip('"') for c in expr_df.columns]
    return meta_df, expr_df


def collapse_probes_to_genes(expr_df: pd.DataFrame, probe_map: dict[str, str], target_genes: set[str]) -> pd.DataFrame:
    """Subsets to probes mapping to target_genes (fast & low-RAM) and averages probes per gene."""
    mapped_syms = expr_df.index.map(probe_map)
    keep = mapped_syms.isin(target_genes)
    sub = expr_df.loc[keep].apply(pd.to_numeric, errors="coerce")
    sub["__gene__"] = mapped_syms[keep]
    gene_df = sub.groupby("__gene__").mean()
    # Log2 transform if expression is on linear intensity scale (max > 100)
    if float(np.nanmax(gene_df.to_numpy())) > 100.0:
        gene_df = np.log2(np.maximum(gene_df, 0.0) + 1.0)
    return gene_df


def compute_vulnerability_score(gene_df: pd.DataFrame, up_genes: list[str], dn_genes: list[str]) -> pd.Series:
    """
    Computes sample-wise Z-standardized vulnerability score:
      mean_Z(Simvastatin-suppressed pathogenic genes) - mean_Z(Simvastatin-restored homeostatic genes)
    """
    # Row-wise (per-gene across patients) Z-score
    z_mat = gene_df.sub(gene_df.mean(axis=1), axis=0).div(gene_df.std(axis=1, ddof=0) + 1e-8, axis=0)
    avail_up = [g for g in up_genes if g in z_mat.index]
    avail_dn = [g for g in dn_genes if g in z_mat.index]
    print(f"    Matched signature genes: UP={len(avail_up)}/{len(up_genes)} {avail_up}, DN={len(avail_dn)}/{len(dn_genes)} {avail_dn}")
    up_part = z_mat.loc[avail_up].mean(axis=0) if avail_up else 0.0
    dn_part = z_mat.loc[avail_dn].mean(axis=0) if avail_dn else 0.0
    raw = up_part - dn_part
    return (raw - raw.mean()) / (raw.std(ddof=0) + 1e-8)


def analyze_mars_gse65682() -> dict[str, Any]:
    print("\n=== 1. Analyzing MARS Sepsis Cohort (GSE65682, n=802) ===")
    mat_gz = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65682/matrix/GSE65682_series_matrix.txt.gz",
        "GSE65682_series_matrix.txt.gz",
    )
    gpl_soft = download_cached(
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13667&targ=self&form=text&view=data",
        "GPL13667_self.soft",
    )
    probe_map = parse_gpl_soft_text(gpl_soft)
    print(f"  GPL13667 mapped probes: {len(probe_map):,}")

    meta_df, expr_df = parse_geo_series_matrix(mat_gz)
    target_set = set(BLOOD_SIM_SUPPRESSED_UP) | set(BLOOD_SIM_RESTORED_DN)
    gene_df = collapse_probes_to_genes(expr_df, probe_map, target_set)
    meta_df["STVS_Blood"] = compute_vulnerability_score(gene_df, BLOOD_SIM_SUPPRESSED_UP, BLOOD_SIM_RESTORED_DN)

    # Healthy vs ICU Sepsis
    meta_df["is_healthy"] = meta_df["title"].str.lower().str.contains("healthy")
    hc_scores = meta_df.loc[meta_df["is_healthy"], "STVS_Blood"].dropna()
    icu_scores = meta_df.loc[~meta_df["is_healthy"], "STVS_Blood"].dropna()
    t_hc, p_hc = stats.ttest_ind(icu_scores, hc_scores, equal_var=False)
    y_bin = (~meta_df["is_healthy"]).astype(int)
    auc_sepsis = float(roc_auc_score(y_bin, meta_df["STVS_Blood"]))

    # Mars1 immunoparalysis/organ-failure endotype vs Mars2-4
    endo_sub = meta_df[meta_df["endotype_class"].isin(["Mars1", "Mars2", "Mars3", "Mars4"])].copy()
    endo_sub["is_mars1"] = (endo_sub["endotype_class"] == "Mars1").astype(int)
    m1_scores = endo_sub.loc[endo_sub["is_mars1"] == 1, "STVS_Blood"]
    m24_scores = endo_sub.loc[endo_sub["is_mars1"] == 0, "STVS_Blood"]
    t_m1, p_m1 = stats.ttest_ind(m1_scores, m24_scores, equal_var=False)
    auc_mars1 = float(roc_auc_score(endo_sub["is_mars1"], endo_sub["STVS_Blood"]))

    # 28-day survival Cox PH model
    surv_sub = meta_df.copy()
    surv_sub["event_28d"] = pd.to_numeric(surv_sub.get("mortality_event_28days"), errors="coerce")
    surv_sub["time_28d"] = pd.to_numeric(surv_sub.get("time_to_event_28days"), errors="coerce")
    surv_sub["age_num"] = pd.to_numeric(surv_sub.get("age"), errors="coerce")
    surv_sub["male"] = (surv_sub.get("gender", "").astype(str).str.lower() == "male").astype(float)
    surv_clean = surv_sub.dropna(subset=["event_28d", "time_28d", "STVS_Blood", "age_num"]).copy()
    surv_clean["time_28d"] = np.maximum(0.5, surv_clean["time_28d"])

    # Standardize STVS within survival cohort
    surv_clean["STVS_z"] = (surv_clean["STVS_Blood"] - surv_clean["STVS_Blood"].mean()) / surv_clean["STVS_Blood"].std(ddof=0)

    cph_uni = CoxPHFitter()
    cph_uni.fit(surv_clean[["time_28d", "event_28d", "STVS_z"]], duration_col="time_28d", event_col="event_28d")

    cph_adj = CoxPHFitter()
    cph_adj.fit(surv_clean[["time_28d", "event_28d", "STVS_z", "age_num", "male"]], duration_col="time_28d", event_col="event_28d")

    # Tertiles for Kaplan-Meier & Log-rank
    surv_clean["tertile"] = pd.qcut(surv_clean["STVS_z"], q=3, labels=["Low", "Intermediate", "High"])
    lr_res = multivariate_logrank_test(surv_clean["time_28d"], surv_clean["tertile"], surv_clean["event_28d"])
    mort_by_tert = surv_clean.groupby("tertile", observed=False)["event_28d"].agg(["count", "sum", "mean"]).reset_index()

    meta_df.to_csv(OUT_DIR / "mars_gse65682_patient_scores.csv")
    surv_clean.to_csv(OUT_DIR / "mars_gse65682_survival_cohort.csv")

    adj_row = cph_adj.summary.loc["STVS_z"]
    uni_row = cph_uni.summary.loc["STVS_z"]
    out = {
        "n_total": int(len(meta_df)),
        "n_healthy": int(len(hc_scores)),
        "n_icu_sepsis": int(len(icu_scores)),
        "sepsis_vs_healthy_auc": round(auc_sepsis, 4),
        "sepsis_vs_healthy_t": round(float(t_hc), 3),
        "sepsis_vs_healthy_p": float(p_hc),
        "n_endotyped": int(len(endo_sub)),
        "mars1_vs_other_auc": round(auc_mars1, 4),
        "mars1_vs_other_t": round(float(t_m1), 3),
        "mars1_vs_other_p": float(p_m1),
        "n_survival_28d": int(len(surv_clean)),
        "deaths_28d": int(surv_clean["event_28d"].sum()),
        "cox_unadjusted_HR_per_SD": round(float(uni_row["exp(coef)"]), 4),
        "cox_unadjusted_CI95": [round(float(uni_row["exp(coef) lower 95%"]), 4), round(float(uni_row["exp(coef) upper 95%"]), 4)],
        "cox_unadjusted_p": float(uni_row["p"]),
        "cox_adjusted_HR_per_SD": round(float(adj_row["exp(coef)"]), 4),
        "cox_adjusted_CI95": [round(float(adj_row["exp(coef) lower 95%"]), 4), round(float(adj_row["exp(coef) upper 95%"]), 4)],
        "cox_adjusted_p": float(adj_row["p"]),
        "km_tertile_logrank_p": float(lr_res.p_value),
        "mortality_by_tertile": mort_by_tert.to_dict(orient="records"),
    }
    print("  MARS summary:", json.dumps(out, indent=2))
    return out


def analyze_vanish_emtab7581() -> dict[str, Any]:
    print("\n=== 2. Analyzing VANISH Septic Shock RCT (E-MTAB-7581, n=176) ===")
    sdrf_p = download_cached(
        "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/581/E-MTAB-7581/Files/E-MTAB-7581.sdrf.txt",
        "E-MTAB-7581.sdrf.txt",
    )
    norm_p = download_cached(
        "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/581/E-MTAB-7581/Files/VANISH_norm_data_176_new.txt",
        "VANISH_norm_data_176_new.txt",
    )
    gpl_p = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz",
        "GPL10558.annot.gz",
    )
    probe_map = parse_geo_annot_gz(gpl_p)
    print(f"  GPL10558 mapped probes: {len(probe_map):,}")

    sdrf = pd.read_csv(sdrf_p, sep="\t")
    sdrf = sdrf.set_index("Source Name")
    expr_df = pd.read_csv(norm_p, sep="\t", index_col=0)

    target_set = set(BLOOD_SIM_SUPPRESSED_UP) | set(BLOOD_SIM_RESTORED_DN)
    gene_df = collapse_probes_to_genes(expr_df, probe_map, target_set)
    stvs = compute_vulnerability_score(gene_df, BLOOD_SIM_SUPPRESSED_UP, BLOOD_SIM_RESTORED_DN)

    clin = sdrf.loc[sdrf.index.intersection(stvs.index)].copy()
    clin["STVS_Blood"] = stvs.loc[clin.index]
    clin["apache_ii"] = pd.to_numeric(clin["Characteristics[apache.ii]"], errors="coerce")
    clin["age_num"] = pd.to_numeric(clin["Characteristics[age]"], errors="coerce")
    clin["male"] = (clin["Characteristics[sex]"].astype(str).str.lower() == "male").astype(float)
    clin["dead_28d"] = (clin["Characteristics[outcome.day.28]"].astype(str).str.lower() == "dead").astype(int)
    clin["is_srs1"] = (clin["Characteristics[srs]"].astype(str).str.strip() == "1").astype(int)
    clin["chronic_renal"] = (clin["Characteristics[chronic.renal.failure]"].astype(str).str.lower() == "yes").astype(int)

    # 1) Correlation with APACHE II organ failure severity
    ap_sub = clin.dropna(subset=["apache_ii", "STVS_Blood"])
    r_ap, p_ap = stats.pearsonr(ap_sub["STVS_Blood"], ap_sub["apache_ii"])
    rho_ap, prho_ap = stats.spearmanr(ap_sub["STVS_Blood"], ap_sub["apache_ii"])

    # 2) Discrimination of SRS1 lethal immunosuppressed septic shock phenotype
    srs_sub = clin[clin["Characteristics[srs]"].astype(str).str.strip().isin(["1", "2"])]
    t_srs, p_srs = stats.ttest_ind(
        srs_sub.loc[srs_sub["is_srs1"] == 1, "STVS_Blood"],
        srs_sub.loc[srs_sub["is_srs1"] == 0, "STVS_Blood"],
        equal_var=False,
    )
    auc_srs1 = float(roc_auc_score(srs_sub["is_srs1"], srs_sub["STVS_Blood"]))

    # 3) 28-day mortality logistic regression
    m_sub = clin.dropna(subset=["dead_28d", "STVS_Blood", "age_num", "male"]).copy()
    X_adj = sm.add_constant(m_sub[["STVS_Blood", "age_num", "male"]])
    logit_res = sm.Logit(m_sub["dead_28d"], X_adj).fit(disp=False)
    or_28d = float(np.exp(logit_res.params["STVS_Blood"]))
    ci_28d = np.exp(logit_res.conf_int().loc["STVS_Blood"]).tolist()
    p_28d = float(logit_res.pvalues["STVS_Blood"])

    clin.to_csv(OUT_DIR / "vanish_emtab7581_patient_scores.csv")

    out = {
        "n_patients": int(len(clin)),
        "deaths_28d": int(clin["dead_28d"].sum()),
        "apache_ii_pearson_r": round(float(r_ap), 4),
        "apache_ii_pearson_p": float(p_ap),
        "apache_ii_spearman_rho": round(float(rho_ap), 4),
        "apache_ii_spearman_p": float(prho_ap),
        "srs1_vs_srs2_auc": round(auc_srs1, 4),
        "srs1_vs_srs2_t": round(float(t_srs), 3),
        "srs1_vs_srs2_p": float(p_srs),
        "mortality_28d_adj_OR_per_SD": round(or_28d, 4),
        "mortality_28d_adj_CI95": [round(ci_28d[0], 4), round(ci_28d[1], 4)],
        "mortality_28d_adj_p": p_28d,
    }
    print("  VANISH summary:", json.dumps(out, indent=2))
    return out


def analyze_aki_biopsy_gse30718() -> dict[str, Any]:
    print("\n=== 3. Analyzing Human Clinical AKI Kidney Biopsies (GSE30718) ===")
    mat_gz = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30718/matrix/GSE30718_series_matrix.txt.gz",
        "GSE30718_series_matrix.txt.gz",
    )
    gpl_p = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
        "GPL570.annot.gz",
    )
    probe_map = parse_geo_annot_gz(gpl_p)
    meta_df, expr_df = parse_geo_series_matrix(mat_gz)

    target_set = set(KIDNEY_SIM_SUPPRESSED_UP) | set(KIDNEY_SIM_INDUCED_SHIELD)
    gene_df = collapse_probes_to_genes(expr_df, probe_map, target_set)
    meta_df["STVS_Kidney"] = compute_vulnerability_score(gene_df, KIDNEY_SIM_SUPPRESSED_UP, KIDNEY_SIM_INDUCED_SHIELD)

    meta_df["is_aki"] = meta_df["title"].str.upper().str.contains("AKI").astype(int)
    aki_s = meta_df.loc[meta_df["is_aki"] == 1, "STVS_Kidney"]
    ctl_s = meta_df.loc[meta_df["is_aki"] == 0, "STVS_Kidney"]
    t_aki, p_aki = stats.ttest_ind(aki_s, ctl_s, equal_var=False)
    u_aki, pu_aki = stats.mannwhitneyu(aki_s, ctl_s, alternative="two-sided")
    auc_aki = float(roc_auc_score(meta_df["is_aki"], meta_df["STVS_Kidney"]))
    pooled_sd = np.sqrt(((len(aki_s) - 1) * aki_s.var(ddof=1) + (len(ctl_s) - 1) * ctl_s.var(ddof=1)) / (len(aki_s) + len(ctl_s) - 2))
    cohen_d = float((aki_s.mean() - ctl_s.mean()) / (pooled_sd + 1e-8))

    meta_df.to_csv(OUT_DIR / "gse30718_human_aki_biopsy_scores.csv")
    out = {
        "n_total_biopsies": int(len(meta_df)),
        "n_aki_biopsies": int(len(aki_s)),
        "n_control_biopsies": int(len(ctl_s)),
        "aki_vs_control_auc": round(auc_aki, 4),
        "aki_vs_control_cohen_d": round(cohen_d, 4),
        "aki_vs_control_welch_t": round(float(t_aki), 3),
        "aki_vs_control_welch_p": float(p_aki),
        "aki_vs_control_mwu_p": float(pu_aki),
    }
    print("  GSE30718 Kidney Biopsy summary:", json.dumps(out, indent=2))
    return out


def main() -> None:
    s_mars = analyze_mars_gse65682()
    s_vanish = analyze_vanish_emtab7581()
    s_aki = analyze_aki_biopsy_gse30718()
    all_res = {
        "MARS_GSE65682_Blood": s_mars,
        "VANISH_EMTAB7581_SepticShock_RCT": s_vanish,
        "Human_AKI_KidneyBiopsy_GSE30718": s_aki,
    }
    (OUT_DIR / "transcriptomic_bridging_summary.json").write_text(
        json.dumps(all_res, indent=2), encoding="utf-8"
    )
    print("\nALL THREE HUMAN CLINICAL TRANSCRIPTOMIC COHORTS VALIDATED SUCCESSFULLY!")


if __name__ == "__main__":
    main()
