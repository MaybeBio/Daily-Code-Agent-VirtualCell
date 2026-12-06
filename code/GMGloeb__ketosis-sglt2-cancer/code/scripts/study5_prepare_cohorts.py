"""Study 5 Step 1: Preprocess empirical SGLT2i and ketosis human cancer RNA-seq cohorts
into standardized DE summaries and CellGemma baseline expression profiles.

Cohorts:
  - GSE239495 (PMID 37584455): A549 NSCLC +/- 10 uM Canagliflozin (note spreadsheet FC is Control/CANA, so negated)
  - GSE239688 (PMID 37684337): 22RV1 and PC3 prostate cancer +/- 10 uM Canagliflozin
  - GSE269208 (PMID 40651983): C4-2 prostate cancer +/- beta-hydroxybutyrate (BHB)
  - GSE270919: Jurkat leukemia shBDH1 vs shcontrol
"""

from __future__ import annotations

import json
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-studies")
S5_GEO = BASE / "data" / "geo_cancer_s5"


def ensure_downloads() -> None:
    S5_GEO.mkdir(parents=True, exist_ok=True)
    urls = {
        "GSE239495_CANA.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE239nnn/GSE239495/suppl/GSE239495_Annotated_rlog_Normalized_DESeq2_Control_vs_CANA.xlsx",
        "GSE239688_22RV1_CANA.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE239nnn/GSE239688/suppl/GSE239688_1-_22RV1_rlog_normalized_feature_count_RNAseq_List_Canagliflozin_10uM_vs_Control_.xlsx",
        "GSE239688_PC3_CANA.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE239nnn/GSE239688/suppl/GSE239688_PC3_normalized_feature_count_RNAseq_List_Canagliflozin_10uM_vs_Control_.xlsx",
        "GSE269208_C42_BHB.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269208/suppl/GSE269208_C4-2_BHB_counts.xlsx",
        "GSE270919_Jurkat_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270919/suppl/GSE270919_Raw_counts.txt.gz",
    }
    for fn, u in urls.items():
        p = S5_GEO / fn
        if not p.exists():
            print(f"Downloading {fn}...")
            urllib.request.urlretrieve(u, p)


def process_gse239495_a549() -> None:
    df = pd.read_excel(S5_GEO / "GSE239495_CANA.xlsx", sheet_name=0)
    df["gene"] = df["SYMBOL"].astype(str).str.strip().str.upper()
    df = df[df["gene"].notna() & (df["gene"] != "NAN") & (df["gene"] != "")]
    # Verify actual direction from Cana vs Control columns: Control_vs_CANA spreadsheet stores log2(Control/CANA)
    cana_cols = ["featureCounts on Cana A", "featureCounts on Cana B", "featureCounts on Cana C"]
    ctrl_cols = ["featureCounts on Control A", "featureCounts on Control B", "featureCounts on Control C"]
    df["rlog_cana_mean"] = df[cana_cols].mean(axis=1)
    df["rlog_ctrl_mean"] = df[ctrl_cols].mean(axis=1)
    # Negate Control_vs_CANA log2FC so positive = induced by Canagliflozin
    df["log2fc_cana_vs_ctrl"] = -pd.to_numeric(df["Log basis 2 FOLD CHANGE"], errors="coerce")
    df["pval_cana"] = pd.to_numeric(df["p-value"], errors="coerce").fillna(1.0)
    df["padj_cana"] = pd.to_numeric(df["Adj p-value"], errors="coerce").fillna(1.0)
    df = df.dropna(subset=["log2fc_cana_vs_ctrl"]).drop_duplicates(subset=["gene"])
    out = df[["gene", "rlog_ctrl_mean", "rlog_cana_mean", "log2fc_cana_vs_ctrl", "pval_cana", "padj_cana"]]
    out.to_csv(S5_GEO / "GSE239495_A549_Cana_de_summary.csv", index=False)
    # Verify sign concordance on ASNS
    asns = out[out["gene"] == "ASNS"].iloc[0]
    assert (asns["rlog_cana_mean"] > asns["rlog_ctrl_mean"]) == (asns["log2fc_cana_vs_ctrl"] > 0), "Sign check failed!"
    print(f"GSE239495 A549+Cana: n_genes={len(out)}, p<0.05={(out['pval_cana']<0.05).sum()}, ASNS lfc={asns['log2fc_cana_vs_ctrl']:+.3f}")


def process_gse239688_prostate() -> None:
    # 1. 22RV1 rlog DESeq2
    d22 = pd.read_excel(S5_GEO / "GSE239688_22RV1_CANA.xlsx", sheet_name=0)
    d22["gene"] = d22["SYMBOL"].astype(str).str.strip().str.upper()
    d22 = d22[d22["gene"].notna() & (d22["gene"] != "NAN") & (d22["gene"] != "")]
    d22["log2fc_cana_vs_ctrl"] = pd.to_numeric(d22["LOG  basis 2 FOLD CHANGE"], errors="coerce")
    d22["pval_cana"] = pd.to_numeric(d22["P-value"], errors="coerce").fillna(1.0)
    d22["padj_cana"] = pd.to_numeric(d22["q-value FDR"], errors="coerce").fillna(1.0)
    d22 = d22.dropna(subset=["log2fc_cana_vs_ctrl"]).drop_duplicates(subset=["gene"])
    d22[["gene", "log2fc_cana_vs_ctrl", "pval_cana", "padj_cana"]].to_csv(
        S5_GEO / "GSE239688_22RV1_Cana_de_summary.csv", index=False
    )
    print(f"GSE239688 22RV1+Cana: n_genes={len(d22)}, p<0.05={(d22['pval_cana']<0.05).sum()}")

    # 2. PC3 linear normalized featureCounts + DESeq2
    dpc = pd.read_excel(S5_GEO / "GSE239688_PC3_CANA.xlsx", sheet_name=0)
    dpc["gene"] = dpc["SYMBOL"].astype(str).str.strip().str.upper()
    dpc = dpc[dpc["gene"].notna() & (dpc["gene"] != "NAN") & (dpc["gene"] != "")]
    ctrl_cols = ["featureCounts Control A", "featureCounts Control B", "featureCounts Control C"]
    cana_cols = ["featureCounts 10 Cana A ", "featureCounts 10 Cana B", "featureCounts 10 Cana C"]
    dpc["pc3_ctrl_mean"] = dpc[ctrl_cols].mean(axis=1)
    dpc["pc3_cana_mean"] = dpc[cana_cols].mean(axis=1)
    dpc["log2fc_cana_vs_ctrl"] = pd.to_numeric(dpc["log2(FC)"], errors="coerce")
    dpc["pval_cana"] = pd.to_numeric(dpc["P-value"], errors="coerce").fillna(1.0)
    dpc["padj_cana"] = pd.to_numeric(dpc["P-adj"], errors="coerce").fillna(1.0)
    dpc = dpc.dropna(subset=["log2fc_cana_vs_ctrl"]).drop_duplicates(subset=["gene"])
    dpc[["gene", "pc3_ctrl_mean", "pc3_cana_mean", "log2fc_cana_vs_ctrl", "pval_cana", "padj_cana"]].to_csv(
        S5_GEO / "GSE239688_PC3_Cana_de_summary.csv", index=False
    )
    dpc[["gene", "pc3_ctrl_mean", "pc3_cana_mean"]].to_csv(
        S5_GEO / "GSE239688_PC3_baseline_profiles.csv", index=False
    )
    tfpi = dpc[dpc["gene"] == "TFPI"].iloc[0]
    assert (tfpi["pc3_cana_mean"] > tfpi["pc3_ctrl_mean"]) == (tfpi["log2fc_cana_vs_ctrl"] > 0), "PC3 sign mismatch!"
    print(f"GSE239688 PC3+Cana: n_genes={len(dpc)}, p<0.05={(dpc['pval_cana']<0.05).sum()}, TFPI lfc={tfpi['log2fc_cana_vs_ctrl']:+.3f}")


def process_gse269208_c42_bhb() -> None:
    df = pd.read_excel(S5_GEO / "GSE269208_C42_BHB.xlsx", sheet_name=0)
    df["gene"] = df["GeneID"].astype(str).str.strip().str.upper()
    df = df[df["gene"].notna() & (df["gene"] != "NAN") & (df["gene"] != "")].drop_duplicates(subset=["gene"])
    cnt_cols = ["Control_1", "Control_2", "BHB_1", "BHB_2"]
    mat = df[cnt_cols].astype(float)
    lib_sizes = mat.sum(axis=0)
    cpm = mat.div(lib_sizes, axis=1) * 1e6
    l2 = np.log2(cpm + 1.0)

    df["c42_ctrl_raw_mean"] = mat[["Control_1", "Control_2"]].mean(axis=1)
    df["c42_bhb_raw_mean"] = mat[["BHB_1", "BHB_2"]].mean(axis=1)
    df["c42_ctrl_cpm"] = cpm[["Control_1", "Control_2"]].mean(axis=1)
    df["c42_bhb_cpm"] = cpm[["BHB_1", "BHB_2"]].mean(axis=1)
    df["log2fc_bhb_vs_ctrl"] = l2[["BHB_1", "BHB_2"]].mean(axis=1) - l2[["Control_1", "Control_2"]].mean(axis=1)

    t_stat, pvals = stats.ttest_ind(l2[["BHB_1", "BHB_2"]].values, l2[["Control_1", "Control_2"]].values, axis=1, equal_var=True)
    df["pval_bhb"] = np.where(np.isfinite(pvals), pvals, 1.0)
    df_expr = df[cpm.mean(axis=1) >= 1.0].copy()
    df_expr[["gene", "c42_ctrl_cpm", "c42_bhb_cpm", "log2fc_bhb_vs_ctrl", "pval_bhb"]].to_csv(
        S5_GEO / "GSE269208_C42_BHB_de_summary.csv", index=False
    )
    df[["gene", "c42_ctrl_raw_mean", "c42_bhb_raw_mean"]].to_csv(
        S5_GEO / "GSE269208_C42_baseline_profiles.csv", index=False
    )
    print(f"GSE269208 C4-2+BHB: total_genes={len(df)}, expressed(CPM>=1)={len(df_expr)}, p<0.05={(df_expr['pval_bhb']<0.05).sum()}")


def process_gse270919_jurkat_bdh1() -> None:
    df = pd.read_csv(S5_GEO / "GSE270919_Jurkat_counts.txt.gz", sep="\t")
    df["gene"] = df["gene_name"].astype(str).str.strip().str.upper()
    df = df[df["gene"].notna() & (df["gene"] != "NAN") & (df["gene"] != "")].drop_duplicates(subset=["gene"])
    ctrl_cols = ["shcontrol-1__hg38.gene.counts.txt", "shcontrol-2__hg38.gene.counts.txt"]
    kd_cols = ["shBDH1-1__hg38.gene.counts.txt", "shBDH1-2__hg38.gene.counts.txt"]
    mat = df[ctrl_cols + kd_cols].astype(float)
    cpm = mat.div(mat.sum(axis=0), axis=1) * 1e6
    l2 = np.log2(cpm + 1.0)
    # Note: shBDH1 is ketolysis loss -> negate (ctrl - shBDH1) to align intact BDH1 ketogenic activity with positive
    df["log2fc_bdh1_intact_vs_kd"] = l2[ctrl_cols].mean(axis=1) - l2[kd_cols].mean(axis=1)
    _, pvals = stats.ttest_ind(l2[ctrl_cols].values, l2[kd_cols].values, axis=1, equal_var=True)
    df["pval_bdh1"] = np.where(np.isfinite(pvals), pvals, 1.0)
    df_expr = df[cpm.mean(axis=1) >= 1.0].copy()
    df_expr[["gene", "log2fc_bdh1_intact_vs_kd", "pval_bdh1"]].to_csv(
        S5_GEO / "GSE270919_Jurkat_BDH1_de_summary.csv", index=False
    )
    print(f"GSE270919 Jurkat BDH1: expressed={len(df_expr)}, p<0.05={(df_expr['pval_bdh1']<0.05).sum()}")


def fetch_pubmed_refs() -> None:
    pmids = ["37584455", "37684337", "40651983", "41904949", "42967565", "27818038", "34880493", "35505025"]
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={','.join(pmids)}&retmode=xml"
    xml_txt = urllib.request.urlopen(url, timeout=20).read().decode("utf-8", errors="ignore")
    (BASE / "data" / "pubmed_study5_abs.xml").write_text(xml_txt, encoding="utf-8")
    print(f"Fetched PubMed XML for {len(pmids)} PMIDs.")


def main() -> None:
    ensure_downloads()
    process_gse239495_a549()
    process_gse239688_prostate()
    process_gse269208_c42_bhb()
    process_gse270919_jurkat_bdh1()
    fetch_pubmed_refs()


if __name__ == "__main__":
    main()
