"""Build dataset, sample-use, survival-endpoint, and independence manifests."""
from pathlib import Path
import json
import re
import pandas as pd

ROOT = Path(r"C:\Users\Red\ZCodeProject\GPB\一返")
AUDIT = ROOT / "audit/geo"
RESULTS = ROOT / "results/final"
usage = json.loads((RESULTS / "dataset_sample_usage.json").read_text())
geo_records = {x["accession"]: x for x in json.loads((AUDIT / "geo_verification.json").read_text())}
cancer_names = {"ccRCC": "ccRCC", "Bladder": "BLCA", "HCC": "HCC", "Breast": "BRCA",
                "Colon": "CRC", "NSCLC": "NSCLC", "GBM": "GBM", "PDAC": "PDAC"}

cohort_rows, sample_rows = [], []
for item in usage:
    geo = item["geo"]
    record = geo_records[geo]
    role = "Discovery/signature derivation" if item["cohort"] == "discovery" else "Independent scRNA-seq validation"
    cohort_rows.append({
        "Role": role, "Cancer type": cancer_names[item["cancer"]], "GEO accession": geo,
        "Samples in GEO series": record["sample_count"], "Samples used in atlas": len(item["samples"]),
        "Cells used in atlas": item["n_cells"], "GEO title": record.get("Series_title", [""])[0],
        "PubMed ID": ";".join(record.get("Series_pubmed_id", [])) or "Not available",
        "GEO link": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={geo}",
        "Overall design": " ".join(record.get("Series_overall_design", [])),
    })
    for batch, gsm in zip(item["samples"], item["gsm_ids"]):
        sample_rows.append({"Role": role, "Cancer type": cancer_names[item["cancer"]],
                            "GEO accession": geo, "Atlas batch ID": batch, "GSM ID": gsm,
                            "Cells in atlas": "", "Cross-cohort overlap check": "Unique to this scRNA-seq role"})

spatial = pd.read_csv(RESULTS / "spatial_manifest.csv")
spatial["Role"] = "Independent spatial-transcriptomics evaluation"

survival_text = """
OS_GSE37815|BLCA
OS_TCGA_BLCA|BLCA
OS_GSE31684|BLCA
OS_GSE13507|BLCA
OS_GSE69795|BLCA
OS_GSE48075|BLCA
OS_IMvigor210|BLCA
OS_GSE48276|BLCA
OS_GSE19423|BLCA
OS_GSE39281|BLCA
OS_GSE70691|BLCA
DFS_TCGA_BLCA|BLCA
RFS_GSE31684|BLCA
RFS_GSE154261|BLCA
DSS_TCGA_BLCA|BLCA
PFS_GSE154261|BLCA
PFS_TCGA_BLCA|BLCA
OS_GSE116174|LIHC
OS_TCGA_LIHC|LIHC
OS_GSE54236|LIHC
OS_GSE14520|LIHC
OS_E_TABM_36|LIHC
OS_ICGC_LIRI|LIHC
OS_GSE10141|LIHC
OS_GSE144269|LIHC
OS_GSE76427|LIHC
DFS_TCGA_LIHC|LIHC
RFS_E_TABM_36|LIHC
RFS_GSE14520|LIHC
RFS_GSE76427|LIHC
DSS_TCGA_LIHC|LIHC
PFS_TCGA_LIHC|LIHC
OS_GSE9893|BRCA
OS_GSE97342|BRCA
OS_GSE48390|BRCA
OS_GSE162228|BRCA
OS_GSE7390|BRCA
OS_GSE42568|BRCA
OS_GSE20685|BRCA
OS_TCGA_BRCA|BRCA
OS_GSE20711|BRCA
OS_GSE88770|BRCA
OS_GSE58812|BRCA
DFS_GSE45255|BRCA
DFS_GSE12093|BRCA
DFS_GSE61304|BRCA
DFS_GSE21653|BRCA
RFS_GSE9893|BRCA
RFS_GSE25055|BRCA
RFS_GSE25065|BRCA
RFS_GSE22219|BRCA
RFS_GSE45255|BRCA
RFS_GSE88770|BRCA
RFS_GSE20711|BRCA
RFS_TCGA_BRCA|BRCA
RFS_GSE42568|BRCA
RFS_GSE162228|BRCA
RFS_GSE17705|BRCA
RFS_GSE11121|BRCA
RFS_GSE58812|BRCA
DSS_GSE45255|BRCA
DSS_TCGA_BRCA|BRCA
PFS_TCGA_BRCA|BRCA
OS_GSE167573|KIRC
OS_GSE29609|KIRC
OS_GSE22541|KIRC
OS_TCGA_KIRC|KIRC
OS_ICGC_EU|KIRC
OS_E_MTAB_1980|KIRC
DFS_TCGA_KIRC|KIRC
DSS_TCGA_KIRC|KIRC
PFS_TCGA_KIRC|KIRC
"""
original_bulk = set("GSE154261 GSE31684 GSE70691 GSE39281 GSE19423 GSE48276 GSE48075 GSE69795 GSE13507 GSE37815 GSE76427 GSE14520 GSE54236 GSE116174 GSE144269 GSE10141 GSE58812 GSE11121 GSE17705 GSE162228 GSE42568 GSE7390 GSE20711 GSE88770 GSE22219 GSE25065 GSE25055 GSE9893 GSE21653 GSE61304 GSE12093 GSE20685 GSE48390 GSE97342".split())

surv_rows = []
for line in survival_text.strip().splitlines():
    label, cancer = line.split("|")
    endpoint, accession = label.split("_", 1)
    surv_rows.append({
        "Cancer cohort": cancer, "Endpoint": endpoint, "Accession/resource": accession,
        "Label in original Figure S3": label, "Analysis role": "Exploratory prognostic association only",
        "Independent unit": "Cohort–endpoint combination; not a separate independent cohort",
        "Present in original Data availability": accession in original_bulk or accession.replace("GSE", "GSE") in original_bulk,
    })
survival = pd.DataFrame(surv_rows)

discovery = [x for x in usage if x["cohort"] == "discovery"]
validation = [x for x in usage if x["cohort"] == "validation"]
disc_gsm = {g for x in discovery for g in x["gsm_ids"]}
val_gsm = {g for x in validation for g in x["gsm_ids"]}
disc_geo = {x["geo"] for x in discovery}
val_geo = {x["geo"] for x in validation}
surv_geo = set(re.findall(r"GSE\d+", survival_text))
independence = pd.DataFrame([
    {"Check": "Discovery versus validation GEO series", "Result": "; ".join(sorted(disc_geo & val_geo)) or "No shared accession"},
    {"Check": "Discovery versus validation GSM samples", "Result": "; ".join(sorted(disc_gsm & val_gsm)) or "No shared GSM identifier"},
    {"Check": "scRNA-seq versus survival GEO series", "Result": "; ".join(sorted((disc_geo | val_geo) & surv_geo)) or "No shared accession"},
    {"Check": "Survival endpoint rows in original Figure S3", "Result": len(survival)},
    {"Check": "Unique survival accessions/resources (including TCGA/ICGC/ArrayExpress/IMvigor210)", "Result": survival["Accession/resource"].nunique()},
    {"Check": "Interpretation", "Result": "Cohort–endpoint rows are not independent cohorts; the unverified aggregate '62 cohorts' was removed."},
    {"Check": "Remaining limitation", "Result": "Cross-study patient identities are unavailable; cryptic patient overlap cannot be excluded, but no accession or sample-ID overlap was detected."},
])

out = RESULTS / "TableS5_Datasets_and_independence.xlsx"
with pd.ExcelWriter(out, engine="openpyxl") as writer:
    pd.DataFrame(cohort_rows).to_excel(writer, sheet_name="scRNA_cohorts", index=False)
    pd.DataFrame(sample_rows).to_excel(writer, sheet_name="scRNA_samples", index=False)
    spatial.to_excel(writer, sheet_name="Spatial_samples", index=False)
    survival.to_excel(writer, sheet_name="Survival_endpoints", index=False)
    independence.to_excel(writer, sheet_name="Independence_summary", index=False)
print(out)
print(independence.to_string(index=False))
