# Dual-Axis Single-Cell Virtual Perturbation Screening and Three-Continent Target Trial Emulation in Sepsis-Associated Acute Kidney Injury

[![License: MIT](https://img.shields.io/badge/Code_License-MIT-blue.svg)](LICENSE)
[![Data License: CC BY 4.0](https://img.shields.io/badge/Aggregated_Source_Data-CC_BY_4.0-green.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25591466.svg)](https://doi.org/10.5281/zenodo.25591466)
[![Python 3.12](https://img.shields.io/badge/Python-3.11%2B%20%7C%203.12-3776AB.svg)](requirements.lock.txt)

Official reproducible analysis pipeline and aggregated non-patient-level source data accompanying the manuscript:

> **Dual-axis single-cell virtual perturbation screening and three-continent target trial emulation prioritize levetiracetam as a candidate renoprotectant in sepsis-associated acute kidney injury**
> Tao Yang<sup>a,1</sup>, Liang Chen<sup>b,1</sup>, Jiafeng Wang<sup>a,1</sup>, Lulong Bo<sup>a</sup>, Zhengyu Jiang<sup>a</sup>, Wenbin Lu<sup>a</sup>, Shuogui Xu<sup>c,\*</sup> (`shuogui_xu@smmu.edu.cn`), and Jinjun Bian<sup>a,\*</sup> (`jinjunbian@smmu.edu.cn`)
> <sup>1</sup> Equal contribution | <sup>\*</sup> Co-corresponding authors | <sup>a</sup> Faculty of Anesthesiology, Changhai Hospital, Naval Medical University, Shanghai, China | <sup>b</sup> Department of Emergency, Xinhua Hospital, Shanghai Jiao Tong University School of Medicine, Shanghai, China | <sup>c</sup> Department of Emergency and Trauma, Changhai Hospital, Naval Medical University, Shanghai 200433, China
> Code Repository: https://github.com/PromedYang/sa-aki-cellgemma-tte | Zenodo Archive: https://doi.org/10.5281/zenodo.25591466 (Concept DOI: https://doi.org/10.5281/zenodo.25591465)

---

## 1. Overview & Strict Clinical Privacy Guarantee

This repository implements a four-layer, all-human computational-to-clinical translational discovery and falsification pipeline:
1. **Cross-continental bedside drug-pool curation & human dual-axis single-cell disease-state extraction** (`01_drug_pool/`, `02_sc_signatures/`): `104` routinely administered ICU small molecules intersected across North America, Europe, and Asia; `38,018` target-compartment human cells/nuclei from `GSE167363` (sepsis `CD14+` monocytes) and `GSE210622` (human AKI `PT` and `EC` nuclei).
2. **Zero-shot biological foundation-model perturbation screening** (`03_cellgemma_screen/`): `624` virtual perturbation tasks evaluated with `google/cellgemma-e4b` (revision `6212145e0131d3744171739ea5232afc6aaa7c76`), defining four compartment-specific pharmacological regimes (`Regimes I-IV`).
3. **Human clinical transcriptomic & genetic boundary triangulation** (`04_transcriptomics_mr/`): validation across `MARS` (`GSE65682`, `n = 802`), `VANISH` (`E-MTAB-7581`, `n = 176`), and human allograft AKI kidney biopsies (`GSE30718`, `n = 47`), coupled with 1000G-EUR linkage-disequilibrium-aware *cis*-Mendelian randomization and Bayesian colocalization (`GTEx v10 -> FinnGen R12`, `n = 500,348`).
4. **Three-continent active-comparator new-user target trial emulation (TTE)** (`05_multicenter_tte/`, `06_figures_tables/`): unclipped propensity-score overlap-weighted causal emulation across `eICU-CRD v2.0` (North America, 208 hospitals), `AmsterdamUMCdb v1.0.2` (Europe), and `INSPIRE v1.3` (Asia) covering `14,861` unique septic ICU admissions (`Trial 1`: levetiracetam vs conventional antiepileptic drugs; `Trial 2`: propofol vs etomidate; `Trial 2B`: midazolam vs propofol continuous-infusion negative control; `Trial 3`: simvastatin vs atorvastatin single-axis falsification).

### Data Use Agreement (DUA) & Zero Patient-Level Data Redistribution Notice
- **Zero controlled patient-level records** (`.parquet`, `.csv`, `.duckdb`, patient IDs, hospital IDs, or individual clinical trajectories) are stored or redistributed in this repository.
- **Strictly zero MIMIC data** (`MIMIC-III` / `MIMIC-IV`) were accessed or analyzed anywhere in this study.
- All files in `source_data/` contain strictly public molecular perturbation outputs (`GSE167363`, `GSE210622`, PubChem) or study-level aggregated summary tables (`Table 1`, `Table 2`, `Table S1`-`Table S8`).

---

## 2. Supporting Datasets and Access Routes

| Dataset / Resource | Version / Accession | Role in Study | Access Route & Custodian |
|:---|:---|:---|:---|
| Human bacterial sepsis PBMC scRNA-seq | NCBI GEO `GSE167363` | Myeloid immune axis (`16,137` `CD14+` monocytes, 12 donors) | Open public repository (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167363`) |
| Human AKI kidney snRNA-seq | NCBI GEO `GSE210622` | Renal parenchymal axis (`16,193` `PT` + `5,688` `EC` nuclei, 12 donors) | Open public repository (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210622`) |
| MARS prospective sepsis blood cohort | NCBI GEO `GSE65682` | 28-day mortality & Mars1 endotype validation (`n = 802`) | Open public repository (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65682`) |
| VANISH randomized septic shock trial | BioStudies `E-MTAB-7581` | Shock transcriptomic endotype (`SRS1`) & kidney failure validation (`n = 176`) | Open public repository (`https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-7581`) |
| Human renal allograft AKI biopsies | NCBI GEO `GSE30718` | Direct human kidney tissue signature comparison (`n = 47`, paired DeLong test) | Open public repository (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30718`) |
| `CellGemma-e4b` + Tahoe decoder | `google/cellgemma-e4b` (`6212145e...`) | Zero-shot Stage 1 + Stage 2 single-cell perturbation inference | Open weights, Apache-2.0 (`https://huggingface.co/google/cellgemma-e4b`) |
| Tissue *cis*-eQTL summary statistics | `GTEx v10` | Genetic instruments across whole blood, kidney cortex, tibial artery, and brain cortex | Open public portal (`https://gtexportal.org`) |
| Population disease GWAS summary stats | `FinnGen Release 12` | Outcomes `N14_ACUTERENFAIL`, `N14_DIALYSIS`, `AB1_OTHER_SEPSIS`, `RX_STATIN` (`n = 500,348`) | Open public release (`https://www.finngen.fi/en/access_results`) |
| `eICU-CRD` (North America) | `v2.0` (`10.13026/C2WM1R`) | Multicenter US ICU TTE cohort (208 hospitals) | Controlled credentialed access via PhysioNet (`https://physionet.org/content/eicu-crd/2.0/`) |
| `AmsterdamUMCdb` (Europe) | `v1.0.2` (`10.17026/dans-22u-f8vd`) | European academic ICU TTE validation cohort | Controlled credentialed access via AMDS (`https://amsterdammedicaldatascience.nl`) |
| `INSPIRE` (Asia) | `v1.3` (`10.13026/52km-gt65`) | East Asian perioperative/ICU TTE cohort | Controlled credentialed access via PhysioNet (`https://physionet.org/content/inspire/1.3/`) |

---

## 3. Repository Directory Structure

```text
.
├── config/
│   └── paths_and_params.example.yaml        # Portable configuration template
├── 01_drug_pool/
│   ├── 01_extract_icu_drug_pool.py          # Stage 1A: 3-continent drug intersection & RDKit/PubChem SMILES curation
│   └── outputs/pubchem_cache/*.json         # Cached NCBI PubChem CIDs & canonical SMILES for 104 small molecules
├── 02_sc_signatures/
│   ├── 01_extract_dual_axis_scrna.py        # Stage 1B: GEO GSE167363 & GSE210622 QC and pseudobulk extraction
│   ├── 02_build_cellgemma_inputs.py         # Builds 624 CellGemma-e4b perturbation prompts (0.5 uM & 5.0 uM tiers)
│   └── 03_scrna_rigor_sensitivity.py        # Top-K sweep (K=150/500/1000), donor LODO jackknife, mixed-effects audit
├── 03_cellgemma_screen/
│   ├── Colab_Kaggle_CellGemma_Screen.ipynb  # Self-contained GPU inference notebook (T4 NF4 4-bit / Ampere+ bfloat16)
│   ├── 02_rank_dual_reversal_pairs.py       # Dual-axis reversal scoring (DRI_drug) & ATC comparator pairing
│   └── 03_audit_cellgemma_sensitivity.py    # EC sparsity exclusion/neutral-zero & dose-invariance correlation audits
├── 04_transcriptomics_mr/
│   ├── 01_mars_vanish_bridge.py             # MARS, VANISH & GSE30718 transcriptomic scoring
│   ├── 02_drug_target_cis_mr.py             # Primary 17-target cis-MR & Bayesian colocalization (FinnGen R12)
│   ├── 03_dual_axis_levetiracetam_bridge.py # Levetiracetam dual-axis signature bridging
│   ├── 04_round2_mechanistic_audit.py       # Baseline SV2A vs 52.8-fold FOSL1 induction & paired DeLong biopsy test
│   └── 05_round2_cismr_ldtvs_and_power.py   # 1000G-EUR LD-aware IVW/MR-Egger, 9-gene extension & MDE power curves
├── 05_multicenter_tte/
│   ├── 01_extract_three_continent_tte.py    # DuckDB out-of-core sepsis cohort builder (Sepsis-3 / Angus + KDIGO)
│   ├── 02_run_tte_causal_models.py          # Unclipped overlap weighting, stabilized IPTW, DL RE & HKSJ meta-analysis
│   ├── 03_extract_and_model_dual_axis_trials.py # Active-comparator Trials 1, 2, 3 & 24-hour landmark refit models
│   ├── 04_round2_tte_deep_sensitivity.py    # Phenytoin-excluded ITT, pairwise AEDs, shock interaction, 208-hosp CR1 SEs
│   └── 05_trial2b_propofol_vs_midazolam.py  # Trial 2B continuous-infusion sedative negative-control emulation
├── 06_figures_tables/
│   ├── 01_generate_main_figures.py          # Deterministic vector/600-dpi generator for Fig. 1 - Fig. 5
│   ├── 02_generate_publication_tables.py    # Generates Table 1, Table 2 & Supplementary Tables S1 - S8
│   └── audit_panel_alignment.py             # Automated geometry & zero-collision visual QA gate
├── source_data/
│   ├── DATA_DICTIONARY.md                   # Variable definitions, units & figure/table mapping
│   ├── cellgemma_bundle/                    # Public GEO CellGemma inputs, raw predictions & 624 task scores
│   └── tables/                              # All 15 aggregated summary CSVs (Table 1 - Table 2D, Table S1 - S5C)
├── CITATION.cff                             # GitHub/Zenodo Citation File Format v1.2.0
├── .zenodo.json                             # Zenodo DataCite deposit metadata
├── requirements.txt                         # Direct Python package dependencies
├── requirements.lock.txt                    # Exact frozen package versions used for manuscript generation
├── SHA256SUMS.txt                           # Cryptographic SHA-256 manifest of all release files
└── LICENSE                                  # MIT (code) + CC-BY-4.0 (aggregated source data) + DUA notice
```

---

## 4. Installation and Environment Configuration

### 4.1 Python Environment (CPU Local Pipeline)
Tested on Python `3.12` (compatible with Linux, macOS, and Windows `x86_64`, `>= 12 GB` system RAM; DuckDB streams controlled ICU tables out-of-core within a `4.0 GB` memory ceiling):

```bash
# Option A: Fast deterministic setup with uv (recommended)
uv venv .venv --python 3.12
# Linux/macOS: source .venv/bin/activate | Windows PowerShell: .\.venv\Scripts\Activate.ps1
uv pip install -r requirements.lock.txt

# Option B: Standard pip
python -m venv .venv
pip install -r requirements.txt
```

### 4.2 Environment Variables for Controlled Clinical Databases
After obtaining credentialed access to `eICU-CRD v2.0`, `AmsterdamUMCdb v1.0.2`, and `INSPIRE v1.3`, either place the raw database folders under `./data_controlled/{eicu,amsterdamUMCdb,inspire}` or export environment variables pointing to your read-only local copies:

```bash
# Linux / macOS
export SA_AKI_EICU_DIR="/path/to/eicu-crd-2.0"
export SA_AKI_AMSTERDAM_DIR="/path/to/amsterdamUMCdb-1.0.2"
export SA_AKI_INSPIRE_DIR="/path/to/inspire-1.3"
export SA_AKI_CACHE_DIR="./.cache"
```

```powershell
# Windows PowerShell
$env:SA_AKI_EICU_DIR = "D:\PhysioNet\eicu-crd-2.0"
$env:SA_AKI_AMSTERDAM_DIR = "D:\AMDS\amsterdamUMCdb-1.0.2"
$env:SA_AKI_INSPIRE_DIR = "D:\PhysioNet\inspire-1.3"
$env:SA_AKI_CACHE_DIR = ".\.cache"
```

---

## 5. End-to-End Reproduction Order & Figure/Table Provenance

### Quick Reviewer Track (Zero Controlled ICU Credentials Required)
Reviewers without PhysioNet/AMDS credentials can immediately:
1. Inspect all aggregated clinical/mechanistic outputs and `CellGemma-e4b` task scores in `source_data/tables/` and `source_data/cellgemma_bundle/`.
2. Run **Stages `02`, `03`, and `04`** end-to-end against open public repositories (`NCBI GEO`, `EMBL-EBI BioStudies`, `Hugging Face`, `GTEx v10`, `FinnGen R12`, `Ensembl 1000G-EUR`).

### Full Pipeline Execution (`Stages 01 -> 06`)

| Stage | Command(s) | Typical Runtime | Manuscript Outputs Produced |
|:---|:---|:---|:---|
| **01. Drug Pool** | `python 01_drug_pool/01_extract_icu_drug_pool.py` | ~8 min (CPU) | `104`-drug cross-continental pool, RDKit parent SMILES (`Fig. 2a`, `Table S1`) |
| **02. Single-Cell** | `python 02_sc_signatures/01_extract_dual_axis_scrna.py`<br>`python 02_sc_signatures/02_build_cellgemma_inputs.py`<br>`python 02_sc_signatures/03_scrna_rigor_sensitivity.py` | ~15 min (CPU, auto-downloads GEO) | `38,018` human myeloid/renal profiles, LODO & donor mixed-effects audits (`Fig. 1a-e`, `Table S3B`, `Table S7`) |
| **03. CellGemma** | Run `03_cellgemma_screen/Colab_Kaggle_CellGemma_Screen.ipynb` on Colab/Kaggle T4 GPU (or copy precomputed `source_data/cellgemma_bundle/sa_aki_cellgemma_results.json.gz` to `03_cellgemma_screen/outputs/`), then:<br>`python 03_cellgemma_screen/02_rank_dual_reversal_pairs.py`<br>`python 03_cellgemma_screen/03_audit_cellgemma_sensitivity.py` | ~45 min on 2x T4 GPU; <1 min post-scoring | `624` task scores, `Regimes I-IV`, `EC` sparsity & dose audits (`Fig. 2a-d`, `Table S1`, `Table S6`) |
| **04. Omics & MR** | `python 04_transcriptomics_mr/01_mars_vanish_bridge.py`<br>`python 04_transcriptomics_mr/02_drug_target_cis_mr.py`<br>`python 04_transcriptomics_mr/03_dual_axis_levetiracetam_bridge.py`<br>`python 04_transcriptomics_mr/04_round2_mechanistic_audit.py`<br>`python 04_transcriptomics_mr/05_round2_cismr_ldtvs_and_power.py` | ~25 min (CPU, auto-queries GEO/BioStudies/GTEx/FinnGen/Ensembl) | `MARS`, `VANISH`, `GSE30718` DeLong biopsy test, `FOSL1` 52.8-fold audit, 1000G-EUR LD-aware *cis*-MR & colocalization (`Fig. 3a-d`, `Table S2`, `Table S2B`, `Table S2C`, `Table S3`) |
| **05. 3-Continent TTE** | `python 05_multicenter_tte/01_extract_three_continent_tte.py`<br>`python 05_multicenter_tte/02_run_tte_causal_models.py`<br>`python 05_multicenter_tte/03_extract_and_model_dual_axis_trials.py`<br>`python 05_multicenter_tte/04_round2_tte_deep_sensitivity.py`<br>`python 05_multicenter_tte/05_trial2b_propofol_vs_midazolam.py` | ~30 min (CPU, DuckDB streaming) | Overlap-weighted `Trials 1, 2, 2B, 3`, 24h landmark, phenytoin-excluded ITT, septic shock interaction, 208-hospital CR1 SEs, E-values (`Table 1`, `Table 2`, `Table S4`-`Table S5C`) |
| **06. Figures & QA** | `python 06_figures_tables/02_generate_publication_tables.py`<br>`python 06_figures_tables/01_generate_main_figures.py` | ~2 min (CPU) | Publication `Fig. 1`-`Fig. 5` (`.pdf`, `.svg`, `.png`, `600 dpi .tif`) with built-in strict panel-alignment & collision QA |

---

## 6. Author Guide: Minting a Permanent Zenodo DOI from This Directory (4 Steps)

1. Archived on Zenodo at https://doi.org/10.5281/zenodo.25591466 (Concept DOI: https://doi.org/10.5281/zenodo.25591465).
2. Repository initialized and published at `https://github.com/PromedYang/sa-aki-cellgemma-tte`:
   ```bash
   git init -b main
   git add .
   git commit -m "chore: initial public release v1.0.0 for manuscript submission"
   git remote add origin https://github.com/PromedYang/sa-aki-cellgemma-tte.git
   git push -u origin main
   ```
3. Log into [Zenodo](https://zenodo.org) via GitHub -> *GitHub* settings -> toggle **ON** for `<REPO_NAME>`.
4. Create a GitHub Release tagged `v1.0.0`. Zenodo will automatically archive the release snapshot, parse `.zenodo.json` / `CITATION.cff`, and mint a permanent `10.5281/zenodo.XXXXXXX` DOI to paste into the manuscript `Code Availability` section.


## Supplementary Data Index (*npj Digital Medicine* Alignment, v1.0.3)

All 14 machine-readable supplementary data tables cited in the manuscript (`Supplementary Data 1–14`) are mirrored under `source_data/Supplementary_Data/Supplementary_Data_1.csv` through `Supplementary_Data_14.csv` (SHA-256 byte-identical to `08_submission_package/Supplementary_Data/`).
