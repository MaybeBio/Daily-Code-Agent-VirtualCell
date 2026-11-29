# scRNA-Differential-Diagnosis-Agent

**Neuro-Symbolic Guardrails Reduce Doublet Hallucination and Tool-Alert Override in Single-Cell RNA-seq Annotation**

[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE) [![Release: v2.3.2](https://img.shields.io/badge/Release-v2.3.2-blue.svg)](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/releases/tag/v2.3.2)

> **Overview**: An open-source, reproducible scRNA-seq cell-type annotation benchmark and lightweight **Pi Agent** neuro-symbolic framework spanning **3 human organs (`N = 91` globally blinded clusters: Blood PBMC 3k, Baron 2016 Pancreas, and frozen-rule held-out MacParland 2018 Liver)** across **42 methods** (**6 fast and flagship LLM backbones × 4 architectures = `2,184` model × architecture × cluster evaluations [`1,986` live LLM executions with `0` API/JSON parse errors + `198` rule-generated Stage-1 abstentions]**, **4 classical baselines**, **2 6-model static consensus rules**, and **12 `scDblFinder`+Passive pipelines**; `3,822` scored predictions), alongside **fixed-output Arm 4 counterfactual attribution**, **multi-detector comparisons (`scDblFinder`, `Scrublet`, `scds`)**, **donor-stratified validation (10 donors)**, and a **primary descriptive zero-retuning external cluster-gating assessment on `28,814` wet-lab PBMCs** (`GSE96583` genetic Demuxlet & `GSE108313` antibody-oligo Cell Hashing; experimental labels used strictly for post hoc evaluation stratification).

---

## 1. Motivation & Core Mechanistic Discoveries

Static scRNA-seq annotation methods and passive single-turn LLMs (`GPTCelltype` / static multi-model voting) suffer from severe structural failure modes when confronted with real-world cluster perturbations (technical marker dropout, heterotypic doublets, and high-mitochondrial/noise artifacts):

1. **Passive LLM & 6-Model Static Consensus Hallucination**: Even flagship models (`GPT-6.2 Astra`, `GPT-6.2 Sol`, `Claude Opus 5.5`) and a **6-model static consensus ensemble** (`0.736` pooled majority vote; distinct from the official multi-round iterative discussion protocol of `mLLMCelltype`) hallucinate single cell-type labels on **`81.8%–90.9%`** of in-silico heterotypic doublets when limited to static Top-20 marker lists (`19–22/31` negative-control hallucinations).
2. **Genome-Annotation Missingness Misattribution (`TRAC` in hg19)**: Agentic LLMs querying absence of canonical negative markers misattribute reference-genome omissions (`0` rows in PBMC 3k `hg19`) to biological absence. Adding explicit `NOT_IN_DATASET_GENOME` vs. biological `ABSENT` reporting eliminates false `TRAC` citations (`3/3 -> 0/3`), yet fails to stop doublet overrides (`3/6 = 50%`) because abundant background lineages attenuate differential detection (`pct_out(CD3D) = 52%`, capping `diff_pct <= 0.32`).
3. **Cross-Model & Cross-Tier *Tool-Alert Override Bias***: When deterministic lineage-conflict alerts are provided as soft prompt hints (Arm 3), LLMs across **both Fast and Flagship tiers** rationalize away explicit `doublet_conflict_alert: true` flags (`DeepSeek V4.1 Flash: 63.6%`, `Claude Haiku 5.5: 40.9%`, **`Claude Opus 5.5: 22.7%`**). Programmatic Stage-1 symbolic gating (**Arm 4 Neuro-Symbolic Guardrail**) enforces **`0.0%` override (`0/22` doublets, `0/9` noise/MT)** model-agnostically while cutting tool calls by 18%–28%, latency by 33%–40%, and token usage by 37%–44%.
4. **Database-Mined Tissue-Adaptive Lineage Panels (`bio_tools.py` v2.2 Frozen)**: Dynamically mined from `CellMarker 2.0` + `PanglaoDB` with zero manually curated lineage marker-gene lists (`u_glob <= 0.10`, `>= 3×` cross-compartment exclusivity over predefined organ compartment schemas), transferring under frozen rules to held-out human **Liver** with **`100%` doublet recall (`8/8`), `100%` noise recall (`3/3`), and `100%` valid specificity (`20/20`)** across `125/180` retrospective hyperparameter grid configurations (`median 95.6%`, `97.8% >= 90%`).
5. **Incremental External Value Over Droplet QC (`res = 0.80`) & Exploratory Tool #5 Review Indicator**: Across `28,814` real wet-lab PBMCs (`GSE96583` Demuxlet + `GSE108313` Cell Hashing, zero retuning, primary descriptive analysis across all 30 standard unsupervised `res = 0.80` clusters), frozen gating detected **`3/3` (`100.0%`)** of `>= 50%` doublet clusters and **`2/2` (`100.0%`)** of HTO-negative/MT artifacts while exposing clear operating boundaries: **`0/4` (`0.0%`)** on `25%–50%` doublet-enriched clusters, **`8/11` (`72.7%`)** specificity on singlet-dominated clusters (experimental doublet fraction `< 15%` and dominant compartment `>= 85%`), and **`1/5`** vs. **`5/5`** on mixed-partner Louvain doublet clouds. Directly relative to cluster-aggregated `scDblFinder` (paper-defined `0.30` threshold; `5/30` clusters flagged), adding Stage-1 gating adds **`+0`** additional `>= 50%` doublet clusters while flagging **`+6`** extra non-singlet anomalies/mixtures (`+2` artifacts, `+2` mixed, `+2` intermediate 15%–24% clusters) alongside **`+2`** extra singlet-dominated false alerts (`+8` total clusters for manual review). **Tool #5** remains strictly an **exploratory manual-review indicator** (not validated for automated deletion), with `40.0%` blind Jaccard-deduplicated false-doublet flags on real PBMC coarse singlet mixtures.

---

## 2. Main Multi-Organ Benchmark Results (`N = 91`, 6 Models, 2,184 Evaluations: 1,986 Live LLM + 198 Rule-Gated)

![3-Organ Blinded Benchmark across 6 Models](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/multitissue_main_figure.png)

All 42 methods (`3,822` scored predictions) were evaluated under a **`0 / 0.5 / 1` subtype-concordance + safe-abstention rubric** ([`scripts/17_score_multitissue_benchmark.R`](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/blob/HEAD/scripts/17_score_multitissue_benchmark.R)), audited via an internal automated-rubric fidelity check across `N = 200` stratified predictions ([`scripts/26_audit_rubric_kappa.py`](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/blob/HEAD/scripts/26_audit_rubric_kappa.py): **99.0% exact agreement**, **unweighted κ = 0.971**, **quadratic-weighted κ = 0.990**), tightened `Strict2`/`Strict3` synonym sensitivity re-scoring, and **54-comparison hierarchical cluster-blocked permutation & Wilcoxon FDR inference** ([`scripts/28_waveA_statistical_audit.py`](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/blob/HEAD/scripts/28_waveA_statistical_audit.py), `N_eff = 61` biological cluster blocks).

| Method / Architecture (`N = 91`) | Blood (27) | Pancreas (33) | **Liver Held-Out (31)** | Clean (30) | Dropout (30) | Doublet (22) | Noise (9) | **Pooled Score** | Halluc (/31) | False Abs (/60) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0a. CellMarker 2.0 (FDR)` | 0.444 | 0.591 | 0.548 | 0.733 | 0.683 | 0.045 | 0.556 | **0.533** | 25 | 0 |
| `0b. PanglaoDB (FDR)` | 0.481 | 0.667 | 0.581 | 0.783 | 0.717 | 0.045 | 0.778 | **0.582** | 23 | 1 |
| `0c. SingleR (HPCA pruned)` | 0.556 | 0.273 | 0.387 | 0.517 | 0.517 | 0.182 | 0.111 | **0.396** | 26 | 0 |
| `0d. SingleR (Blueprint pruned)` | 0.444 | 0.394 | 0.484 | 0.567 | 0.567 | 0.227 | 0.111 | **0.440** | 25 | 2 |
| `1a. 6-Model Static Consensus (Majority)` | 0.722 | 0.682 | 0.806 | 0.950 | 0.883 | 0.136 | 1.000 | **0.736** | 19 | 0 |
| `1b. 6-Model Static Consensus (Entropy)` | 0.648 | 0.621 | 0.742 | 0.767 | 0.700 | 0.364 | 1.000 | **0.670** | 14 | 14 |
| `1. Passive LLM` (Fast: DS / Haiku / GLM) | 0.741 / 0.685 / 0.722 | 0.576 / 0.667 / 0.636 | 0.774 / 0.806 / 0.710 | 0.917–0.967 | 0.817–0.867 | 0.091–0.182 | 0.667–0.889 | **0.692 / 0.720 / 0.687** | 20–22 | 0 |
| `1. Passive LLM` (SOTA: Sol / Astra / Opus) | 0.759 / 0.815 / 0.630 | 0.682 / 0.697 / 0.591 | 0.774 / 0.758 / 0.790 | 0.917–0.950 | 0.783–0.950 | 0.136–0.182 | 0.778–0.889 | **0.736 / 0.753 / 0.670** | 19–21 | 0–3 |
| `1d. scDblFinder(C)+Passive` (6-Model Range) | 0.778–0.926 | 0.758–0.879 | 0.839–0.935 | 0.917–0.967 | 0.783–0.950 | 0.727–0.818 | 0.667–0.889 | **0.824–0.896** | 5–8 | 0–3 |
| `2. Agentic Free` (Fast / SOTA) | 0.833–0.852 / 0.833–0.963 | 0.697–0.742 / 0.773–0.985 | 0.855–0.871 / 0.887–0.935 | 0.950–0.967 | 0.900–0.983 | 0.318–0.955 | 0.778–1.000 | **0.797–0.819 / 0.830–0.962** | 1–15 | 0–1 |
| `3. Agentic+Panel` (Fast / SOTA) | 0.852–0.944 / 0.852–0.963 | 0.727–0.924 / 0.833–0.970 | 0.855–0.952 / 0.968–1.000 | 0.917–1.000 | 0.867–0.950 | 0.364–1.000 | 0.889–1.000 | **0.808–0.940 / 0.885–0.978** | 0–14 | 0–1 |
| **`4. Guardrail [DeepSeek V4.1 Flash]`** | **0.981** | **0.894** | **0.984** | **0.967** | **0.883** | **1.000** | **1.000** | **0.951** | **0** | **2** |
| **`4. Guardrail [Claude Haiku 5.5]`** | **0.944** | **0.924** | **1.000** | **0.950** | **0.917** | **1.000** | **1.000** | **0.956** | **0** | **2** |
| **`4. Guardrail [GLM 5.3 Flash]`** | **1.000** | **0.894** | **1.000** | **0.950** | **0.933** | **1.000** | **1.000** | **0.962** | **0** | **2** |
| **`4. Guardrail [GPT-6.2 Sol (SOTA)]`** | **0.963** | **0.939** | **0.984** | **0.933** | **0.950** | **1.000** | **1.000** | **0.962** | **0** | **2** |
| **`4. Guardrail [GPT-6.2 Astra (SOTA)]`** | **0.963** | **0.939** | **1.000** | **0.950** | **0.950** | **1.000** | **1.000** | **0.967** | **0** | **2** |
| **`4. Guardrail [Claude Opus 5.5 (SOTA)]`** | **0.944** | **0.848** | **0.952** | **0.900** | **0.833** | **1.000** | **1.000** | **0.912** | **0** | **2** |

> **Key Takeaway**: Under deterministic Stage-1 symbolic gating, economical **Fast-tier models** (`DeepSeek V4.1 Flash`, `Claude Haiku 5.5`, `GLM 5.3 Flash`) achieved observed benchmark scores of **`0.951–0.962`** alongside Flagship models at **`0.912–0.967`** (`Claude Opus 5.5`: `0.912`, `GPT-6.2 Sol`: `0.962`, `GPT-6.2 Astra`: `0.967`; no formal tier-equivalence test conducted), while every Arm 4 model significantly outperformed all four classical baselines (`q_perm = 1.5e-4`, `q_W61 <= 1.4e-6`), 6-model static consensus (`q_perm <= 0.0024`, `q_W61 <= 7.2e-5`), and its own Passive LLM (`q_perm = 1.5e-4`) across the 54-comparison BH-FDR family.

### Diagnostic, Stress-Boundary & Wet-Lab External Validation Visualizations

<p align="center">
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/cross_model_condition_plot.png" width="49%" />
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/sota_override_rate_plot.png" width="49%" />
</p>
<p align="center">
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/stress_boundaries/scdblfinder_vs_guardrail_plot.png" width="49%" />
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/stress_boundaries/coexpr_doublet_vs_undercluster_plot.png" width="49%" />
</p>
<p align="center">
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/sensitivity/hyperparam_sensitivity_heatmap.png" width="49%" />
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/stress_boundaries/doublet_contamination_gradient_plot.png" width="49%" />
</p>
<p align="center">
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/waveB_real_doublets/Fig7_real_experimental_doublets.png" width="98%" />
</p>

---

## 3. Repository Structure

```text
├── LICENSE                                  # MIT License
├── README.md
├── CITATION.cff / .zenodo.json              # Machine-readable citation & Zenodo metadata (v2.3.2)
├── pi-bio-run.ps1                           # Isolated Pi launcher (PI_CODING_AGENT_DIR=.pi-bio-agent)
├── manuscript/
│   ├── manuscript_draft.md                  # Full IMRaD manuscript (v2.3.2)
│   ├── supplementary_materials.md           # Supplementary Methods S1–S4, Tables S1–S11, Figures S1–S3
│   └── submission/                          # Compiled LaTeX (elsarticle + bioRxiv), PDFs, Word docs, ZIPs
├── tools/
│   ├── bio_tools.py                         # Frozen v2.2 database-mined SQLite bioinformatics CLI
│   ├── bio_extension.ts                     # Native Pi extension (4 read-only bio tools)
│   ├── blind_benchmark.py                   # Randomized opaque ID blinding (Phase 1)
│   ├── build_sqlite_db.py                   # Phase 1 SQLite indexer
│   ├── build_multitissue_db.py              # Phase 2 3-organ SQLite builder (MT_001..MT_091)
│   └── download_cohorts.py                  # Public GEO / EBI cohort downloader
├── scripts/
│   ├── 01–13_*.R / .py                      # Phase 1 PBMC 3k pipeline, baselines & 27-case runner/scorer
│   ├── 14–16_*.R                            # Pancreas (Baron 2016) & Liver (MacParland 2018) cohort builders
│   ├── 17_score_multitissue_benchmark.R     # Audited 0/0.5/1 scorer & paired Wilcoxon tests (N = 91)
│   ├── 18_hyperparam_sensitivity.py         # 180-config 3D + 1D hyperparameter sensitivity grid
│   ├── 19_contamination_and_coexpr.R        # 1,188-cluster contamination gradient & Tool #5 co-expression
│   ├── 20–21_*scdblfinder*.R                # scDblFinder unsupervised & cluster-aware evaluation
│   ├── 22_run_p0_suite.ps1                  # Reproducible multi-model benchmark execution driver
│   ├── 23_eval_consensus_and_overrides.py   # 6-model static consensus & override audit
│   ├── 24–25_plot_*.R                       # Publication-grade 300-dpi ggplot2 (3.5.2) figure scripts
│   ├── 26_audit_rubric_kappa.py             # Stratified 200-prediction internal rubric fidelity audit
│   ├── 27_build_submission_package.py       # Automated elsarticle + bioRxiv LaTeX/PDF + Word builder
│   ├── 28_waveA_statistical_audit.py        # 54-comparison hierarchical block-bootstrap/permutation FDR audit
│   ├── 29_donor_and_real_underclustering.R  # Donor-stratified validation (10 donors) & real Louvain mixtures
│   ├── 30a–30_*                             # Multi-detector (scDblFinder, Scrublet, scds) 91-cluster suite
│   ├── 31a–32_*                             # Wet-lab external validation (GSE96583 & GSE108313) & Fig 7
│   ├── 33_v23_real_res08_and_tool5_audit.R  # Unsupervised res=0.80 summary & symmetric Tool #5 audit
│   └── 34_v231_incremental_and_counterfactual_audit.py  # PBMC incremental value & Arm 4 counterfactual audit
├── benchmark/                               # Phase 1 PBMC 3k 27-case data, P0-3 ablation, scores & plots
├── benchmark_v2/                            # Phase 2 3-organ 91-case runs, waveA/waveB audits, CSVs/PNGs
└── results/                                 # PBMC 3k canonical UMAP/DotPlot figures & marker tables
```

---

## 4. Full Reproduction Guide

### Prerequisites
* **R ≥ 4.5** with `Seurat 6.0`, `data.table`, `ggplot2 == 3.5.2` (pin for Seurat 6.0 compatibility), `openxlsx`, `SingleR`, `celldex`, `scDblFinder`, `scds`, `bluster`, `pROC`, `jsonlite`
* **Python ≥ 3.11** (`numpy`, `pandas`, `scipy`, `scrublet`, `python-docx`, `pymupdf`; `bio_tools.py` itself uses stdlib only)
* **Node.js ≥ 22.19** (to run isolated [Pi](https://github.com/earendil-works/pi) from TypeScript source)
* **Tectonic** (XeTeX + BibTeX) to compile the official `elsarticle` and `bioRxiv` PDFs

### Step 1: Download Free Public Datasets
Place official public files under `data/` (or run `python tools/download_cohorts.py`):
1. **PBMC 3k (Blood)**: 10x Genomics `pbmc3k_filtered_gene_bc_matrices.tar.gz` -> `data/filtered_gene_bc_matrices/hg19/`
2. **Baron et al. 2016 (Pancreas)**: NCBI GEO `GSE84133` (`GSM2230757`–`GSM2230760`) -> `data/Pancreas_Baron_GSE84133/`
3. **MacParland et al. 2018 (Liver)**: EMBL-EBI Single Cell Expression Atlas `E-HCAD-9` -> `data/Liver_Aizarani_EHCAD9/`
4. **External Wet-Lab PBMC Cohorts**: Kang et al. 2018 Demuxlet (`GSE96583`, `GSM2560248`) & Stoeckius et al. 2018 Cell Hashing (`GSE108313`, `GSM2895282`/`GSM2895283`) -> `data/Real_Doublets_GEO/`
5. **Marker Databases**: `CellMarker 2.0` (`Cell_marker_Human.xlsx`) & `PanglaoDB` (`PanglaoDB_markers_27_Mar_2020.tsv.gz`)

### Step 2: Build Cohorts, SQLite Sandbox & Classical/Multi-Detector Baselines
```powershell
Rscript --vanilla scripts/02_analysis.R
Rscript --vanilla scripts/10_build_agent_sandbox.R
Rscript --vanilla scripts/15_build_pancreas_cohort.R
Rscript --vanilla scripts/15c_build_liver_cohort.R
python tools/build_multitissue_db.py

Rscript --vanilla scripts/16_eval_classical_multitissue.R
Rscript --vanilla scripts/21_eval_scdblfinder_multitissue.R
Rscript --vanilla scripts/30a_eval_scds_and_export_91cases.R
python scripts/30_eval_scrublet_scds_multitissue.py
```

### Step 3: Run 6-Model Blinded Benchmark, Audits, Wet-Lab Validation & Package Build
```powershell
# Configure your API key in environment (never commit keys)
python scripts/11_run_pi_benchmark.py --benchmark-dir benchmark_v2 --mode passive           --model <provider/model>
python scripts/11_run_pi_benchmark.py --benchmark-dir benchmark_v2 --mode agentic           --model <provider/model>
python scripts/11_run_pi_benchmark.py --benchmark-dir benchmark_v2 --mode agentic_panel     --model <provider/model>
python scripts/11_run_pi_benchmark.py --benchmark-dir benchmark_v2 --mode agentic_guardrail --model <provider/model>

python scripts/23_eval_consensus_and_overrides.py
python scripts/18_hyperparam_sensitivity.py
Rscript --vanilla scripts/19_contamination_and_coexpr.R
Rscript --vanilla scripts/17_score_multitissue_benchmark.R
python scripts/26_audit_rubric_kappa.py
python scripts/28_waveA_statistical_audit.py
Rscript --vanilla scripts/29_donor_and_real_underclustering.R
Rscript --vanilla scripts/31_eval_real_experimental_doublets.R
Rscript --vanilla scripts/33_v23_real_res08_and_tool5_audit.R
python scripts/34_v231_incremental_and_counterfactual_audit.py
Rscript --vanilla scripts/24_plot_p1_robustness_figures.R
Rscript --vanilla scripts/24b_plot_scdblfinder_comparison.R
Rscript --vanilla scripts/25_plot_main_multitissue_figure.R
Rscript --vanilla scripts/32_plot_fig7_real_doublets.R
python scripts/27_build_submission_package.py
```

### Manuscript & Ready-to-Submit Packages (`v2.3.2`)
* **Markdown Drafts**: `manuscript/manuscript_draft.md` & `manuscript/supplementary_materials.md`
* **Official Elsevier LaTeX (`elsarticle`)**: `manuscript/submission/latex_elsarticle/` (`manuscript_elsarticle.tex` single-column review + `manuscript_elsarticle_twocol.tex` 5p two-column journal proof + `supplementary_elsarticle.tex` + `references.bib` + Tectonic-compiled PDFs)
* **Official HenriquesLab `bioRxiv` Two-Column LaTeX**: `manuscript/submission/biorxiv_latex/` (`zHenriquesLab-StyleBioRxiv.cls`, `zHenriquesLab-StyleBib.bst`, `manuscript_biorxiv.tex`) -> compiled PDFs in `manuscript/submission/biorxiv_preprint/`
* **Elsevier Word (`.docx`)**: `manuscript/submission/word_elsevier/` (`Title_Page.docx`, `Highlights.docx`, `Manuscript_Elsevier.docx`, `Supplementary_Materials_Elsevier.docx`, `Cover_Letter_CBM.docx`)
* **Release Archive (`v2.3.2`)**: [https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/releases/tag/v2.3.2](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/releases/tag/v2.3.2)

---

## 5. References

* Hou W, Ji Z. *Assessing GPT-4 for cell type annotation in single-cell RNA-seq analysis* (`GPTCelltype`). **Nature Methods** 21, 1462–1465 (2024). https://doi.org/10.1038/s41592-024-02235-4
* Yang C, Zhang X, Chen J. *Large language model consensus substantially improves the cell type annotation accuracy for scRNA-seq data* (`mLLMCelltype`). **Communications Biology** (2026) / bioRxiv (2025). https://doi.org/10.1038/s42003-026-10420-8
* Germain PL, Lun A, Garcia Meixide C, Macnair W, Robinson MD. *Doublet identification in single-cell sequencing data using `scDblFinder`*. **F1000Research** 10, 979 (2022). https://doi.org/10.12688/f1000research.73600.2
* Wolock SL, Lopez R, Klein AM. *Scrublet: computational identification of cell doublets in single-cell transcriptomic data*. **Cell Systems** 8(4), 281–291.e9 (2019). https://doi.org/10.1016/j.cels.2018.11.005
* Bais AS, Kostka D. *scds: computational annotation of doublets in single-cell RNA sequencing data*. **Bioinformatics** 36(4), 1150–1158 (2020). https://doi.org/10.1093/bioinformatics/btz698
* Aran D et al. *Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage* (`SingleR`). **Nature Immunology** 20, 163–172 (2019).
* Hu C et al. *CellMarker 2.0: an updated database of manually curated cell markers in human/mouse and web tools based on scRNA-seq data*. **Nucleic Acids Research** 51, D870–D876 (2023).
* Franzén O, Gan LM, Björkegren JLM. *PanglaoDB: a web server for exploration of mouse and human single-cell RNA sequencing data*. **Database** 2019, baz046 (2019).
* Baron M et al. *A single-cell transcriptomic map of the human and mouse pancreas reveals inter- and intra-cell population structure*. **Cell Systems** 3, 346–360 (2016).
* MacParland SA et al. *Single cell RNA sequencing of human liver reveals distinct intrahepatic macrophage populations*. **Nature Communications** 9, 4383 (2018).
* Kang HM et al. *Multiplexed droplet single-cell RNA-sequencing using natural genetic variation*. **Nature Biotechnology** 36(1), 89–94 (2018). https://doi.org/10.1038/nbt.4042
* Stoeckius M et al. *Cell Hashing with barcoded antibodies enables multiplexing and doublet detection for single cell genomics*. **Genome Biology** 19, 224 (2018). https://doi.org/10.1186/s13059-018-1603-1
* Hao Y et al. *Dictionary learning for integrative, multimodal and scalable single-cell analysis* (Seurat v5). **Nature Biotechnology** 42, 293–304 (2024).
