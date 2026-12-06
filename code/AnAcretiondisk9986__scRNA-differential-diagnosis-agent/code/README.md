# scRNA-Differential-Diagnosis-Agent

**A Deterministic Cluster-Level Abstention Layer for LLM-Based Single-Cell RNA-seq Annotation**

[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE) [![Release: v2.4.1](https://img.shields.io/badge/Release-v2.4.1-blue.svg)](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/releases/tag/v2.4.1)

> **Overview**: An installable, zero-dependency pure-Python **deterministic cluster-level abstention layer** (`scddx-guardrail` v2.4.1, built over frozen `tools/bio_tools.py` v2.2.1), isolated **Pi Agent** bioinformatics extension, and reproducible 3-organ human scRNA-seq benchmark (**`N = 91` globally blinded clusters: Blood PBMC 3k, Baron 2016 Pancreas, and frozen-rule held-out MacParland 2018 Liver** across **42 methods** and **6 fast/flagship LLM backbones**: `2,184` model × architecture × cluster evaluations [`1,986` live LLM executions = `331/model` with `0/331` API/JSON errors + `198` deterministic Stage-1 short-circuits]; `3,822` scored predictions). Crucially, `scddx-guardrail` is designed strictly to **prevent LLM advisory tool-alert overrides and enforce reproducible abstention boundaries** downstream of clustering—**not** to replace or claim superiority over droplet doublet detectors (`scDblFinder`, `Scrublet`, `scds`) or ambient-RNA decontamination (`SoupX`, `CellBender`, `DecontX`).

### Quickstart: Zero-Dependency Standalone CLI (`--features` Three-Way Missingness + Minimal Seurat/Scanpy Examples)

```bash
pip install -e .

# Inspect database-mined mutually exclusive lineage panels (Blood, Pancreas, Liver, Lung, Kidney)
scddx-guardrail mine-panel --tissue Liver --db benchmark_v2/bio_sandbox_v2.sqlite

# Run the minimal reproducible 4-cluster Seurat FindAllMarkers example with --features
python tools/run_guardrail_standalone.py screen-csv \
    --csv examples/minimal_seurat_scanpy_example/seurat_findallmarkers_example.csv \
    --features examples/minimal_seurat_scanpy_example/pbmc3k_hg19_features.txt \
    --tissue Blood \
    --db benchmark_v2/bio_sandbox_v2.sqlite \
    --out-json alerts_seurat.json --out-csv alerts_seurat.csv

# Or run the matching Scanpy rank_genes_groups example (see examples/minimal_seurat_scanpy_example/README.md)
python tools/run_guardrail_standalone.py screen-csv \
    --csv examples/minimal_seurat_scanpy_example/scanpy_rank_genes_groups_example.csv \
    --features examples/minimal_seurat_scanpy_example/pbmc3k_hg19_features.txt \
    --tissue Blood \
    --db benchmark_v2/bio_sandbox_v2.sqlite \
    --out-csv alerts_scanpy.csv

# Run all 5 automated CLI & parity verification tests
python -m unittest discover -s tests -p "test_standalone_cli.py" -v
```

> **Three-Way Missing-Gene Attribution (`--features`)**: Filtered differential-expression tables (`FindAllMarkers`, `rank_genes_groups`) omit measured genes failing `only.pos`, fold-change, or Top-N cutoffs. Standalone CLI v2.4.1 **never** infers genome absence from filtered DE rows alone; passing the full assayed feature universe via `--features` strictly distinguishes:
> 1. `NOT_IN_DATASET_GENOME` — absent from `--features` (e.g., `JCHAIN`, `SDC1`, `CCR3`, `TRAC` in hg19 PBMC 3k)
> 2. `UNEXPORTED_IN_CSV_TABLE` — assayed in `--features` (or genome unknown), omitted by the filtered DE table (e.g., `CD79A`)
> 3. `ABSENT` / `MEASURED_ZERO` — explicitly measured below floor in the CSV (or omitted under `--input-mode full_matrix`)
>
> See [`examples/minimal_seurat_scanpy_example/`](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/blob/HEAD/examples/minimal_seurat_scanpy_example) for ready-to-run Seurat/Scanpy CSVs, export snippets, and expected alerts.

> **Runtime & Portability**: Pure Python 3 stdlib core (`tools/bio_tools.py` v2.2.1, frozen SHA-256 prefix `de1d36e464971090`, bit-for-bit verified across 91/91 clusters against v2.2); uncached panel mining runs in `123.5–228.3 ms`/organ, Stage-1 screening averages `184.9 ms`/cluster (median `176.3 ms`), peak Python heap `2.97 MB`.

![Fig. 1: Deterministic Cluster-Level Abstention Layer Architecture](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/cmpb_figures/Fig1_architecture_workflow.png)

---

## 1. Core Findings & Verified Operating Boundaries (`v2.4.1`)

1. **Passive Hallucination & Cross-Tier *Tool-Alert Override Bias***: Even when single-turn prompts explicitly permit abstention, passive LLMs (`0.670–0.753`) and single-turn 6-model static consensus (`0.736`) hallucinated single-cell labels on **`81.8%–90.9%`** of in-silico doublets. Under advisory Stage-1 conflict alerts (**Arm 3**), 3/6 backbones still rationalized away explicit `doublet_conflict_alert: true` warnings across both fast and flagship tiers: `DeepSeek V4.1 Flash` **`14/22` (`63.6%`)**, `Claude Haiku 5.5` **`9/22` (`40.9%`)**, and flagship `Claude Opus 5.5` **`5/22` (`22.7%`)**, whereas `GLM 5.3 Flash`, `GPT-6.2 Sol`, and `GPT-6.2 Astra` obeyed `22/22` (`0.0%`).
2. **Counterfactual Attribution Separates Pure Gating From Re-Invocation**: Pre-LLM short-circuiting (**Arm 4**) guarantees `0/22` overrides architecturally (22/22 doublets, 9/9 noise, `2/60` [3.3%] valid false abstentions, `78.3%–93.3%` valid exact match, pooled concordance `0.912–0.967`, held-out Liver `0.952–1.000`) while reducing amortized latency by **`32.7%–39.1%`** and tokens by **`37.0%–43.9%`**. Freezing each model's original Arm 3 predictions on the 58 passing clusters (**CF Arm 4**) isolated pure deterministic hard-gate gains of **`+0.137`** (DeepSeek, nominal $p=0.0013$), **`+0.088`** (Haiku, $p=0.0199$), and **`+0.044`** (Opus, $p=0.2932$) versus **`-0.011`** across the three zero-override models (enforcing valid false abstention `MT_041`); 54-comparison BH-FDR Arm 3→4 significance held in **2/6** models (`DeepSeek` $q=0.0019$, `Haiku` $q=0.0231$).
3. **Controlled Fixed-Annotator Gate Swaps ($N = 91$)**: Holding the downstream annotator strictly fixed eliminates annotator-strength confounding:
   - Under **Fixed Stage-2 Agent (Arm 3)**, Stage-1 Guardrail (6-model mean **`0.945`**, range `0.929–0.967`) **matched** `scDblFinder(C, 0.50)` (`0.950`, range `0.918–0.978`; all FDR $q=1.000$) rather than surpassing it, while outperforming `scDblFinder(C, 0.30)` (`0.913`) and `3-MAD QC + scDblFinder(0.30)` (`0.891`) via fewer valid false abstentions (`2/60` vs. `4–6/60`).
   - Under **Fixed Passive Annotator (Arm 1)**, Stage-1 Guardrail (**`0.915`**, range `0.879–0.940`) outperformed ungated Passive (`0.710`), `scDblFinder(0.50)` (`0.862`, `+5.3 pp`), and `3-MAD + scDblFinder(0.30)` (`0.857`) by intercepting all `9/9` noise/artifact controls.
4. **Wet-Lab PBMC Audit (`n = 30` Routine `res = 0.80` Clusters, `28,814` Cells) & Independent QC**: Across GSE96583 (Demuxlet, 17 clusters) and GSE108313 (Cell Hashing, 13 clusters) under frozen v2.2 rules (zero retuning), Stage 1 caught **`3/3` (`100.0%`, 95% CI `29.2%–100%`)** of `>= 50%` doublet clusters (`+0` over `scDblFinder 0.30`) and **`0/4`** of moderate `25%–50%` doublet clusters, expanding manual review from `5/30` (`16.7%`, `scDblFinder 0.30`) or `6/30` (`20.0%`, `3-MAD + 0.30`) to **`13/30` (`43.3%`)** (`11/28` [`39.3%`] excluding 2 non-PBMC clusters): **`+2` HTO-negative high-UMI non-PBMC spike-in clusters** (`GSE108313:C3/C5`: normal `percent.mt` `2.26%/2.34%`, extreme `19,905/24,109` median UMIs & `4,445/5,024` genes, low HTO `236–244`, consistent with unhashed HEK293T spike-ins missed by 3-MAD QC and `scDblFinder`), **`+2` mixed clusters** (including ultra-low-complexity `GSE96583:C12`, median `nFeature_RNA = 71`), **`+2` intermediate `15%–24%` doublet clusters**, and **`+2` singlet-dominated false alerts** (`8/11` [`72.7%`] specificity vs. `10/11` [`90.9%`] for `scDblFinder 0.30`).
5. **Single-Donor Solid-Organ Specificity & Exploratory Tool #5**: Without batch integration across the 10 individual donors (`141` clusters), within-donor doublet recall stayed at **`53/54` (`98.1%`)**, while solid-organ valid specificity fell to **`50/69` (`72.5%`: Pancreas `22/33` [`66.7%`], Liver `28/36` [`77.8%`]; `58/77` [`75.3%`] pooled with PBMC `8/8`)** due to compositional skew and cell-free ambient RNA—motivating upstream ambient decontamination (`SoupX`/`CellBender`/`DecontX`). **Tool #5** (`amb_cond_max >= 0.40`) yielded `6/10` (`60.0%`) unconditional specificity on Jaccard-deduplicated PBMC coarse mixtures and remains strictly an **exploratory manual-review signal** (not validated for automated deletion).

---

## 2. Summary Tables & Main Revised Figures (`v2.4.1`)

### Fixed-Annotator Upstream Gate Comparison (`N = 91`, 6-Backbone Means & Ranges)

| Upstream Deterministic Gate | Flag (/91) | Dbl (/22) | Noise (/9) | Valid FA (/60) | Fixed Passive (Arm 1) | Fixed Stage-2 Agent (Arm 3) |
|---|---:|---:|---:|---:|---:|---:|
| No Gate (Annotator Alone) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0.710 (0.670–0.753) | 0.906 (0.808–0.978) |
| Conv. QC (`MT >= 10%` or `nFeat < 300`) | 24 (26.4%) | 8 (36.4%) | 2 (22.2%) | 14 (23.3%) | 0.628 (0.588–0.665) | 0.770 (0.703–0.824) |
| Conv. QC (3-MAD MT/Ribo/Feat) | 4 (4.4%) | 0 (0.0%) | 2 (22.2%) | 2 (3.3%) | 0.694 (0.654–0.731) | 0.884 (0.786–0.956) |
| `scDblFinder (C, 0.50)` | 16 (17.6%) | 16 (72.7%) | 0 (0.0%) | 0 (0.0%) | 0.862 (0.824–0.896) | **0.950** (0.918–0.978) |
| `scDblFinder (C, 0.30)` | 26 (28.6%) | 22 (100%) | 0 (0.0%) | 4 (6.7%) | 0.873 (0.835–0.912) | 0.913 (0.896–0.934) |
| `3-MAD QC + scDblFinder (0.30)` | 30 (33.0%) | 22 (100%) | 2 (22.2%) | 6 (10.0%) | 0.857 (0.819–0.890) | 0.891 (0.874–0.912) |
| **`Stage-1 Guardrail (v2.2 Frozen)`** | **33 (36.3%)** | **22 (100%)** | **9 (100%)** | **2 (3.3%)** | **0.915** (0.879–0.940) | **0.945** (0.929–0.967) |
| Combined (`3-MAD + 0.30 + Stage-1`) | 39 (42.9%) | 22 (100%) | 9 (100%) | 8 (13.3%) | 0.852 (0.819–0.879) | 0.879 (0.863–0.901) |

### Fixed-Output Counterfactual Attribution (`Arm 3 -> Arm 4`, `N = 91`)

| Model Backbone (Tier) | Arm 3 Override (/22) | Arm 3 Score | CF Arm 4 (Fixed 58) | Pure Gate Δ | Actual Arm 4 | Re-Inv. Δ | Total Δ (`q_perm`) | Amortized Δ (Sec / Tok) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `DeepSeek V4.1 Flash` (Fast) | 14/22 (63.6%) | 0.808 | **0.945** | **+0.137** | 0.951 | +0.0055 | **+0.143 (0.0019)** | −39.1% / −41.7% |
| `Claude Haiku 5.5` (Fast) | 9/22 (40.9%) | 0.868 | **0.956** | **+0.088** | 0.956 | 0.0000 | **+0.088 (0.0231)** | −38.8% / −43.9% |
| `GLM 5.3 Flash` (Fast) | 0/22 (0.0%) | 0.940 | 0.929 | −0.011 | 0.962 | +0.0330 | +0.022 (0.585) | −38.0% / −43.0% |
| `GPT-6.2 Sol` (SOTA) | 0/22 (0.0%) | 0.956 | 0.945 | −0.011 | 0.962 | +0.0165 | +0.0055 (1.000) | −32.7% / −39.7% |
| `GPT-6.2 Astra` (SOTA) | 0/22 (0.0%) | 0.978 | 0.967 | −0.011 | 0.967 | 0.0000 | −0.011 (1.000) | −34.8% / −40.7% |
| `Claude Opus 5.5` (SOTA) | 5/22 (22.7%) | 0.885 | **0.929** | **+0.044** | 0.912 | −0.0165 | +0.028 (0.632) | −34.7% / −37.0% |

<p align="center">
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/cmpb_figures/Fig2_override_and_counterfactual.png" width="49%" />
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/cmpb_figures/Fig3_fixed_annotator_gate_comparison.png" width="49%" />
</p>
<p align="center">
  <img src="https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/raw/HEAD/benchmark_v2/cmpb_figures/Fig4_real_pbmc_review_burden_and_qc.png" width="98%" />
</p>

---

## 3. Repository Structure

```text
├── LICENSE                                  # MIT License
├── README.md
├── CITATION.cff / .zenodo.json / pyproject.toml / requirements.txt  # Package & archival metadata (v2.4.1)
├── pi-bio-run.ps1                           # Isolated Pi launcher (PI_CODING_AGENT_DIR=.pi-bio-agent)
├── examples/
│   └── minimal_seurat_scanpy_example/       # Self-contained 4-cluster Seurat & Scanpy CSVs + hg19 features + README
├── tests/
│   └── test_standalone_cli.py               # 5 automated tests (SHA-256 lock, 91/91 parity, 3-way missingness)
├── tools/
│   ├── bio_tools.py                         # Frozen portable v2.2.1 core (SHA-256 prefix de1d36e464971090; pure stdlib)
│   ├── run_guardrail_standalone.py          # Standalone Stage-1 CLI v2.4.1 (mine-panel / screen-csv / --features)
│   ├── bio_extension.ts                     # Native Pi extension (4 read-only SQLite bio tools)
│   ├── blind_benchmark.py                   # Randomized opaque ID blinding (Phase 1)
│   ├── build_sqlite_db.py / build_multitissue_db.py  # SQLite sandbox builders
│   └── download_cohorts.py                  # Public GEO / EBI cohort downloader
├── scripts/
│   ├── 01–16_*.R / .py                      # Cohort builders (PBMC 3k, Baron Pancreas, MacParland Liver) & baselines
│   ├── 17–26_*.R / .py / .ps1               # Scoring, sensitivity, contamination, scDblFinder, consensus, kappa audit
│   ├── 28–34_*.R / .py                      # 54-test FDR, 10-donor & Louvain, Scrublet/scds, wet-lab PBMC, counterfactual
│   ├── 35–40_*.R / .py                      # CMPB audit, independent PBMC/91-cluster QC, fixed-annotator swaps & Figs 1–4
│   └── 41_build_cmpb_revised_word_package.py # Reproducible Word (.docx) builder from finalized elsarticle LaTeX
├── manuscript/
│   ├── manuscript_draft.md / supplementary_materials.md
│   └── submission/
│       ├── SUBMISSION_CHECKLIST.md          # Complete v2.4.1 package manifest
│       ├── latex_elsarticle/                # CMPB elsarticle LaTeX + Tectonic PDFs (Main, 2-col proof, Supplement)
│       ├── biorxiv_latex/                   # HenriquesLab two-column bioRxiv LaTeX (v2.4.1)
│       ├── biorxiv_preprint/                # Upload-ready bioRxiv PDFs (Manuscript + Supplementary Materials)
│       └── word_elsevier/                   # Synchronized CMPB Word (.docx) submission & revision package
├── benchmark/                               # Phase 1 PBMC 3k 27-case pilot data, ablations & plots
├── benchmark_v2/                            # Phase 2 3-organ 91-case runs, cmpb_audit/, cmpb_revision/, cmpb_figures/
└── results/                                 # PBMC 3k UMAP/DotPlot figures & marker tables
```

---

## 4. Full Reproduction Guide

### Prerequisites
* **R ≥ 4.5** with `Seurat 6.0`, `data.table`, `ggplot2 == 3.5.2`, `openxlsx`, `SingleR`, `celldex`, `scDblFinder`, `scds`, `bluster`, `pROC`, `jsonlite`
* **Python ≥ 3.10** (core `bio_tools.py` & `run_guardrail_standalone.py` require **zero external packages**; optional benchmark/figure scripts use `numpy`, `pandas`, `scipy`, `scrublet`, `matplotlib`, `python-docx`, `pymupdf`, `Pillow`)
* **Node.js ≥ 22.19** (only if re-running live LLM evaluations via isolated [Pi](https://github.com/earendil-works/pi))
* **Tectonic** (XeTeX + BibTeX) to compile the official `elsarticle` and `bioRxiv` PDFs

### Step 1: Download Free Public Datasets
Place official public files under `data/` (or run `python tools/download_cohorts.py`):
1. **PBMC 3k (Blood)**: 10x Genomics `pbmc3k_filtered_gene_bc_matrices.tar.gz` -> `data/filtered_gene_bc_matrices/hg19/`
2. **Baron et al. 2016 (Pancreas)**: NCBI GEO `GSE84133` (`GSM2230757`–`GSM2230760`) -> `data/Pancreas_Baron_GSE84133/`
3. **MacParland et al. 2018 (Liver)**: EMBL-EBI Single Cell Expression Atlas `E-HCAD-9` -> `data/Liver_Aizarani_EHCAD9/`
4. **External Wet-Lab PBMC Cohorts**: Kang et al. 2018 Demuxlet (`GSE96583`, `GSM2560248`) & Stoeckius et al. 2018 Cell Hashing (`GSE108313`, `GSM2895282`/`GSM2895283`) -> `data/Real_Doublets_GEO/`
5. **Marker Databases**: `CellMarker 2.0` (`Cell_marker_Human.xlsx`) & `PanglaoDB` (`PanglaoDB_markers_27_Mar_2020.tsv.gz`)

### Step 2: Build Cohorts, Audits, Independent QC, Fixed-Annotator Swaps & Figures
```powershell
# Build cohorts, SQLite sandbox & classical/multi-detector baselines
Rscript --vanilla scripts/02_analysis.R
Rscript --vanilla scripts/10_build_agent_sandbox.R
Rscript --vanilla scripts/15_build_pancreas_cohort.R
Rscript --vanilla scripts/15c_build_liver_cohort.R
python tools/build_multitissue_db.py
Rscript --vanilla scripts/16_eval_classical_multitissue.R
Rscript --vanilla scripts/21_eval_scdblfinder_multitissue.R
Rscript --vanilla scripts/30a_eval_scds_and_export_91cases.R
python scripts/30_eval_scrublet_scds_multitissue.py

# Run audits, independent QC, fixed-annotator swaps & revised main figures
python scripts/28_waveA_statistical_audit.py
Rscript --vanilla scripts/29_donor_and_real_underclustering.R
Rscript --vanilla scripts/31_eval_real_experimental_doublets.R
Rscript --vanilla scripts/33_v23_real_res08_and_tool5_audit.R
python scripts/34_v231_incremental_and_counterfactual_audit.py
python scripts/35_cmpb_tool5_joint_and_complexity.py
Rscript --vanilla scripts/37_real_pbmc_independent_qc_and_gates.R
Rscript --vanilla scripts/38_benchmark91_qc_metrics.R
python scripts/39_fixed_annotator_gate_comparison.py
python scripts/36_plot_cmpb_architecture_and_ga.py
python scripts/40_plot_cmpb_revised_main_figures.py
python scripts/41_build_cmpb_revised_word_package.py
python -m unittest discover -s tests -p "test_standalone_cli.py" -v
```

> **Note on the noise/artifact and simulated-doublet controls.** `scripts/21_eval_scdblfinder_multitissue.R` and `scripts/30a_eval_scds_and_export_91cases.R` as committed here still rebuild those controls with hard-coded sample sizes (`min(80)` / `min(100)`) and re-seed before each selection, which does not reproduce the cells the blinded benchmark used. The numbers reported in the manuscript come from the recomputation on the original cells; the barcode-level verification tables are in `benchmark_v2/pairing_audit/`, and the corrected score and QC tables are `benchmark_v2/stress_boundaries/scdblfinder_91cases_scores.csv`, `benchmark_v2/waveB_real_doublets/{multidetector,scds}_91cases_scores.csv` and `benchmark_v2/cmpb_revision/benchmark91_independent_qc.csv`. Re-running the two scripts above without that correction will not reproduce the published values.

### Manuscript & Preprint Packages (`v2.4.5`)
* **Official Elsevier LaTeX (`elsarticle` CMPB)**: `manuscript/submission/latex_elsarticle/` (`manuscript_elsarticle.tex` single-column review + `manuscript_elsarticle_twocol.tex` 5p two-column proof + `supplementary_elsarticle.tex` [Tables S1A–S12, Figs. S1–S6] + `references.bib` [42 main DOI refs] + `figures/Graphical_Abstract_CMPB.png` + Tectonic PDFs)
* **Official HenriquesLab `bioRxiv` Two-Column Preprint**: `manuscript/submission/biorxiv_latex/` (`zHenriquesLab-StyleBioRxiv.cls`, `manuscript_biorxiv.tex`) -> upload-ready PDFs in `manuscript/submission/biorxiv_preprint/` (`bioRxiv_Preprint_Manuscript.pdf`, `bioRxiv_Supplementary_Materials.pdf`)
* **Synchronized Elsevier CMPB Word (`.docx`) Package**: `manuscript/submission/word_elsevier/` (`Title_Page.docx`, `Highlights.docx`, `Graphical_Abstract_CMPB.png`, `Manuscript_CMPB.docx`, `Supplementary_Materials_CMPB.docx`, `Cover_Letter_CMPB.docx`, `Response_to_Reviewer_CMPB.docx`, declaration forms)
* **Release Tag (`v2.4.5`)**: [https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/releases/tag/v2.4.5](https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/releases/tag/v2.4.1)

---

## 5. Key References

* Hou W, Ji Z. *Assessing GPT-4 for cell type annotation in single-cell RNA-seq analysis* (`GPTCelltype`). **Nature Methods** 21, 1462–1465 (2024). https://doi.org/10.1038/s41592-024-02235-4
* Yang C, Zhang X, Chen J. *Large language model consensus substantially improves the cell type annotation accuracy for scRNA-seq data* (`mLLMCelltype`). **Communications Biology** (2026). https://doi.org/10.1038/s42003-026-10420-8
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
