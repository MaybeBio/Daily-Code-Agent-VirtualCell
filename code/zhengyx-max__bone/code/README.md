# Orthogonal Macrophage Dual-Axis Probing Across Human Osteosarcoma and Solid-Tumor Bone Metastases

Official Python and PyTorch code release for the manuscript:

> **Zero-masked foundation-model probing disentangles orthogonal macrophage axes across human osteosarcoma and solid-tumor bone metastases**

## Overview

Lipid-associated macrophages expressing *SPP1*, *GPNMB*, and *APOE* dominate osteolytic bone tumors yet exhibit inconsistent clinical associations across cohorts. Conventional single-cell and bulk transcriptomic workflows frequently conflate obligatory bone-remodeling machinery with conditional immune states due to donor-pooled pseudoreplication, circular reuse of lineage markers in downstream module scores, and low-rank linear projections that entangle biological co-regulation with capture depth.

This repository provides a circularity-free multi-omics and foundation-model probing framework spanning **41 human malignant bone lesions** (21 primary osteosarcomas comprising 184,910 QC-passing cells, plus 20 surgical adult solid-tumor bone metastases from breast, lung, renal, and esophageal carcinomas alongside five healthy bone marrow controls), **nine 10x Visium spatial bone sections** (9,660 in-tissue capture spots), and **two clinical osteosarcoma survival cohorts** (137 patients):

- **Patient-as-Unit Anti-Circularity & De Novo Cell Re-Selection:** Within-patient partial-rank modeling adjusted for library depth and mitochondrial fraction against 1,000 expression- and detection-caliper-matched random gene-set nulls per tumor, 98 single/paired/joint gene-deletion specifications, Law of Total Covariance state-mixture decomposition, and 20-gene-masked *de novo* macrophage re-selection.
- **Multi-Tier Zero-Masked `scFoundation` Probing & Counterfactual Knockouts:** Simultaneous erasure of 20 (`Mask-20`), 26 (`Mask-26`: all 15 `A15` lysosomal + 5 `B5` osteolytic-lipid + 6 `MHCII6` antigen-presentation transcripts), or 86 (`Mask-86`: core + 60 pathway, V-ATPase, lipid-efflux, pan-HLA, and interferon paralogs) genes prior to frozen 3,072-dimensional `scFoundation` encoding, benchmarked via 14-fold leave-one-patient-out (LOPO) GCV Ridge probing against classical linear baselines (`PCA-30`, `HVG-2000 PCA-30`, `TruncatedSVD-30`, and `Direct 3,072-Gene Ridge`), 85% binomial UMI dropout stress tests, and regression-free counterfactual knockout displacement vectors ($\Delta\mathbf{e}_{\mathrm{AB}}$ vs. $\Delta\mathbf{e}_{\mathrm{MHCII}}$).
- **Spatial Niche, Paracrine Ecology, Clinical Survival & Zero-Shot Cross-Cancer Transfer:** Covariate-adjusted spatial anchoring at *CTSK*/*ACP5* osteoclastic resorption fronts, intracellular hypoxia/UPR versus *IFNG*/*STAT1*/*CIITA* microenvironmental gating, multivariable Cox and Kaplan-Meier quadrant survival modeling, and zero-shot projection of 26-gene-masked pediatric osteosarcoma probes onto 20 surgical adult solid-tumor bone metastases.

---

## Repository Structure

```text
bone/
├── configs/
│   ├── dual_axis_programs.json                 # Canonical A15, B5, MHCII6 modules, caliper rules & deletion specs
│   ├── mask_definitions.json                   # Exact 20-, 26-, and 86-gene zero-masking indices on the 19,264-gene axis
│   ├── osteosarcoma_21patient_registry.tsv     # 21-patient primary osteosarcoma cohort manifest (relative data paths)
│   └── clinical_survival_rosters.tsv           # Harmonized TARGET-OS (n=84) & GSE21257 (n=53) survival metadata
├── utils/
│   ├── paths.py                                # Dynamic environment-driven path resolution ($BONE_DATA_ROOT)
│   └── stats_common.py                         # Rank-partial correlation, closed-form primal/dual GCV Ridge & FDR helpers
├── osteosarcoma_discovery/
│   ├── caliper_nulls_and_gene_deletions.py     # 1,000 caliper-matched nulls, 98 gene deletions & covariance decomposition
│   ├── intracellular_tf_pathway_gating.py      # Monocyte-to-TAM transitions, 44-TF & 13-pathway partial-rank screens
│   └── whole_tme_paracrine_ecology.py          # 184,910-cell TME compartment fractions & paracrine ligand flux analysis
├── scfoundation_probing/
│   ├── prepare_19264_inputs_and_baselines.py   # 19,264-gene matrix alignment, binomial UMI dropout & classical baselines
│   ├── run_classical_lopo_baselines.py         # Fast 14-fold LOPO PCA-30, HVG-PCA-30, TruncatedSVD-30 & Direct Ridge
│   ├── encode_zero_masked_scfoundation.py      # Frozen 3,072D scFoundation encoder (Full, Mask-26, Mask-86, Dropout-85%)
│   └── evaluate_probing_and_counterfactuals.py # 14-fold LOPO orthogonality, counterfactual knockouts & zero-shot transfer
├── spatial_and_clinical/
│   ├── spatial_visium_niche_modeling.py        # 9 primary osteosarcoma 10x Visium sections (GSE293065, 9,660 spots)
│   └── clinical_survival_stratification.py     # Mask-20 latent attribution & TARGET-OS / GSE21257 Cox survival models
├── bone_metastasis/
│   └── evaluate_bone_metastasis_cohorts.py     # Parameter-frozen evaluation across 20 surgical adult bone metastases
├── figures/
│   ├── style_bone_figures.py                   # Vector publication styling, color palettes & composite layout primitives
│   ├── plot_fig1_and_fig2.py                   # Main Fig. 1 (framework) & Fig. 2 (osteosarcoma dual-axis discovery)
│   ├── plot_fig3_fig8_and_figS5.py             # Main Fig. 3 (scFoundation probing), Fig. 8 (bone metastasis) & Fig. S5
│   ├── plot_fig4_spatial_niche.py              # Main Fig. 4 (10x Visium osteolytic resorption niche & local gating)
│   ├── plot_fig5_to_fig7.py                    # Main Fig. 5 (intracellular gating), Fig. 6 (TME ecology) & Fig. 7 (survival)
│   └── plot_supp_figS1_to_figS4.py             # Supplementary Figs. S1-S4 (de novo re-selection, controls & spatial maps)
├── environment.yml
├── requirements.txt
└── LICENSE
```

---

## Environment Setup

Create and activate the Conda environment (Python 3.10, PyTorch, Scanpy/AnnData, scikit-learn, lifelines, h5py, and Matplotlib):

```bash
conda env create -f environment.yml
conda activate bone_dual_axis
```

Alternatively, install dependencies into an existing Python >= 3.10 environment via `pip`:

```bash
pip install -r requirements.txt
```

For GPU-accelerated `scFoundation` encoding (`scfoundation_probing/encode_zero_masked_scfoundation.py`) and 19,264-gene vocabulary alignment (`OS_scRNA_gene_index.19264.tsv`), clone the official [scFoundation repository](https://github.com/biomap-research/scFoundation) and download the pre-trained cell checkpoint (`models.ckpt`).

---

## Data Root Configuration & Public Datasets

All dataset, checkpoint, and output locations are resolved dynamically via environment variables defined in `utils/paths.py` (no hardcoded machine paths):

```bash
export BONE_DATA_ROOT=/path/to/bone_data
export BONE_OUTPUT_ROOT=/path/to/bone_outputs
export SCFOUNDATION_SOURCE_DIR=/path/to/scFoundation
export SCFOUNDATION_CKPT=/path/to/scFoundation/model/models/models.ckpt
```

Expected directory layout under `$BONE_DATA_ROOT`:

```text
$BONE_DATA_ROOT/
├── primary_osteosarcoma/
│   ├── native/                                 # Per-library native sparse count matrices, features & QC tables
│   ├── identity/                               # Cell-type annotation & 20-gene-masked de novo re-selection tables
│   └── common_expression/                      # Harmonized 21-patient expression matrix & gene matching features
├── scfoundation_inputs/
│   ├── osteosarcoma_7919/                      # 7,919 primary osteosarcoma macrophage metadata & expression inputs
│   ├── mapped_19264/                           # 19,264-gene aligned count matrices & deterministic dropout matrices
│   └── osteosarcoma_embeddings/                # Full & Mask-20 3,072D scFoundation embeddings
├── spatial_visium/
│   └── GSE293065/                              # PT1-PT9 *_filtered_feature_bc_matrix.h5 & *_tissue_positions.csv.gz
├── clinical_cohorts/
│   ├── TARGET-OS/                              # GDC TARGET-OS RNA-seq expression & clinical follow-up
│   ├── GSE21257/                               # GSE21257 Illumina expression matrix & metastasis/survival metadata
│   ├── GSE39055/                               # Secondary cohort expression & platform annotation
│   └── feature_maps/                           # GENCODEv36 and GPL10295 symbol mapping tables
├── bone_metastasis/
│   ├── annotated_cohorts/                      # Processed AnnData (.h5ad) files for GSE266330, GSE202813, etc.
│   └── manifests/                              # Patient-level specimen & strict myeloid QC manifests
└── figure_source_tables/                       # Derived patient- and spot-level summary tables for vector plotting
```

### Public Data Accessions

| Cohort Role | Accession / Source | Modality & Sample Scope |
| :--- | :--- | :--- |
| Primary osteosarcoma discovery & validation | GEO `GSE162454`, `GSE299023`, `GSE152048`; Code Ocean `9535428` | scRNA-seq across 21 primary bone osteosarcomas (184,910 QC cells; 14 treatment-naive, 7 post-chemotherapy) |
| Spatial osteolytic niche modeling | GEO `GSE293065` (`GSM8875097`-`GSM8875105`) | 10x Genomics Visium spatial transcriptomics across 9 primary bone sections (9,660 in-tissue spots) |
| Clinical survival stratification | NCI GDC `TARGET-OS`; GEO `GSE21257` | Bulk transcriptomics with overall and metastasis-free survival across 137 patients ($n=84$ and $n=53$) |
| Adult solid-tumor bone metastases | GEO `GSE266330`, `GSE202813` | scRNA-seq across 20 surgical adult breast, lung, renal, and esophageal bone metastases + 5 healthy bone marrow donors |
| Additional bone-niche & platform boundary controls | GEO `GSE143791`, `GSE149201`, `GSE198896`, `GSE270231`, `GSE318840`; AWS `sid-osteosarc` | External surgical resection, snRNA-seq, and 10x FLEX hybrid-capture boundary benchmarks |

---

## Usage & Reproducibility Pipeline

### 1. Primary Osteosarcoma Dual-Axis Discovery & Anti-Circularity Controls

Run the 1,000 caliper-matched random background gene-set nulls, exhaustive 98 gene-deletion specifications, Law of Total Covariance state-mixture decomposition, intracellular 44-TF / 13-pathway partial-rank screens, and 184,910-cell whole-TME paracrine ligand flux analysis:

```bash
python osteosarcoma_discovery/caliper_nulls_and_gene_deletions.py
python osteosarcoma_discovery/intracellular_tf_pathway_gating.py
python osteosarcoma_discovery/whole_tme_paracrine_ecology.py
```

### 2. Multi-Tier Zero-Masked `scFoundation` Probing & Classical Baselines

Construct the 19,264-gene `scFoundation`-aligned count matrices (including deterministic 85% binomial UMI dropout matrices), execute classical 14-fold LOPO linear baselines (`PCA-30`, `HVG-2000 PCA-30`, `TruncatedSVD-30`, `Direct Ridge`), encode frozen 3,072D `scFoundation` representations under `Full`, `Mask-26`, `Mask-86`, and `Mask-26 + 85% Dropout`, and evaluate LOPO probe orthogonality alongside probe-free counterfactual knockouts:

```bash
python scfoundation_probing/prepare_19264_inputs_and_baselines.py
python scfoundation_probing/run_classical_lopo_baselines.py

# GPU encoding with frozen scFoundation checkpoint (adjust --gpu and --n-workers to hardware)
python scfoundation_probing/encode_zero_masked_scfoundation.py run --gpu 0 --n-workers 2

# Out-of-patient LOPO evaluation, counterfactual knockout geometry & zero-shot adult transfer
python scfoundation_probing/evaluate_probing_and_counterfactuals.py
```

### 3. Spatial 10x Visium Niche & Clinical Survival Stratification

Quantify spot-level `A15`-`B5` co-variation, radial distance decay from *CTSK*/*ACP5* osteoclastic resorption fronts, local $k=6$ neighborhood MHC-II gating across `GSE293065`, and multivariable Cox / Kaplan-Meier quadrant survival models across `TARGET-OS` and `GSE21257`:

```bash
python spatial_and_clinical/spatial_visium_niche_modeling.py
python spatial_and_clinical/clinical_survival_stratification.py
```

### 4. Adult Solid-Tumor Bone-Metastasis Generalization

Evaluate parameter-frozen monocyte-to-bone-TAM `B5` induction, patient-as-unit caliper-matched partial-rank conservation, and hypoxia versus *IFNG*/*STAT1* MHC-II gating across adult breast, lung, renal, and esophageal bone metastases and healthy bone marrow controls:

```bash
python bone_metastasis/evaluate_bone_metastasis_cohorts.py
```

### 5. Generating Publication Vector Figures (`Figs. 1-8` & `Supplementary Figs. S1-S5`)

Render all composite vector figures (`PDF`, `SVG`, and high-resolution `PNG`) into `$BONE_OUTPUT_ROOT/figures/output/`:

```bash
python figures/plot_fig1_and_fig2.py
python figures/plot_fig3_fig8_and_figS5.py
python figures/plot_fig4_spatial_niche.py
python figures/plot_fig5_to_fig7.py
python figures/plot_supp_figS1_to_figS4.py
```

---

## Reproducibility Notes

- **Deterministic Seeds:** All caliper-matched null draws, within-state balanced subsampling draws, binomial UMI dropout matrices, and PyTorch encoder runs use fixed deterministic random seeds (`cudnn.deterministic = True`).
- **Patient-as-Unit Inference:** Primary hypothesis tests treat individual patients (or independent spatial sections) as the statistical unit of replication via exact two-sided Wilcoxon signed-rank, Mann-Whitney U, or paired Wilcoxon tests; pooled cell-level p-values are never used for primary claims.

## License

This project is released under the [MIT License](https://github.com/zhengyx-max/bone/blob/HEAD/LICENSE).
