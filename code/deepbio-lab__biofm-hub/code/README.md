<div align="center">

# 🧬 BioFM Hub

### A curated, evidence-graded resource hub for **Biological Foundation Models**

[![Awesome](https://awesome.re/badge.svg)](https://awesome.re)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![PRs Welcome](https://img.shields.io/badge/PRs-welcome-brightgreen.svg)](#-contributing)
[![Evidence graded](https://img.shields.io/badge/evidence-graded-2ea44f)](#-how-to-read-this-list)
[![Updated](https://img.shields.io/badge/updated-Dec%202026-informational)](#)
[![Stars](https://img.shields.io/github/stars/deepbio-lab/biofm-hub?style=social)](https://github.com/deepbio-lab/biofm-hub)

</div>

---

> **Why this list?** Most awesome-lists tell you *what exists*. BioFM Hub also tells you **how much weight a claim can bear**. Each entry carries an evidence label based on its publication status and independent evaluations, and every citation links straight to the paper.
>
> 🚧 **Status:** the hub is being built section by section. **Single-cell**, **genome & variants**, **imaging** and **organismal** are live; more domains will follow.

---

## 📖 How to read this list

| Badge | Meaning |
|:--|:--|
| ![Demonstrated][demo] | Peer-reviewed evidence, official docs, or reproducible blind benchmarks |
| ![Bounded][bounded] | Demonstrated only in narrow settings, or actively contested |
| ![Baseline][base] | Simple or earlier method you should beat before claiming progress |
| ![Infrastructure][infra] | Software, platform, or data standard |
| ![Dataset][data] | Atlas, corpus, or data-generation protocol |
| [![Code][gh]](#) [![HF][hf]](#) [![Web][web]](#) | Code repo · Hugging Face weights · Website or portal |
| ![Journal](https://img.shields.io/badge/Author%20et%20al.-Journal%20Year-1f6feb?style=flat-square&logo=doi&logoColor=white) ![Conference](https://img.shields.io/badge/Author%20et%20al.-Conference%20Year-8250df?style=flat-square&logo=doi&logoColor=white) ![Preprint](https://img.shields.io/badge/Author%20et%20al.-Preprint%20Year-e36209?style=flat-square&logo=doi&logoColor=white) | Citation: click to open the paper (journal · conference · preprint) |

**Evidence credibility, strongest to weakest:** blinded benchmark → prospective validation → biology-aware split → random hold-out → self-reported numbers.

---

## 🗂️ Contents

- **🔬 Single-Cell**
  - [Single-Cell Foundation Models](#single-cell-foundation-models)
  - [Spatial Omics Foundation Models](#spatial-omics-foundation-models)
  - [Perturbation Prediction & Virtual Cells](#perturbation-prediction--virtual-cells)
  - [Atlases & Data Infrastructure](#atlases--data-infrastructure)
  - [Single-Cell Agents](#single-cell-agents)
  - [Benchmarks](#benchmarks)
  - [⚠️ Critical Evaluations](#️-critical-evaluations)
- **🧬 Genome & Variants**
  - [Genome, DNA & RNA Foundation Models](#genome-dna--rna-foundation-models)
  - [Regulatory Sequence-to-Function Models](#regulatory-sequence-to-function-models)
  - [Variant Effect Prediction](#variant-effect-prediction)
- **🔭 Imaging**
  - [Computational Pathology](#computational-pathology)
  - [Microscopy: Segmentation & Restoration](#microscopy-segmentation--restoration)
  - [Cryo-EM & Cryo-ET](#cryo-em--cryo-et)
  - [Cell Painting & Image-Based Phenotyping](#cell-painting--image-based-phenotyping)
- **🌍 Organismal & Environmental**
  - [Neuroscience & Brain Foundation Models](#neuroscience--brain-foundation-models)
  - [Aging & Longevity](#aging--longevity)
  - [Plant & Agricultural AI](#plant--agricultural-ai)
  - [Ecology & Biodiversity](#ecology--biodiversity)
  - [Virtual Organisms & Multiscale Models](#virtual-organisms--multiscale-models)
  - [Microbiome & Multi-Omics](#microbiome--multi-omics)
- [🚦 Where the Field Stands](#-where-the-field-stands)
- [✅ Before You Trust a BioFM Result](#-before-you-trust-a-biofm-result)
- [🗺️ Roadmap](#️-roadmap)
- [🤝 Contributing](#-contributing) · [📜 License](#-license)

---

# 🔬 Single-Cell

### Single-Cell Foundation Models

| Model | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **scGPT** | Generative pretrained transformer for single-cell multi-omics | ![][demo] representation · ![][bounded] perturbation | [![Cui et al. · Nat Methods 2024](https://img.shields.io/badge/Cui%20et%20al.-Nat%20Methods%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-024-02201-0) | [![][gh]](https://github.com/bowang-lab/scGPT) |
| **Geneformer** | Rank-value-encoded transformer pretrained on ~30M transcriptomes | ![][demo] | [![Theodoris et al. · Nature 2023](https://img.shields.io/badge/Theodoris%20et%20al.-Nature%202023-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-023-06139-9) | [![][hf]](https://huggingface.co/ctheodoris/Geneformer) |
| **scFoundation** | Larger-scale single-cell FM recipe (read-depth-aware pretraining) | ![][demo] | [![Hao et al. · Nat Methods 2024](https://img.shields.io/badge/Hao%20et%20al.-Nat%20Methods%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-024-02305-7) | [![][gh]](https://github.com/biomap-research/scFoundation) |
| **scBERT** | Early BERT-style single-cell model for cell-type annotation | ![][demo] ![][base] | [![Yang et al. · Nat Mach Intell 2022](https://img.shields.io/badge/Yang%20et%20al.-Nat%20Mach%20Intell%202022-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s42256-022-00534-z) | [![][gh]](https://github.com/TencentAILabHealthcare/scBERT) |
| **SCimilarity** | Cell-atlas-scale similarity search across studies | ![][demo] | [![Heimberg et al. · Nature 2025](https://img.shields.io/badge/Heimberg%20et%20al.-Nature%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-024-08411-y) | [![][gh]](https://github.com/Genentech/scimilarity) |

### Spatial Omics Foundation Models

| Model | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **Nicheformer** | Spatially aware single-cell and spatial-omics foundation model | ![][demo] | [![Tejada-Lapuerta et al. · Nat Methods 2025](https://img.shields.io/badge/Tejada--Lapuerta%20et%20al.-Nat%20Methods%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-025-02814-z) | [![][gh]](https://github.com/theislab/nicheformer) |
| **Novae** | Graph-based spatial transcriptomics foundation model | ![][demo] | [![Blampey et al. · Nat Methods 2025](https://img.shields.io/badge/Blampey%20et%20al.-Nat%20Methods%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-025-02899-6) | [![][gh]](https://github.com/MICS-Lab/novae) |
| **SpatialData** | Unified data framework for spatial omics (scverse) | ![][infra] | [![Marconato et al. · Nat Methods 2025](https://img.shields.io/badge/Marconato%20et%20al.-Nat%20Methods%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-024-02212-x) | [![][gh]](https://github.com/scverse/spatialdata) |

### Perturbation Prediction & Virtual Cells

> ⚠️ **Contested area.** Linear baselines match or beat deep models on perturbation prediction (Ahlmann-Eltze et al., 2025). A 2026 counter-argument questions how the metrics are calibrated (Miller et al., 2026). Always report a linear baseline.

| Model | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **GEARS** | Graph-enhanced prediction of transcriptional responses to genetic perturbations | ![][bounded] *(bounded settings)* | [![Roohani et al. · Nat Biotech 2024](https://img.shields.io/badge/Roohani%20et%20al.-Nat%20Biotech%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41587-023-01905-6) | [![][gh]](https://github.com/snap-stanford/GEARS) |
| **scGen** | VAE-based transfer of perturbation responses | ![][demo] | [![Lotfollahi et al. · Nat Methods 2019](https://img.shields.io/badge/Lotfollahi%20et%20al.-Nat%20Methods%202019-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-019-0494-8) | [![][gh]](https://github.com/theislab/scgen) |
| **CPA** | Compositional perturbation autoencoder (drugs, doses, combinations) | ![][demo] | [![Lotfollahi et al. · Mol Syst Biol 2023](https://img.shields.io/badge/Lotfollahi%20et%20al.-Mol%20Syst%20Biol%202023-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.15252/msb.202211517) | [![][gh]](https://github.com/theislab/cpa) |
| **CellOT** (neural optimal transport) | Counterfactual single-cell perturbation responses | ![][demo] | [![Bunne et al. · Nat Methods 2023](https://img.shields.io/badge/Bunne%20et%20al.-Nat%20Methods%202023-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-023-01969-x) | [![][gh]](https://github.com/bunnech/cellot) |
| **Perturb-CITE-seq** | Joint RNA + protein readout for pooled CRISPR screens | ![][data] | [![Frangieh et al. · Nat Genet 2021](https://img.shields.io/badge/Frangieh%20et%20al.-Nat%20Genet%202021-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41588-021-00779-1) | — |
| **CZI Virtual Cells Platform** | Infrastructure for cell foundation models | ![][infra] | CZI, 2026 | [![][web]](https://virtualcellmodels.cziscience.com) |

### Atlases & Data Infrastructure

| Resource | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **CZ CELLxGENE Census** | Curated corpus of >93M unique cells (2025 report) with programmatic access | ![][infra] | [![CZI Cell Science Program et al. · NAR 2025](https://img.shields.io/badge/CZI%20Cell%20Science%20Program%20et%20al.-NAR%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1093/nar/gkae1142) | [![][web]](https://chanzuckerberg.github.io/cellxgene-census/) |
| **Tabula Sapiens** | Multi-organ reference human cell atlas | ![][data] | [![Tabula Sapiens Consortium · Science 2022](https://img.shields.io/badge/Tabula%20Sapiens%20Consortium-Science%202022-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1126/science.abl4896) | — |
| **Human Cell Atlas** | Reference cell atlas of the human body | ![][data] | [![Regev et al. · eLife 2017](https://img.shields.io/badge/Regev%20et%20al.-eLife%202017-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.7554/eLife.27041) | [![][web]](https://www.humancellatlas.org) |
| **Scanpy** | Standard non-FM single-cell analysis toolkit | ![][infra] ![][base] | [![Wolf et al. · Genome Biol 2018](https://img.shields.io/badge/Wolf%20et%20al.-Genome%20Biol%202018-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1186/s13059-017-1382-0) | [![][gh]](https://github.com/scverse/scanpy) |
| **Seurat** | Standard non-FM single-cell analysis toolkit (R) | ![][infra] ![][base] | [![Hao et al. · Nat Biotech 2024](https://img.shields.io/badge/Hao%20et%20al.-Nat%20Biotech%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41587-023-01767-y) | [![][gh]](https://github.com/satijalab/seurat) |

### Single-Cell Agents

| System | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **CellVoyager** | Autonomous agent for single-cell data analysis | ![][demo] | [![Alber et al. · Nat Methods 2026](https://img.shields.io/badge/Alber%20et%20al.-Nat%20Methods%202026-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-026-03029-6) | — |
| **Paper2Agent** | Turns a paper and its codebase into an MCP server for a chat agent (demonstrated on Scanpy, AlphaGenome, TISSUE) | ![][infra] | [![Miao et al. · Nature 2026](https://img.shields.io/badge/Miao%20et%20al.-Nature%202026-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-026-11044-y) | [![][gh]](https://github.com/jmiao24/Paper2Agent) |

### Benchmarks

| Benchmark | Scope | Reference | Links |
|:--|:--|:--|:--|
| **scIB** | Single-cell data integration benchmark | [![Luecken et al. · Nat Methods 2022](https://img.shields.io/badge/Luecken%20et%20al.-Nat%20Methods%202022-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-021-01336-8) | [![][gh]](https://github.com/theislab/scib) |
| **OpenProblems** | Community multi-task single-cell benchmark | [![Luecken et al. · Nat Biotech 2025](https://img.shields.io/badge/Luecken%20et%20al.-Nat%20Biotech%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41587-025-02694-w) | [![][web]](https://openproblems.bio) |
| **Virtual Cell Challenge** | Perturbation-response benchmark for virtual-cell models | [![Roohani et al. · Cell 2025](https://img.shields.io/badge/Roohani%20et%20al.-Cell%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.cell.2025.06.008) | [![][web]](https://virtualcellchallenge.org) |
| **DOME** | Reporting checklist for supervised ML in biology | [![Walsh et al. · Nat Methods 2021](https://img.shields.io/badge/Walsh%20et%20al.-Nat%20Methods%202021-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-021-01205-4) | [![][web]](https://dome-ml.org) |

### ⚠️ Critical Evaluations

Read these before trusting headline numbers.

| Study | Finding | Reference |
|:--|:--|:--|
| **Ahlmann-Eltze et al.** | Linear baselines compete with deep methods on single-cell perturbation prediction | [![Ahlmann-Eltze et al. · Nat Methods 2025](https://img.shields.io/badge/Ahlmann--Eltze%20et%20al.-Nat%20Methods%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-025-02772-6) |
| **Boiarsky et al.** | Independent re-evaluation of single-cell FMs finds smaller gains than reported | [![Boiarsky et al. · bioRxiv 2023](https://img.shields.io/badge/Boiarsky%20et%20al.-bioRxiv%202023-e36209?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1101/2023.10.19.563100) |
| **Miller et al.** | Counter-argument: metric calibration affects perturbation-benchmark conclusions | [![Miller et al. · Nat Biotech 2026](https://img.shields.io/badge/Miller%20et%20al.-Nat%20Biotech%202026-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41587-026-03307-w) |

---

# 🧬 Genome & Variants

### Genome, DNA & RNA Foundation Models

| Model | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **Evo** | 7B-parameter genome foundation model (prokaryotic and phage genomes) | ![][demo] | [![Nguyen et al. · Science 2024](https://img.shields.io/badge/Nguyen%20et%20al.-Science%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1126/science.ado9336) | [![][gh]](https://github.com/evo-design/evo) |
| **Evo 2** | 40B-parameter genome model trained across all domains of life | ![][demo] | [![Brixi et al. · Nature 2026](https://img.shields.io/badge/Brixi%20et%20al.-Nature%202026-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-026-10176-5) | [![][gh]](https://github.com/ArcInstitute/evo2) |
| **Nucleotide Transformer** | Multi-species genome foundation model | ![][demo] | [![Dalla-Torre et al. · Nat Methods 2025](https://img.shields.io/badge/Dalla--Torre%20et%20al.-Nat%20Methods%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-024-02523-z) | [![][gh]](https://github.com/instadeepai/nucleotide-transformer) |
| **GPN-MSA** | DNA language model over multispecies alignments, used for variant effects | ![][demo] | [![Benegas et al. · Nat Biotech 2025](https://img.shields.io/badge/Benegas%20et%20al.-Nat%20Biotech%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41587-024-02511-w) | [![][gh]](https://github.com/songlab-cal/gpn) |
| **Orthrus** | Foundation model for mature RNA transcripts | ![][demo] | [![Fradkin et al. · Nat Methods 2026](https://img.shields.io/badge/Fradkin%20et%20al.-Nat%20Methods%202026-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-026-03064-3) | [![][gh]](https://github.com/bowang-lab/Orthrus) |
| **LucaOne** | Unified language model over nucleic acids and proteins | ![][demo] | [![He et al. · Nat Mach Intell 2025](https://img.shields.io/badge/He%20et%20al.-Nat%20Mach%20Intell%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s42256-025-01044-4) | [![][gh]](https://github.com/LucaOne/LucaOne) |
| **ChatNT** | Conversational agent for DNA, RNA and protein tasks | ![][demo] | de Almeida et al., 2025 | [![][gh]](https://github.com/instadeepai/nucleotide-transformer) |

### Regulatory Sequence-to-Function Models

| Model | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **AlphaGenome** | Predicts regulatory tracks and variant effects from megabase-scale DNA context | ![][demo] | [![Avsec et al. · Nature 2026](https://img.shields.io/badge/Avsec%20et%20al.-Nature%202026-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-025-10014-0) | [![][gh]](https://github.com/google-deepmind/alphagenome) |
| **GET** | Transcription foundation model across human cell types | ![][demo] | [![Fu et al. · Nature 2025](https://img.shields.io/badge/Fu%20et%20al.-Nature%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-024-08391-z) | [![][gh]](https://github.com/GET-Foundation/get_model) |
| **Enformer** | Long-range prediction of gene expression and chromatin from sequence | ![][demo] | [![Avsec et al. · Nat Methods 2021](https://img.shields.io/badge/Avsec%20et%20al.-Nat%20Methods%202021-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-021-01252-x) | [![][gh]](https://github.com/google-deepmind/deepmind-research/tree/master/enformer) |
| **DeepSEA** | Single-nucleotide effects on chromatin features | ![][demo] ![][base] | [![Zhou & Troyanskaya · Nat Methods 2015](https://img.shields.io/badge/Zhou%20%26%20Troyanskaya-Nat%20Methods%202015-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/nmeth.3547) | — |

### Variant Effect Prediction

> ⚖️ **Clinical use:** variant predictors supply *supporting computational evidence* (PP3/BP4) within the ACMG/AMP framework. They do **not** classify variants on their own.

| Model | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **AlphaMissense** | Proteome-wide missense pathogenicity scores | ![][demo] *(research tool)* | [![Cheng et al. · Science 2023](https://img.shields.io/badge/Cheng%20et%20al.-Science%202023-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1126/science.adg7492) | [![][gh]](https://github.com/google-deepmind/alphamissense) |
| **EVE** | Unsupervised evolutionary model of missense pathogenicity | ![][demo] | [![Frazer et al. · Nature 2021](https://img.shields.io/badge/Frazer%20et%20al.-Nature%202021-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-021-04043-8) | [![][gh]](https://github.com/OATML-Markslab/EVE) |
| **ESM-1v** | Zero-shot variant effects from a protein language model | ![][demo] | [![Meier et al. · bioRxiv 2021](https://img.shields.io/badge/Meier%20et%20al.-bioRxiv%202021-e36209?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1101/2021.07.09.450648) | [![][gh]](https://github.com/facebookresearch/esm) |
| **PrimateAI** | Missense pathogenicity trained on primate population variation | ![][demo] | [![Sundaram et al. · Nat Genet 2018](https://img.shields.io/badge/Sundaram%20et%20al.-Nat%20Genet%202018-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41588-018-0167-z) | [![][gh]](https://github.com/Illumina/PrimateAI) |
| **SpliceAI** | Predicts splice-altering variants from pre-mRNA sequence | ![][demo] | [![Jaganathan et al. · Cell 2019](https://img.shields.io/badge/Jaganathan%20et%20al.-Cell%202019-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.cell.2018.12.015) | [![][gh]](https://github.com/Illumina/SpliceAI) |
| **REVEL** | Ensemble missense score | ![][demo] ![][base] | [![Ioannidis et al. · AJHG 2016](https://img.shields.io/badge/Ioannidis%20et%20al.-AJHG%202016-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.ajhg.2016.08.016) | [![][web]](https://sites.google.com/site/revelgenomics/) |
| **CADD** | Genome-wide deleteriousness score across variant types | ![][demo] ![][base] | [![Kircher et al. · Nat Genet 2014](https://img.shields.io/badge/Kircher%20et%20al.-Nat%20Genet%202014-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/ng.2892) | [![][web]](https://cadd.bihealth.org) |
| **Disease-specific VEP** | Variant-effect models for cardiac and regulatory contexts | ![][demo] | [![Zhan et al. · Nat Mach Intell 2025](https://img.shields.io/badge/Zhan%20et%20al.-Nat%20Mach%20Intell%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s42256-025-01016-8) | — |

---

# 🔭 Imaging

### Computational Pathology

| Model | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **UNI** | Self-supervised representation learning for computational pathology | ![][demo] | [![Chen et al. · Nat Med 2024](https://img.shields.io/badge/Chen%20et%20al.-Nat%20Med%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41591-024-02857-3) | [![][gh]](https://github.com/mahmoodlab/UNI) |
| **CONCH** | Pathology vision-language representation model | ![][demo] | [![Lu et al. · Nat Med 2024](https://img.shields.io/badge/Lu%20et%20al.-Nat%20Med%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41591-024-02856-4) | [![][gh]](https://github.com/mahmoodlab/CONCH) |
| **Virchow** | Whole-slide pathology representations, including work on rare cancers | ![][demo] | [![Vorontsov et al. · Nat Med 2024](https://img.shields.io/badge/Vorontsov%20et%20al.-Nat%20Med%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41591-024-03141-0) | [![][hf]](https://huggingface.co/paige-ai/Virchow) |
| **Prov-GigaPath** | Whole-slide foundation model trained on real-world pathology data | ![][demo] | [![Xu et al. · Nature 2024](https://img.shields.io/badge/Xu%20et%20al.-Nature%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-024-07441-w) | [![][gh]](https://github.com/prov-gigapath/prov-gigapath) |
| **CHIEF** | Foundation model for cancer pathology diagnosis and prognosis | ![][demo] | [![Wang et al. · Nature 2024](https://img.shields.io/badge/Wang%20et%20al.-Nature%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-024-07894-z) | [![][gh]](https://github.com/hms-dbmi/CHIEF) |
| **MUSK** | Vision-language pathology model for precision oncology | ![][demo] | [![Xiang et al. · Nature 2025](https://img.shields.io/badge/Xiang%20et%20al.-Nature%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-024-08378-w) | [![][gh]](https://github.com/lilab-stanford/MUSK) |
| **TITAN** | Multimodal whole-slide model aligned with pathology reports | ![][demo] | [![Ding et al. · arXiv 2024](https://img.shields.io/badge/Ding%20et%20al.-arXiv%202024-b31b1b?style=flat-square&logo=arxiv&logoColor=white)](https://arxiv.org/abs/2411.19666) | [![][gh]](https://github.com/mahmoodlab/TITAN) |
| **HoVer-Net** | Nuclei segmentation and classification in histology | ![][demo] ![][base] | [![Graham et al. · Med Image Anal 2019](https://img.shields.io/badge/Graham%20et%20al.-Med%20Image%20Anal%202019-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.media.2019.101563) | [![][gh]](https://github.com/vqdang/hover_net) |

### Microscopy: Segmentation & Restoration

| Model | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **Cellpose** | Generalist cell segmentation | ![][demo] | [![Stringer et al. · Nat Methods 2021](https://img.shields.io/badge/Stringer%20et%20al.-Nat%20Methods%202021-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-020-01018-x) | [![][gh]](https://github.com/MouseLand/cellpose) |
| **Cellpose3** | Segmentation that also restores degraded images | ![][demo] | [![Stringer et al. · Nat Methods 2025](https://img.shields.io/badge/Stringer%20et%20al.-Nat%20Methods%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-025-02595-5) | [![][gh]](https://github.com/MouseLand/cellpose) |
| **StarDist** | Star-convex detection of cells and nuclei | ![][demo] ![][base] | [![Schmidt et al. · MICCAI 2018](https://img.shields.io/badge/Schmidt%20et%20al.-MICCAI%202018-8250df?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1007/978-3-030-00934-2_30) | [![][gh]](https://github.com/stardist/stardist) |
| **Segment Anything for Microscopy** | Segmentation foundation model adapted to microscopy | ![][demo] | [![Archit et al. · Nat Methods 2025](https://img.shields.io/badge/Archit%20et%20al.-Nat%20Methods%202025-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-024-02580-4) | [![][gh]](https://github.com/computational-cell-analytics/micro-sam) |
| **CARE** | Content-aware restoration of fluorescence microscopy images | ![][demo] | [![Weigert et al. · Nat Methods 2018](https://img.shields.io/badge/Weigert%20et%20al.-Nat%20Methods%202018-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-018-0216-7) | [![][gh]](https://github.com/CSBDeep/CSBDeep) |
| **Noise2Void** | Self-supervised denoising without clean targets | ![][demo] | [![Krull et al. · CVPR 2019](https://img.shields.io/badge/Krull%20et%20al.-CVPR%202019-8250df?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1109/CVPR.2019.00223) | [![][gh]](https://github.com/juglab/n2v) |
| **Deep-STORM** | Deep learning for super-resolution localization microscopy | ![][demo] | [![Nehme et al. · Optica 2018](https://img.shields.io/badge/Nehme%20et%20al.-Optica%202018-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1364/OPTICA.5.000458) | [![][gh]](https://github.com/EliasNehme/Deep-STORM) |
| **ANNA-PALM** | Accelerated super-resolution localization microscopy | ![][demo] | [![Ouyang et al. · Nat Biotech 2018](https://img.shields.io/badge/Ouyang%20et%20al.-Nat%20Biotech%202018-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/nbt.4106) | [![][gh]](https://github.com/imodpasteur/ANNA-PALM) |
| **In-silico labeling** | Predicts fluorescent labels from label-free images | ![][demo] | [![Christiansen et al. · Cell 2018](https://img.shields.io/badge/Christiansen%20et%20al.-Cell%202018-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.cell.2018.03.040) | [![][gh]](https://github.com/google/in-silico-labeling) |

### Cryo-EM & Cryo-ET

| Model | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **cryoSPARC** | Cryo-EM structure-determination workflow | ![][demo] ![][infra] | [![Punjani et al. · Nat Methods 2017](https://img.shields.io/badge/Punjani%20et%20al.-Nat%20Methods%202017-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/nmeth.4169) | [![][web]](https://cryosparc.com) |
| **Topaz** | Particle picking for cryo-EM | ![][demo] | [![Bepler et al. · Nat Methods 2019](https://img.shields.io/badge/Bepler%20et%20al.-Nat%20Methods%202019-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-019-0575-8) | [![][gh]](https://github.com/tbepler/topaz) |
| **crYOLO** | Particle picking for cryo-EM | ![][demo] | [![Wagner et al. · Commun Biol 2019](https://img.shields.io/badge/Wagner%20et%20al.-Commun%20Biol%202019-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s42003-019-0437-z) | [![][web]](https://cryolo.readthedocs.io) |
| **CryoDRGN** | Reconstruction of heterogeneous cryo-EM structures | ![][demo] | [![Zhong et al. · Nat Methods 2021](https://img.shields.io/badge/Zhong%20et%20al.-Nat%20Methods%202021-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-020-01049-4) | [![][gh]](https://github.com/ml-struct-bio/cryodrgn) |
| **DynaMight** | Estimation of continuous motion in cryo-EM | ![][demo] | [![Schwab et al. · Nat Methods 2024](https://img.shields.io/badge/Schwab%20et%20al.-Nat%20Methods%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-024-02377-5) | — |
| **tomoDRGN** | Heterogeneity modeling for cryo-ET subtomograms | ![][demo] | [![Powell et al. · Nat Methods 2024](https://img.shields.io/badge/Powell%20et%20al.-Nat%20Methods%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-024-02210-z) | [![][gh]](https://github.com/bpowell122/tomodrgn) |

### Cell Painting & Image-Based Phenotyping

> ⚠️ Morphological profiles are good at *grouping* perturbations. Inferring mechanism from morphology alone is **beyond current capabilities**.

| Resource | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **Cell Painting** | High-content morphological profiling protocol | ![][data] | [![Bray et al. · Nat Protoc 2016](https://img.shields.io/badge/Bray%20et%20al.-Nat%20Protoc%202016-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/nprot.2016.105) | — |
| **CellProfiler** | Open-source image analysis software | ![][infra] | [![Carpenter et al. · Genome Biol 2006](https://img.shields.io/badge/Carpenter%20et%20al.-Genome%20Biol%202006-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1186/gb-2006-7-10-r100) | [![][web]](https://cellprofiler.org) |
| **JUMP morphology maps** | Matched reference maps of gene and compound perturbations | ![][data] | [![Chandrasekaran et al. · Nat Methods 2024](https://img.shields.io/badge/Chandrasekaran%20et%20al.-Nat%20Methods%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-024-02241-6) | [![][web]](https://jump-cellpainting.broadinstitute.org) |

---

# 🌍 Organismal & Environmental

> ℹ️ Evidence labels in this section are assigned from publication status. Open a PR if you have stronger evidence.

### Neuroscience & Brain Foundation Models

> General-purpose brain foundation models and unconstrained "thought reading" are **not demonstrated**. The open question is whether models transfer across animals, sessions, tasks and recording platforms.

| Model / Resource | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **LFADS** | Infers single-trial neural population dynamics from spiking data | ![][demo] | [![Pandarinath et al. · Nat Methods 2018](https://img.shields.io/badge/Pandarinath%20et%20al.-Nat%20Methods%202018-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41592-018-0109-9) | [![][gh]](https://github.com/arsedler9/lfads-torch) *(PyTorch reimplementation)* |
| **CEBRA** | Contrastive learning of joint latent embeddings from neural and behavioral data | ![][demo] | [![Schneider et al. · Nature 2023](https://img.shields.io/badge/Schneider%20et%20al.-Nature%202023-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s41586-023-06031-6) | [![][web]](https://cebra.ai) |
| **BrainLM** | Self-supervised masked-prediction model pretrained on large fMRI collections | ![][demo] | [![Ortega Caro et al. · bioRxiv 2023](https://img.shields.io/badge/Ortega%20Caro%20et%20al.-bioRxiv%202023-e36209?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1101/2023.09.12.557460) | [![][gh]](https://github.com/vandijklab/BrainLM) |
| **POYO-1** | Scalable multi-session population decoding across recordings | ![][demo] | [![Azabou et al. · NeurIPS 2023](https://img.shields.io/badge/Azabou%20et%20al.-NeurIPS%202023-8250df?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.52202/075280-1948) | [![][web]](https://poyo-brain.github.io) |
| **MICrONS** | Functional connectomics: calcium imaging of mouse visual cortex paired with EM reconstruction | ![][data] | MICrONS Consortium | [![][web]](https://www.microns-explorer.org) |
| **Allen Brain Observatory** | Standardized physiology from mouse visual cortex | ![][data] | de Vries et al., 2020 | [![][web]](https://observatory.brain-map.org/visualcoding) |
| **DANDI** | BRAIN Initiative archive for neurophysiology data | ![][infra] | DANDI Archive | [![][web]](https://dandiarchive.org) |

### Aging & Longevity

> Epigenetic clocks are **not** causal aging mechanisms and are **not** accepted surrogate endpoints. Choosing longevity interventions for individuals is still early.

| Model / Resource | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **Horvath clock** | Multi-tissue DNA-methylation age estimator | ![][demo] ![][base] | [![Horvath · Genome Biol 2013](https://img.shields.io/badge/Horvath-Genome%20Biol%202013-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1186/gb-2013-14-10-r115) | — |
| **Hannum clock** | Blood-based DNA-methylation aging model | ![][demo] ![][base] | [![Hannum et al. · Mol Cell 2013](https://img.shields.io/badge/Hannum%20et%20al.-Mol%20Cell%202013-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.molcel.2012.10.016) | — |
| **PhenoAge** | Methylation clock trained on clinical phenotypic age | ![][demo] | [![Levine et al. · Aging 2018](https://img.shields.io/badge/Levine%20et%20al.-Aging%202018-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.18632/aging.101414) | — |
| **GrimAge** | Methylation clock built on mortality-related surrogates | ![][demo] | [![Lu et al. · Aging 2019](https://img.shields.io/badge/Lu%20et%20al.-Aging%202019-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.18632/aging.101684) | — |
| **DunedinPACE** | Pace of aging from blood methylation, trained on longitudinal change | ![][demo] | [![Belsky et al. · eLife 2022](https://img.shields.io/badge/Belsky%20et%20al.-eLife%202022-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.7554/eLife.73420) | [![][gh]](https://github.com/danbelsky/DunedinPACE) |
| **NIA Interventions Testing Program** | Multi-site testing of lifespan interventions in mice | ![][data] | NIA ITP | [![][web]](https://www.nia.nih.gov/research/dab/interventions-testing-program-itp) |
| **SenNet** | Cellular senescence network and atlas | ![][data] | NIH SenNet | [![][web]](https://sennetconsortium.org) |
| **CellAge** | Database of genes associated with cell senescence | ![][data] | HAGR | [![][web]](https://genomics.senescence.info/cells/) |

### Plant & Agricultural AI

> Plant foundation models are useful for molecular annotation. Predicting yield or stress tolerance reliably from sequence alone is **not established**.

| Model / Resource | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **AgroNT** | Plant genomic FM trained on 48 edible plant species, with a Plants Genomic Benchmark | ![][demo] | [![Mendoza-Revilla et al. · Commun Biol 2024](https://img.shields.io/badge/Mendoza--Revilla%20et%20al.-Commun%20Biol%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s42003-024-06465-2) | [![][hf]](https://huggingface.co/InstaDeepAI/agro-nucleotide-transformer-1b) |
| **PlantRNA-FM** | Plant RNA FM using sequence and structure from 1,124 species | ![][demo] | [![Yu et al. · Nat Mach Intell 2024](https://img.shields.io/badge/Yu%20et%20al.-Nat%20Mach%20Intell%202024-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1038/s42256-024-00946-z) | [![][hf]](https://huggingface.co/yangheng/PlantRNA-FM) |
| **CropHarvest** | Global crop-type classification dataset for satellite crop mapping | ![][data] | Tseng et al., 2021 | [![][gh]](https://github.com/nasaharvest/cropharvest) |
| **Global Wheat Head Detection** | Benchmark dataset for detecting wheat heads in images | ![][data] | [![David et al. · Plant Phenomics 2020](https://img.shields.io/badge/David%20et%20al.-Plant%20Phenomics%202020-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.34133/2020/3521852) | [![][web]](https://www.global-wheat.com) |
| **PlantCV** | Image-based plant phenotyping pipelines | ![][infra] | PlantCV | [![][web]](https://plantcv.org) |
| **BrAPI** | Breeding API standard for plant breeding data | ![][infra] | BrAPI | [![][web]](https://brapi.org) |
| **Ensembl Plants** | Reference plant genomes and annotation | ![][data] | EMBL-EBI | [![][web]](https://plants.ensembl.org) |

### Ecology & Biodiversity

> Acoustic species identification works for **selected taxa** and soundscapes. Spatial and temporal transfer of ecological models is still limited.

| Model / Resource | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **BirdNET** | Deep-learning avian acoustic monitoring | ![][demo] | [![Kahl et al. · Ecol Inform 2021](https://img.shields.io/badge/Kahl%20et%20al.-Ecol%20Inform%202021-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.ecoinf.2021.101236) | [![][gh]](https://github.com/kahst/BirdNET-Analyzer) |
| **MaxEnt** | Species distribution modeling from presence-only data | ![][demo] ![][base] | [![Phillips et al. · Ecol Model 2006](https://img.shields.io/badge/Phillips%20et%20al.-Ecol%20Model%202006-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.ecolmodel.2005.03.026) | [![][web]](https://biodiversityinformatics.amnh.org/open_source/maxent/) |
| **GBIF** | Global biodiversity occurrence data | ![][data] | GBIF | [![][web]](https://www.gbif.org) |
| **OBIS** | Ocean biodiversity occurrence data | ![][data] | OBIS | [![][web]](https://obis.org) |
| **NEON** | US continental-scale ecological observatory data | ![][data] | NSF NEON | [![][web]](https://www.neonscience.org) |
| **iNaturalist** | Community-sourced species observations | ![][data] | iNaturalist | [![][web]](https://www.inaturalist.org) |
| **eBird** | Community bird observation data | ![][data] | Cornell Lab of Ornithology | [![][web]](https://ebird.org) |

### Virtual Organisms & Multiscale Models

> Organism resources are useful, but **general organism simulation is beyond current evidence**. Whole-cell models work for minimal organisms under defined conditions.

| Model / Resource | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **Whole-cell model of *M. genitalium*** | First whole-cell computational model | ![][demo] | [![Karr et al. · Cell 2012](https://img.shields.io/badge/Karr%20et%20al.-Cell%202012-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.cell.2012.05.044) | — |
| **JCVI-syn3A 4D whole-cell model** | Simulates a full growth-and-division cycle of a minimal bacterium | ![][demo] | [![Thornburg et al. · Cell 2026](https://img.shields.io/badge/Thornburg%20et%20al.-Cell%202026-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1016/j.cell.2026.02.009) | — |
| **PhysiCell** | Agent-based multicellular systems biology platform | ![][infra] | [![Ghaffarizadeh et al. · PLOS Comp Biol 2018](https://img.shields.io/badge/Ghaffarizadeh%20et%20al.-PLOS%20Comp%20Biol%202018-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1371/journal.pcbi.1005991) | [![][web]](https://physicell.org) |
| **OpenWorm** | Open project working toward whole-organism simulation of *C. elegans* | ![][infra] | OpenWorm | [![][web]](https://openworm.org) |
| **WormBase** | Curated *C. elegans* genetics, anatomy and literature | ![][data] | WormBase | [![][web]](https://wormbase.org) |
| **ZFIN** | Zebrafish model-organism database | ![][data] | ZFIN | [![][web]](https://zfin.org) |
| **MGI** | Mouse genome informatics | ![][data] | MGI | [![][web]](https://www.informatics.jax.org) |
| **IMPC** | International mouse phenotyping data | ![][data] | IMPC | [![][web]](https://www.mousephenotype.org) |
| **TAIR** | Arabidopsis reference genetics | ![][data] | TAIR | [![][web]](https://www.arabidopsis.org) |

### Microbiome & Multi-Omics

> Multi-omics integration helps with representation and feature discovery. Correlated factors still need biological interpretation, and clinical utility is **unproven**.

| Model / Resource | What it does | Evidence | Reference | Links |
|:--|:--|:--|:--|:--|
| **MOFA+** | Factor analysis for multi-modal single-cell integration | ![][demo] | [![Argelaguet et al. · Genome Biol 2020](https://img.shields.io/badge/Argelaguet%20et%20al.-Genome%20Biol%202020-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1186/s13059-020-02015-1) | [![][gh]](https://github.com/bioFAM/MOFA2) |
| **mixOmics** | Feature selection and integration across omics | ![][demo] ![][base] | [![Rohart et al. · PLOS Comp Biol 2017](https://img.shields.io/badge/Rohart%20et%20al.-PLOS%20Comp%20Biol%202017-1f6feb?style=flat-square&logo=doi&logoColor=white)](https://doi.org/10.1371/journal.pcbi.1005752) | [![][web]](https://mixomics.org) |
| **DeepDETAILS** | Reconstructs cell-type-specific signals from bulk assays using scATAC references | ![][demo] | Yao et al. | — |

---

## 🚦 Where the Field Stands

| Capability | Status (2026) |
|:--|:--|
| Cell representation, atlas search, data integration | 🟢 **Demonstrated** |
| Cell-type annotation transfer | 🟢 **Demonstrated** (check against simple classifiers) |
| Perturbation response prediction | 🟠 **Contested**: deep models often fail to beat linear baselines |
| Spatial niche modeling | 🟢 Demonstrated, early |
| Genome foundation models (Evo, Evo 2, AlphaGenome, GET, Orthrus) | 🟡 **Early and active** |
| Variant effect prediction | 🟢 Demonstrated as **supporting evidence**, not as a classification |
| Pathology slide representation and microscopy segmentation | 🟢 **Demonstrated** (check robustness across sites and scanners) |
| General brain FMs and thought decoding | 🔴 **Not demonstrated** |
| Epigenetic clocks as surrogate endpoints | 🔴 **Not accepted** |
| Yield or stress prediction from plant sequence alone | 🟡 **Not established** |
| Acoustic species ID for selected taxa | 🟢 **Demonstrated** |
| General whole-organism simulation | 🔴 **Beyond current capabilities** |
| Mechanism inference from expression or morphology alone | 🔴 **Beyond current capabilities** |

---

## ✅ Before You Trust a BioFM Result

- [ ] **Strong simple baseline:** PCA + linear/logistic regression, mean-shift for perturbations, or conservation scores and CADD/REVEL for variants, matched to the endpoint.
- [ ] **Biology-aware split:** hold out donors, studies, tissues or perturbations, not random cells. For sequence models, hold out chromosomes or gene families and check for homology leakage.
- [ ] **Imaging shift:** test pathology and microscopy models on held-out sites, scanners, stains and instruments.
- [ ] **Ancestry coverage:** check variant-predictor calibration across populations that are underrepresented in the training data.
- [ ] **Full denominators:** report every dataset and task you ran, not only the wins.
- [ ] **Pinned versions:** model checkpoint, preprocessing, seeds and environment.
- [ ] **Independent replication:** has anyone outside the authors' group reproduced the gain?
- [ ] **Bench follow-up:** treat predictions as hypotheses until they are validated experimentally.

---

## 🗺️ Roadmap

- [x] Single-cell, spatial and perturbation models
- [x] Genome, DNA and RNA foundation models · variant effect prediction
- [x] Computational pathology, microscopy, cryo-EM and Cell Painting
- [x] Neuroscience, aging, plant, ecology, virtual organisms, microbiome
- [ ] Knowledge graphs and literature AI
- [ ] Cross-domain benchmarks and data infrastructure

---

## 🤝 Contributing

Contributions are welcome. Each new entry needs:

1. **Name + one-line description** of what it does
2. **Evidence label**, using the legend above, with a link to the supporting paper or benchmark
3. **Reference** (first author, year) and a **code, weights or portal link**

Open a pull request and add the entry to the matching section. If there is no independent evaluation yet, say so.

## 📜 License

[MIT](https://github.com/deepbio-lab/biofm-hub/blob/HEAD/LICENSE) © 2026 DeepBio. Please cite the original papers when you use these models.

<!-- badge definitions -->
[demo]: https://img.shields.io/badge/Demonstrated-2ea44f?style=flat-square
[bounded]: https://img.shields.io/badge/Bounded%20%2F%20Contested-fb8500?style=flat-square
[base]: https://img.shields.io/badge/Baseline-8b949e?style=flat-square
[infra]: https://img.shields.io/badge/Infrastructure-1f6feb?style=flat-square
[data]: https://img.shields.io/badge/Dataset-6f42c1?style=flat-square
[gh]: https://img.shields.io/badge/-Code-181717?style=flat-square&logo=github
[hf]: https://img.shields.io/badge/-Weights-FFD21E?style=flat-square&logo=huggingface&logoColor=black
[web]: https://img.shields.io/badge/-Website-0b7285?style=flat-square&logo=googlechrome&logoColor=white
