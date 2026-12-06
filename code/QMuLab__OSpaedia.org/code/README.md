# OSpaedia

**A Comprehensive Molecular Database & Analysis Platform for Osteosarcoma**

Website: [https://ospaedia.org](https://ospaedia.org)

## Overview

OSpaedia is an open-science molecular database and analysis platform designed to advance osteosarcoma research. It integrates single-cell and spatial omics data from more than 1,000,000 cells/spots and bulk omics data from more than 700 patients.

OSpaedia provides interactive visualization and computational tools for exploring tumor heterogeneity, malignant transcriptional programs, and the tumor microenvironment in osteosarcoma.

This repository contains the source code for the OSpaedia web portal and its associated interactive Shiny applications.

## Functional Modules

| Module | Description |
| --- | --- |
| OSpaedia-Single Cell | An integrated single-cell atlas of osteosarcoma for exploring gene expression across cell types and malignant states. |
| OSpaedia-Spatial | Spatial transcriptomics visualization of tumor, stromal, and immune cell organization. |
| OSpaedia-Bulk | A curated bulk transcriptomic resource with interactive visualization. |
| [OSpaedia-OSclassifier](https://github.com/QMuLab/OSclassifier) | A bulk RNA-seq-based molecular subtype classifier for osteosarcoma. |
| [OSpaedia-Deconvolution](https://github.com/QMuLab/OS-Deconvolution) | A computational framework for inferring cell-type composition from bulk RNA-seq data. |
| [OSpaedia-Foundation Model](https://github.com/QMulab/Opedia) | A fine-tuned single-cell foundation model for automated annotation and batch correction. |

## Repository Structure

```text
OSpaedia.org/
├── website/
│   ├── index.html
│   ├── logo.yellow.png
│   ├── introduction.png
│   ├── module1.png
│   ├── module2.png
│   ├── module3.png
│   ├── module4.png
│   ├── module5.png
│   └── module6.png
├── shiny/
│   ├── bulk/
│   │   └── app.R
│   └── spatial/
│       └── app.R
└── README.md
```

- `website/`: Source code and image assets for the OSpaedia web portal.
- `shiny/bulk/`: Shiny application for bulk transcriptomic data exploration.
- `shiny/spatial/`: Shiny application for spatial transcriptomic data exploration.

The single-cell module is powered by [cellxgene](https://github.com/chanzuckerberg/cellxgene). Other computational tools are maintained in their respective GitHub repositories.

## Implementation

OSpaedia is developed using the following technologies:

- HTML, CSS, and JavaScript for the web interface.
- R and Shiny for interactive bulk and spatial transcriptomic visualization.
- Python and cellxgene for interactive single-cell data exploration.
- Nginx for web server configuration and reverse proxy.

## Usage

### Web Portal

The OSpaedia platform is accessible at:

[https://ospaedia.org](https://ospaedia.org)

To preview the landing page locally, open `website/index.html` in a web browser.

### Bulk Transcriptomics

The bulk transcriptomics application can be launched using R:

```r
shiny::runApp("shiny/bulk")
```

### Spatial Transcriptomics

The spatial transcriptomics application can be launched using R:

```r
shiny::runApp("shiny/spatial")
```

The Shiny applications require the corresponding R packages and processed datasets. Data paths should be configured according to the local environment before launching the applications.

## Data Availability

Large-scale transcriptomic datasets are not included in this source-code repository.

### Single-Cell RNA-seq Datasets

| Cohort | Number of Samples | Accession Number |
| --- | ---: | --- |
| PKUPH | 34 | PRJCA039890 |
| Nature Communications 2020 | 10 | GSE152048 |
| Frontiers in Oncology 2021 | 6 | GSE162454 |
| Journal of Hematology & Oncology 2024 | 10 | [Code Ocean](https://codeocean.com/capsule/7400482/tree) |
| Cancers 2025 | 6 | GSE299023 |
| BMC Biology 2023 | 11 | GSE179681 |
| Cancer Research Communications 2026 | 6 | GSE262743 |
| Communications Biology 2024 | 6 | GSE252470 |

### Spatial Transcriptomic Datasets

Publicly available spatial transcriptomic datasets can be accessed through:

- [Code Ocean](https://codeocean.com/capsule/7400482/tree)
- [Zenodo](https://doi.org/10.5281/zenodo.14594702)

Additional data access information will be provided through the OSpaedia website.

## Associated Manuscript

Chen R, Liang H, Ren T, Wang J, Li Y, et al.

**Conserved malignant transcriptional programs and spatial organization in osteosarcoma.**

2026. Submitted.

## Contact

For questions, comments, or suggestions, please contact:

**Dr. Quanhua Mu**

The Hong Kong Polytechnic University

Email: quanhua.mu@polyu.edu.hk

## Acknowledgements

We gratefully acknowledge financial support from government funding agencies. We thank the patients and their families for their invaluable contributions.

We also acknowledge the researchers who generated and publicly shared the datasets incorporated into OSpaedia.
