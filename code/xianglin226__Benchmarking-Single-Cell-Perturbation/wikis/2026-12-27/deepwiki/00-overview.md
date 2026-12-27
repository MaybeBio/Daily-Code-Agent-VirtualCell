# Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



## Purpose and Scope

This document provides a comprehensive overview of the Benchmarking-Single-Cell-Perturbation repository, a research infrastructure that serves as both a comprehensive catalog of single-cell perturbation models and datasets, and an interactive analysis platform for exploring perturbation effects. The repository consolidates 40+ perturbation prediction models, 12+ public datasets, and 23 foundation models into a unified resource with practical analysis tools.

For detailed information about the interactive analysis tools, see [FastPert Interactive Platform](#2). For comprehensive data resources, see [Data Resources](#3). For foundation model catalogs, see [Single-Cell Foundation Models](#4).

## Repository Components

The repository consists of four primary components that work together to provide a complete single-cell perturbation research infrastructure:

| Component | Purpose | Key Files |
|-----------|---------|-----------|
| **Model Catalog** | Comprehensive listing of 40+ perturbation models | `README.md` |
| **FastPert Platform** | Interactive web tools for data exploration | `check_degs.py`, `check_pathways.py` |
| **Data Resources** | Pre-computed perturbation results across cell lines | `*_top20degs_*.csv`, `*_top10gsea_*.csv` |
| **Foundation Models** | Catalog of 23 single-cell foundation models | `scFM/README.md` |

Sources: [README.md:1-94]()

## System Architecture

The following diagram illustrates the overall architecture and relationships between major system components:

**Repository System Architecture**
```mermaid
graph TB
    subgraph "Research Catalog Layer"
        README_MAIN["README.md<br/>40+ Perturbation Models<br/>12+ Datasets"]
        scFM_CATALOG["scFM/README.md<br/>23 Foundation Models"]
    end
    
    subgraph "Interactive Platform Layer"
        CHECK_DEGS["check_degs.py<br/>DEG Query Interface"]
        CHECK_PATHWAYS["check_pathways.py<br/>Pathway Enrichment Explorer"]
    end
    
    subgraph "Data Storage Layer"
        GENETIC_CSV["genetic_top20degs_*.csv<br/>14 cell lines"]
        CHEMICAL_CSV["chemical_top20degs_*.csv<br/>Multiple cell lines"]
        GSEA_CSV["chemical_top10gsea_*.csv<br/>Pathway enrichment"]
    end
    
    subgraph "Development Infrastructure"
        DEVCONTAINER["devcontainer.json<br/>Docker environment"]
        LICENSE_FILE["LICENSE<br/>Apache 2.0"]
    end
    
    README_MAIN --> CHECK_DEGS
    README_MAIN --> CHECK_PATHWAYS
    scFM_CATALOG --> README_MAIN
    
    CHECK_DEGS --> GENETIC_CSV
    CHECK_DEGS --> CHEMICAL_CSV
    CHECK_PATHWAYS --> GSEA_CSV
    
    DEVCONTAINER --> CHECK_DEGS
    DEVCONTAINER --> CHECK_PATHWAYS
```

Sources: [README.md:1-94]()

## FastPert Application Architecture

The FastPert platform provides two specialized Streamlit applications for interactive data analysis:

**FastPert Platform Components**
```mermaid
graph LR
    subgraph "User Interface"
        STREAMLIT_UI["Streamlit Web Interface"]
        DEG_URL["benchmarking-single-cell-perturbation-cxpnztwdkmkuhrqv555ut8.streamlit.app"]
        PATHWAY_URL["benchmarking-single-cell-perturbation-h6zgs5utz5cbk9ckdavgxf.streamlit.app"]
    end
    
    subgraph "Application Layer"
        check_degs_py["check_degs.py<br/>DEG Query Application"]
        check_pathways_py["check_pathways.py<br/>Pathway Analysis Application"]
    end
    
    subgraph "Data Processing"
        CSV_PARSER["CSV Data Parser"]
        DATA_FILTER["Filtering & Sorting Logic"]
    end
    
    subgraph "Data Files"
        GENETIC_DATA["genetic_top20degs_*.csv"]
        CHEMICAL_DATA["chemical_top20degs_*.csv"]
        GSEA_DATA["chemical_top10gsea_*.csv"]
    end
    
    DEG_URL --> check_degs_py
    PATHWAY_URL --> check_pathways_py
    
    check_degs_py --> CSV_PARSER
    check_pathways_py --> CSV_PARSER
    
    CSV_PARSER --> DATA_FILTER
    DATA_FILTER --> GENETIC_DATA
    DATA_FILTER --> CHEMICAL_DATA
    DATA_FILTER --> GSEA_DATA
```

Sources: [README.md:78-81]()

## Research Ecosystem Integration

The repository bridges multiple research domains and external platforms:

**External Integrations and Research Workflow**
```mermaid
graph TD
    subgraph "External Platforms"
        TDC_PLATFORM["TDC<br/>tdcommons.ai<br/>Model APIs"]
        CZI_DATABASE["CZI<br/>cellxgene.cziscience.com<br/>Single-cell data discovery"]
        CLUE_IO["C-MAP<br/>clue.io"]
        SCPERTURB["SC-perturb<br/>projects.sanderlab.org/scperturb"]
    end
    
    subgraph "Repository Core"
        MODEL_CATALOG["40+ Model Catalog<br/>README.md lines 4-56"]
        DATASET_CATALOG["Dataset Catalog<br/>README.md lines 58-72"]
        FASTPERT_TOOLS["FastPert Tools<br/>check_degs.py & check_pathways.py"]
    end
    
    subgraph "Research Applications"
        DRUG_DISCOVERY["Drug Discovery Research"]
        BIOMARKER_ID["Biomarker Identification"]
        MODEL_BENCHMARKING["Model Benchmarking"]
        MECHANISM_STUDY["Mechanism Understanding"]
    end
    
    TDC_PLATFORM --> MODEL_CATALOG
    CZI_DATABASE --> DATASET_CATALOG
    CLUE_IO --> DATASET_CATALOG
    SCPERTURB --> DATASET_CATALOG
    
    MODEL_CATALOG --> FASTPERT_TOOLS
    DATASET_CATALOG --> FASTPERT_TOOLS
    
    FASTPERT_TOOLS --> DRUG_DISCOVERY
    FASTPERT_TOOLS --> BIOMARKER_ID
    FASTPERT_TOOLS --> MODEL_BENCHMARKING
    FASTPERT_TOOLS --> MECHANISM_STUDY
```

Sources: [README.md:58-76]()

## Key Features and Capabilities

### Model Coverage
The repository catalogs **40+ perturbation prediction models** spanning from 2018 to 2025, including:
- Classical approaches: `scGEN`, `CPA`, `Gears`
- Deep learning models: `PerturbNet`, `ChemCPA`, `scDiff`
- Specialized architectures: `CINEMA-OT`, `CellOT`, `Biolord`
- Recent innovations: `STATE`, `TxPert`, `scAgent`

### Data Resources
Pre-computed analysis results across **14 cell lines** including:
- **Genetic perturbations**: Top 20 differentially expressed genes per cell line
- **Chemical perturbations**: Drug response profiles and DEG analysis  
- **Pathway enrichment**: GSEA results using Reactome database

### Interactive Analysis
Two specialized web applications accessible via Streamlit:
- **DEG Query Tool**: Exploration of differentially expressed genes
- **Pathway Analysis Tool**: Investigation of enriched biological pathways

### Foundation Model Integration  
Comprehensive catalog of **23 single-cell foundation models** for various analysis tasks including transformers, generative models, and specialized architectures.

Sources: [README.md:4-56](), [README.md:73](), [README.md:78-81]()

## Technical Infrastructure

The repository uses modern development practices with:
- **Containerization**: Docker development environment via `devcontainer.json`
- **Web Framework**: Streamlit for interactive applications
- **Data Format**: Standardized CSV files for cross-platform compatibility
- **Licensing**: Apache 2.0 for open research collaboration
- **Version Control**: GitHub-based collaborative development

Sources: [README.md:86-93]()

---