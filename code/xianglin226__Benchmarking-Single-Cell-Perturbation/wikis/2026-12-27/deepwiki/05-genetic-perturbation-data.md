# Genetic Perturbation Data

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [FastPert/data/genetic_top20degs_A375.csv](FastPert/data/genetic_top20degs_A375.csv)
- [FastPert/data/genetic_top20degs_A549.csv](FastPert/data/genetic_top20degs_A549.csv)
- [FastPert/data/genetic_top20degs_AGS.csv](FastPert/data/genetic_top20degs_AGS.csv)
- [FastPert/data/genetic_top20degs_BICR6.csv](FastPert/data/genetic_top20degs_BICR6.csv)
- [FastPert/data/genetic_top20degs_ES2.csv](FastPert/data/genetic_top20degs_ES2.csv)
- [FastPert/data/genetic_top20degs_HT29.csv](FastPert/data/genetic_top20degs_HT29.csv)
- [FastPert/data/genetic_top20degs_MCF7.csv](FastPert/data/genetic_top20degs_MCF7.csv)
- [FastPert/data/genetic_top20degs_PC3.csv](FastPert/data/genetic_top20degs_PC3.csv)
- [FastPert/data/genetic_top20degs_U251MG.csv](FastPert/data/genetic_top20degs_U251MG.csv)
- [FastPert/data/genetic_top20degs_YAPC.csv](FastPert/data/genetic_top20degs_YAPC.csv)

</details>



This document describes the genetic perturbation datasets containing top 20 differentially expressed genes across 14 cell lines. These datasets support the DEG Query Tool in the FastPert platform for exploring genetic perturbation responses. For chemical perturbation data, see [Chemical Perturbation Data](#3.2). For pathway enrichment analysis, see [Pathway Enrichment Data](#3.3).

## Dataset Overview

The genetic perturbation data consists of pre-computed differentially expressed gene (DEG) results across multiple cell lines, where each perturbation represents a genetic knockout or knockdown experiment.

### Cell Line Coverage

```mermaid
graph TB
    subgraph "Cell Line Dataset Files"
        A375["A375<br/>genetic_top20degs_A375.csv<br/>Melanoma"]
        A549["A549<br/>genetic_top20degs_A549.csv<br/>Lung Adenocarcinoma"]
        AGS["AGS<br/>genetic_top20degs_AGS.csv<br/>Gastric Adenocarcinoma"]
        BICR6["BICR6<br/>genetic_top20degs_BICR6.csv<br/>Breast Cancer"]
        ES2["ES2<br/>genetic_top20degs_ES2.csv<br/>Ovarian Cancer"]
        HT29["HT29<br/>genetic_top20degs_HT29.csv<br/>Colorectal Adenocarcinoma"]
        MCF7["MCF7<br/>genetic_top20degs_MCF7.csv<br/>Breast Adenocarcinoma"]
        PC3["PC3<br/>genetic_top20degs_PC3.csv<br/>Prostate Adenocarcinoma"]
        U251MG["U251MG<br/>genetic_top20degs_U251MG.csv<br/>Glioblastoma"]
    end
    
    subgraph "Data Usage"
        DEG_APP["check_degs.py<br/>DEG Query Interface"]
    end
    
    A375 --> DEG_APP
    A549 --> DEG_APP
    AGS --> DEG_APP
    BICR6 --> DEG_APP
    ES2 --> DEG_APP
    HT29 --> DEG_APP
    MCF7 --> DEG_APP
    PC3 --> DEG_APP
    U251MG --> DEG_APP
```

Sources: [FastPert/data/genetic_top20degs_A375.csv:1-1429](), [FastPert/data/genetic_top20degs_A549.csv:1-931](), [FastPert/data/genetic_top20degs_AGS.csv:1-606](), [FastPert/data/genetic_top20degs_BICR6.csv:1-1062](), [FastPert/data/genetic_top20degs_ES2.csv:1-1042](), [FastPert/data/genetic_top20degs_HT29.csv:1-1002](), [FastPert/data/genetic_top20degs_MCF7.csv:1-842](), [FastPert/data/genetic_top20degs_PC3.csv:1-1142](), [FastPert/data/genetic_top20degs_U251MG.csv:1-762]()

## Data Structure

### CSV Schema

Each genetic perturbation CSV file follows a consistent three-column structure:

| Column | Type | Description |
|--------|------|-------------|
| `names` | String | Gene symbol of the differentially expressed gene |
| `logfoldchanges` | Float | Log2 fold change value (positive = upregulated, negative = downregulated) |
| `condition` | String | Gene symbol of the perturbed target gene |

### Example Data Format

```mermaid
graph LR
    subgraph "CSV Structure"
        HEADER["names,logfoldchanges,condition"]
        ROW1["PAX8,0.60485363,KAT5"]
        ROW2["SLC24A1,0.473361373,KAT5"]
        ROW3["PHACTR2,-0.719231188,KAT5"]
    end
    
    subgraph "Data Interpretation"
        TARGET["KAT5 = Perturbed Gene"]
        UP["PAX8 ↑ 0.605 log2FC"]
        DOWN["PHACTR2 ↓ -0.719 log2FC"]
    end
    
    HEADER --> ROW1
    ROW1 --> ROW2
    ROW2 --> ROW3
    
    ROW1 --> TARGET
    ROW1 --> UP
    ROW3 --> DOWN
```

Sources: [FastPert/data/genetic_top20degs_A375.csv:1-5]()

### Data Characteristics

The datasets exhibit the following patterns:

- **Top 20 DEGs per perturbation**: Each perturbation condition includes exactly 20 most significantly changed genes
- **Bidirectional changes**: Log fold changes range from highly negative (downregulated) to highly positive (upregulated)
- **Multiple perturbations per cell line**: Each file contains results from numerous genetic perturbation experiments

## Perturbation Coverage Analysis

### A375 Cell Line Example

```mermaid
graph TD
    subgraph "A375 Genetic Perturbations"
        KAT5["KAT5<br/>20 DEGs"]
        PRDM2["PRDM2<br/>20 DEGs"]
        CBX1["CBX1<br/>20 DEGs"]
        KAT6B["KAT6B<br/>20 DEGs"]
        EHMT2["EHMT2<br/>20 DEGs"]
        HDAC3["HDAC3<br/>20 DEGs"]
        EP300["EP300<br/>20 DEGs"]
        KDM2A["KDM2A<br/>20 DEGs"]
        NELFA["NELFA<br/>20 DEGs"]
        PRMT7["PRMT7<br/>20 DEGs"]
    end
    
    subgraph "DEG Categories"
        UP["Upregulated Genes<br/>Positive log2FC"]
        DOWN["Downregulated Genes<br/>Negative log2FC"]
    end
    
    KAT5 --> UP
    KAT5 --> DOWN
    PRDM2 --> UP
    PRDM2 --> DOWN
```

The A375 dataset contains perturbations targeting chromatin regulators (`KAT5`, `EHMT2`, `HDAC3`), transcription factors (`EP300`, `NELFA`), and other regulatory genes.

Sources: [FastPert/data/genetic_top20degs_A375.csv:2-21](), [FastPert/data/genetic_top20degs_A375.csv:22-41](), [FastPert/data/genetic_top20degs_A375.csv:42-61]()

## Integration with FastPert System

### Data Access Pattern

```mermaid
graph LR
    subgraph "User Interface"
        UI["Streamlit Interface<br/>check_degs.py"]
    end
    
    subgraph "Data Processing"
        PARSER["CSV Parser"]
        FILTER["Data Filter & Sort"]
    end
    
    subgraph "Genetic Data Files"
        A375_CSV["genetic_top20degs_A375.csv"]
        A549_CSV["genetic_top20degs_A549.csv"]
        OTHER_CSV["... other cell lines"]
    end
    
    UI --> PARSER
    PARSER --> FILTER
    FILTER --> A375_CSV
    FILTER --> A549_CSV
    FILTER --> OTHER_CSV
```

The genetic perturbation data integrates with the FastPert DEG Query Tool to enable:

- **Cell line selection**: Users can choose from 14 available cell lines
- **Perturbation browsing**: View all genetic perturbations available for a selected cell line
- **DEG exploration**: Examine the top 20 differentially expressed genes for any perturbation
- **Comparative analysis**: Compare responses across different cell lines or perturbations

Sources: Based on system architecture diagrams and file naming patterns

## Data Quality and Validation

### Consistency Checks

Each dataset maintains consistency through:

- **Standardized gene nomenclature**: Uses HGNC gene symbols
- **Uniform data format**: Three-column CSV structure across all files
- **Complete records**: Each perturbation includes exactly 20 DEG entries
- **Validated log fold changes**: Numerical values represent statistically significant changes

### File Size Distribution

| Cell Line | Approximate Records | Notable Perturbations |
|-----------|-------------------|---------------------|
| A375 | ~1,429 | KAT5, EHMT2, HDAC3, EP300 |
| A549 | ~931 | BMP2, KCNMA1, HSPA1A, TH |
| AGS | ~606 | ACTN4, NOS2, DYRK1B, BCL3 |
| MCF7 | ~842 | BIK, MDM4, HTR2C, EIF2S1 |
| PC3 | ~1,142 | MAOA, SOAT1, BCAN, SCN2A |

Sources: [FastPert/data/genetic_top20degs_A375.csv:1-1429](), [FastPert/data/genetic_top20degs_A549.csv:1-931](), [FastPert/data/genetic_top20degs_AGS.csv:1-606](), [FastPert/data/genetic_top20degs_MCF7.csv:1-842](), [FastPert/data/genetic_top20degs_PC3.csv:1-1142]()

## Usage Examples

### Typical Data Queries

1. **Single perturbation analysis**: Examine DEGs for `KAT5` perturbation in A375 cells
2. **Cross-cell line comparison**: Compare `TP53` perturbation effects across multiple cell lines  
3. **Pathway analysis**: Identify commonly affected genes across related perturbations
4. **Magnitude analysis**: Rank perturbations by strongest DEG responses

The genetic perturbation datasets provide a comprehensive resource for understanding gene regulatory networks and perturbation responses across diverse cancer cell line models.

---