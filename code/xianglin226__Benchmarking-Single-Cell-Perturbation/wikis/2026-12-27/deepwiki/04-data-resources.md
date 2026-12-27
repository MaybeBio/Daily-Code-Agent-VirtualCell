# Data Resources

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [FastPert/data/README.md](FastPert/data/README.md)
- [FastPert/data/genetic_top20degs_A375.csv](FastPert/data/genetic_top20degs_A375.csv)

</details>



This page documents the comprehensive datasets included in the repository, covering genetic perturbations, chemical treatments, and pathway analyses across multiple cell lines. The data serves as the foundation for the FastPert interactive analysis platform.

For information about how this data is accessed and analyzed through web interfaces, see [FastPert Interactive Platform](#2). For details about the development environment needed to work with this data, see [Development Environment](#5).

## Purpose and Scope

The data resources provide pre-computed differential gene expression results and pathway enrichment analyses from single-cell perturbation experiments. These datasets enable researchers to explore perturbation effects across different cell lines and treatment conditions without needing to reprocess raw experimental data.

## Data Architecture Overview

The data is organized into three main categories, each stored in CSV format within the `FastPert/data/` directory:

```mermaid
graph TB
    subgraph "FastPert/data/ Directory"
        GENETIC["genetic_top20degs_*.csv"]
        CHEMICAL["chemical_top20degs_*.csv"] 
        PATHWAY["chemical_top10gsea_*.csv"]
    end
    
    subgraph "Cell Line Coverage"
        A375["A375"]
        A549["A549"] 
        MCF7["MCF7"]
        OTHER["+ 11 more cell lines"]
    end
    
    subgraph "Analysis Applications"
        DEG_APP["check_degs.py<br/>DEG Query Interface"]
        PATHWAY_APP["check_pathways.py<br/>Pathway Analysis Interface"]
    end
    
    GENETIC --> A375
    GENETIC --> A549
    GENETIC --> MCF7
    GENETIC --> OTHER
    
    CHEMICAL --> A375
    CHEMICAL --> A549
    CHEMICAL --> MCF7
    CHEMICAL --> OTHER
    
    PATHWAY --> A375
    PATHWAY --> A549
    PATHWAY --> MCF7
    PATHWAY --> OTHER
    
    GENETIC --> DEG_APP
    CHEMICAL --> DEG_APP
    PATHWAY --> PATHWAY_APP
```

Sources: [FastPert/data/genetic_top20degs_A375.csv:1-3574](), [FastPert/data/README.md:1-3]()

## Data File Structure and Format

All datasets follow a consistent CSV structure with three core columns:

```mermaid
graph LR
    subgraph "CSV Structure"
        NAMES["names<br/>Gene symbols"]
        LOGFC["logfoldchanges<br/>Expression changes"]
        CONDITION["condition<br/>Perturbation ID"]
    end
    
    subgraph "Example Data Types"
        GENE_NAMES["PAX8, SLC24A1, CHP1<br/>RBKS, AGA, WWOX"]
        FC_VALUES["0.60485363<br/>-0.719231188<br/>0.372415274"]
        CONDITIONS["KAT5, PRDM2, CBX1<br/>EHMT2, HDAC3, EP300"]
    end
    
    NAMES --> GENE_NAMES
    LOGFC --> FC_VALUES  
    CONDITION --> CONDITIONS
```

### Column Specifications

| Column | Description | Example Values |
|--------|-------------|----------------|
| `names` | Gene symbols for differentially expressed genes | PAX8, SLC24A1, CHP1 |
| `logfoldchanges` | Log2 fold change values (positive = upregulated, negative = downregulated) | 0.60485363, -0.719231188 |
| `condition` | Perturbation identifier (gene knockdown/overexpression or chemical compound) | KAT5, PRDM2, CBX1 |

Sources: [FastPert/data/genetic_top20degs_A375.csv:1-50]()

## Data Processing Pipeline

The data flows through the FastPert system as follows:

```mermaid
graph TD
    subgraph "Data Source"
        CMAP["Connectivity Map (CMap)<br/>Raw perturbation data"]
    end
    
    subgraph "Processing Pipeline"
        PROCESS["Differential Expression<br/>Analysis Pipeline"]
        TOP20["Top 20 DEGs<br/>Selection"]
        GSEA_PROC["GSEA Pathway<br/>Enrichment"]
    end
    
    subgraph "Output Files"
        GENETIC_OUT["genetic_top20degs_*.csv<br/>14 cell lines"]
        CHEMICAL_OUT["chemical_top20degs_*.csv<br/>Multiple cell lines"]
        PATHWAY_OUT["chemical_top10gsea_*.csv<br/>Reactome pathways"]
    end
    
    subgraph "FastPert Applications"
        CSV_PARSER["CSV Data Parser"]
        DEG_FILTER["Data Filtering & Sorting"]
        WEB_UI["Streamlit Web Interface"]
    end
    
    CMAP --> PROCESS
    PROCESS --> TOP20
    PROCESS --> GSEA_PROC
    
    TOP20 --> GENETIC_OUT
    TOP20 --> CHEMICAL_OUT
    GSEA_PROC --> PATHWAY_OUT
    
    GENETIC_OUT --> CSV_PARSER
    CHEMICAL_OUT --> CSV_PARSER
    PATHWAY_OUT --> CSV_PARSER
    
    CSV_PARSER --> DEG_FILTER
    DEG_FILTER --> WEB_UI
```

Sources: [FastPert/data/README.md:2]()

## Cell Line Coverage

The dataset encompasses 14+ cell lines with comprehensive perturbation profiles:

| Cell Line | Tissue Type | Genetic Perturbations | Chemical Perturbations | Pathway Data |
|-----------|-------------|----------------------|----------------------|--------------|
| A375 | Melanoma | ✓ | ✓ | ✓ |
| A549 | Lung | ✓ | ✓ | ✓ |
| MCF7 | Breast | ✓ | ✓ | ✓ |
| HT29 | Colon | ✓ | ✓ | ✓ |
| PC3 | Prostate | ✓ | ✓ | ✓ |
| VCAP | Prostate | ✓ | ✓ | ✓ |
| +8 more | Various | ✓ | ✓ | ✓ |

## Perturbation Condition Coverage

### Genetic Perturbations

The genetic perturbation data includes knockdown/overexpression experiments for chromatin modifiers and transcriptional regulators:

**Example conditions from A375 data:**
- Chromatin modifiers: `KAT5`, `PRDM2`, `CBX1`, `KAT6B`, `EHMT2`, `HDAC3`, `EP300`
- Transcription factors: `NELFA`, `ASH2L`, `BRD2`, `CHD8`
- Signaling proteins: `P2RX7`, `ELK4`, `HTR2C`, `EGFR`

Sources: [FastPert/data/genetic_top20degs_A375.csv:1-100]()

### Chemical Perturbations  

Chemical perturbation data covers small molecule treatments with corresponding differential expression profiles and pathway enrichment results.

### Pathway Enrichment Data

GSEA results use the Reactome pathway database to identify biological processes affected by chemical perturbations. Results include the top 10 most significantly enriched pathways per condition.

## Data Access Patterns

The FastPert applications access this data through specific file naming conventions:

```mermaid
graph LR
    subgraph "File Naming Pattern"
        PREFIX["Perturbation Type<br/>genetic_ or chemical_"]
        ANALYSIS["Analysis Type<br/>top20degs_ or top10gsea_"]
        CELLLINE["Cell Line<br/>A375, A549, MCF7, etc."]
        EXT[".csv"]
    end
    
    subgraph "Example Files"
        EX1["genetic_top20degs_A375.csv"]
        EX2["chemical_top20degs_A549.csv"] 
        EX3["chemical_top10gsea_MCF7.csv"]
    end
    
    PREFIX --> ANALYSIS
    ANALYSIS --> CELLLINE  
    CELLLINE --> EXT
    
    PREFIX --> EX1
    PREFIX --> EX2
    PREFIX --> EX3
```

This standardized naming allows the FastPert applications to dynamically load and filter data based on user selections for perturbation type, analysis method, and cell line.

Sources: [FastPert/data/genetic_top20degs_A375.csv:1](), [FastPert/data/README.md:1-3]()

---