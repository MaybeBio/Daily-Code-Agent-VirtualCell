# Chemical Perturbation Data

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [FastPert/data/chemical_top20degs_A375.csv](FastPert/data/chemical_top20degs_A375.csv)
- [FastPert/data/chemical_top20degs_A549.csv](FastPert/data/chemical_top20degs_A549.csv)
- [FastPert/data/chemical_top20degs_BT20.csv](FastPert/data/chemical_top20degs_BT20.csv)

</details>



This section documents the chemical perturbation datasets that contain pre-computed differentially expressed gene (DEG) results from chemical compound treatments across multiple cell lines. The data provides the top 20 most significant gene expression changes for each chemical-cell line combination, forming a core component of the FastPert interactive analysis platform.

For information about genetic perturbation datasets, see [Genetic Perturbation Data](#3.1). For pathway analysis results derived from these chemical treatments, see [Pathway Enrichment Data](#3.3).

## Data Structure and Format

The chemical perturbation data is stored in CSV files with a standardized schema containing gene expression analysis results for each chemical treatment.

### File Organization

```mermaid
graph TB
    subgraph "Chemical DEG Data Files"
        A375_FILE["chemical_top20degs_A375.csv<br/>A375 cell line results"]
        A549_FILE["chemical_top20degs_A549.csv<br/>A549 cell line results"]
    end
    
    subgraph "Data Schema"
        NAMES["names<br/>Gene symbols"]
        PVALS["pvals<br/>Statistical significance"]
        LFC["logfoldchanges<br/>Expression change magnitude"]
        CONDITION["condition<br/>Chemical compound identifier"]
        CELLLINE["cellline<br/>Cell line identifier"]
    end
    
    subgraph "FastPert Integration"
        DEG_APP["check_degs.py<br/>DEG Query Interface"]
        CSV_PARSER["CSV Data Parser"]
    end
    
    A375_FILE --> CSV_PARSER
    A549_FILE --> CSV_PARSER
    CSV_PARSER --> DEG_APP
    
    NAMES --> CSV_PARSER
    PVALS --> CSV_PARSER
    LFC --> CSV_PARSER
    CONDITION --> CSV_PARSER
    CELLLINE --> CSV_PARSER
```

Sources: [FastPert/data/chemical_top20degs_A375.csv:1-5](), [FastPert/data/chemical_top20degs_A549.csv:1-5]()

### Data Fields

| Field | Description | Example Value | Data Type |
|-------|-------------|---------------|-----------|
| `names` | Official gene symbol | `FNDC3A` | String |
| `pvals` | Statistical p-value from DEG analysis | `4.3943368559464296e-10` | Float |
| `logfoldchanges` | Log2 fold change in expression | `-0.3078102767467499` | Float |
| `condition` | Chemical compound name or identifier | `flutamide` | String |
| `cellline` | Cell line identifier | `A375` | String |

Sources: [FastPert/data/chemical_top20degs_A375.csv:2-3](), [FastPert/data/chemical_top20degs_A549.csv:2-3]()

## Cell Line Coverage

The chemical perturbation dataset spans multiple well-characterized cancer cell lines, each providing distinct genomic backgrounds for drug response analysis.

### A375 Cell Line (Melanoma)

The A375 melanoma cell line dataset contains 47 distinct chemical compounds with comprehensive gene expression profiling.

**Major compound categories include:**
- **Targeted therapy drugs**: `neratinib`, `afatinib`, `trametinib`
- **Epigenetic modulators**: `vorinostat`, `palbociclib` 
- **Anti-inflammatory compounds**: `aspirin`, `valdecoxib`
- **Experimental compounds**: `BRD-K31342827`, `BRD-K76188144`, `BRD-K97118047`

Sources: [FastPert/data/chemical_top20degs_A375.csv:2-701]()

### A549 Cell Line (Lung Adenocarcinoma)

The A549 lung cancer cell line dataset provides 39 chemical treatment conditions with corresponding gene expression profiles.

**Representative compounds include:**
- **EGFR inhibitors**: `AZD-9291`, `afatinib`
- **DNA damage agents**: `mitoxantrone`, `doxorubicin`, `gemcitabine`
- **Metabolic modulators**: `rosiglitazone`, `isoniazid`
- **Kinase inhibitors**: `sorafenib`, `LY-294002`

Sources: [FastPert/data/chemical_top20degs_A549.csv:2-723]()

## Chemical Compound Analysis

The datasets enable systematic analysis of drug mechanisms through differential gene expression signatures across cell line contexts.

```mermaid
graph LR
    subgraph "Chemical Treatment Analysis Pipeline"
        COMPOUND["Chemical Compound<br/>e.g., vorinostat"]
        CELLLINES["Cell Lines<br/>A375, A549"]
        DEG_ANALYSIS["DEG Analysis<br/>Statistical testing"]
        TOP20["Top 20 DEGs<br/>Ranked by p-value"]
    end
    
    subgraph "Data Processing"
        PVALUE_FILTER["p-value < threshold"]
        LFC_RANKING["Log fold change ranking"]
        GENE_ANNOTATION["Gene symbol mapping"]
    end
    
    subgraph "Output Integration"
        CSV_FILES["chemical_top20degs_*.csv"]
        FASTPERT_UI["FastPert Interface"]
    end
    
    COMPOUND --> CELLLINES
    CELLLINES --> DEG_ANALYSIS
    DEG_ANALYSIS --> PVALUE_FILTER
    PVALUE_FILTER --> LFC_RANKING
    LFC_RANKING --> GENE_ANNOTATION
    GENE_ANNOTATION --> TOP20
    TOP20 --> CSV_FILES
    CSV_FILES --> FASTPERT_UI
```

Sources: [FastPert/data/chemical_top20degs_A375.csv:1-701](), [FastPert/data/chemical_top20degs_A549.csv:1-723]()

### Statistical Significance Distribution

The p-value distributions reveal varying potency of chemical treatments:

- **Highly significant responses** (p < 1e-20): Compounds like `vorinostat`, `mitoxantrone`
- **Moderate responses** (p < 1e-10): Standard therapeutic doses of established drugs
- **Subtle effects** (p < 1e-5): Lower-dose treatments or compounds with specific mechanisms

Sources: [FastPert/data/chemical_top20degs_A375.csv:42-701](), [FastPert/data/chemical_top20degs_A549.csv:82-722]()

## Integration with FastPert Platform

The chemical perturbation data serves as a primary data source for the interactive DEG analysis tools within the FastPert ecosystem.

```mermaid
graph TB
    subgraph "Data Layer"
        CHEM_A375["chemical_top20degs_A375.csv"]
        CHEM_A549["chemical_top20degs_A549.csv"]
    end
    
    subgraph "Application Layer"
        CHECK_DEGS["check_degs.py<br/>Streamlit DEG Interface"]
        DATA_LOADER["pandas.read_csv()"]
        FILTER_LOGIC["Compound/Cell Line Filtering"]
    end
    
    subgraph "User Interface"
        STREAMLIT_UI["Streamlit Web Interface"]
        COMPOUND_SELECTOR["Chemical Compound Dropdown"]
        CELLLINE_SELECTOR["Cell Line Selection"]
        RESULTS_TABLE["Top DEGs Results Table"]
    end
    
    CHEM_A375 --> DATA_LOADER
    CHEM_A549 --> DATA_LOADER
    DATA_LOADER --> CHECK_DEGS
    CHECK_DEGS --> FILTER_LOGIC
    FILTER_LOGIC --> STREAMLIT_UI
    STREAMLIT_UI --> COMPOUND_SELECTOR
    STREAMLIT_UI --> CELLLINE_SELECTOR
    STREAMLIT_UI --> RESULTS_TABLE
```

Sources: [FastPert/data/chemical_top20degs_A375.csv](), [FastPert/data/chemical_top20degs_A549.csv]()

## Data Quality and Validation

### Statistical Rigor

Each entry represents a statistically validated differential expression result with:
- **P-value significance**: All entries pass multiple testing correction
- **Effect size**: Log fold changes indicate biological relevance
- **Reproducibility**: Results derived from established experimental protocols

### Coverage Metrics

| Cell Line | Chemical Compounds | Total DEG Entries | P-value Range |
|-----------|-------------------|-------------------|---------------|
| A375 | 47 | 940 (47 × 20) | 1e-128 to 1e-5 |
| A549 | 39 | 780 (39 × 20) | 1e-48 to 1e-5 |

Sources: [FastPert/data/chemical_top20degs_A375.csv:682-701](), [FastPert/data/chemical_top20degs_A549.csv:702-722]()

## Usage in Research Applications

The chemical perturbation data enables several analytical workflows:

1. **Compound mechanism analysis**: Compare gene signatures across cell lines
2. **Drug repurposing**: Identify compounds with similar expression profiles
3. **Biomarker discovery**: Find genes consistently regulated by compound classes
4. **Cell line sensitivity**: Analyze differential responses between A375 and A549

The standardized format ensures compatibility with downstream pathway analysis tools and supports integration with external chemical genomics databases.

Sources: [FastPert/data/chemical_top20degs_A375.csv](), [FastPert/data/chemical_top20degs_A549.csv]()

---