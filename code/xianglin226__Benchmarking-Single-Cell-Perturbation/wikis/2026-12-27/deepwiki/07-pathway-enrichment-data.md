# Pathway Enrichment Data

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [FastPert/data/chemical_top10gsea_reactome_A375.csv](FastPert/data/chemical_top10gsea_reactome_A375.csv)
- [FastPert/data/chemical_top10gsea_reactome_A549.csv](FastPert/data/chemical_top10gsea_reactome_A549.csv)
- [FastPert/data/chemical_top10gsea_reactome_BT20.csv](FastPert/data/chemical_top10gsea_reactome_BT20.csv)
- [FastPert/data/chemical_top10gsea_reactome_HELA.csv](FastPert/data/chemical_top10gsea_reactome_HELA.csv)
- [FastPert/data/chemical_top10gsea_reactome_HT29.csv](FastPert/data/chemical_top10gsea_reactome_HT29.csv)
- [FastPert/data/chemical_top10gsea_reactome_MCF7.csv](FastPert/data/chemical_top10gsea_reactome_MCF7.csv)
- [FastPert/data/chemical_top10gsea_reactome_MDAMB231.csv](FastPert/data/chemical_top10gsea_reactome_MDAMB231.csv)
- [FastPert/data/chemical_top10gsea_reactome_PC3.csv](FastPert/data/chemical_top10gsea_reactome_PC3.csv)
- [FastPert/data/chemical_top10gsea_reactome_VCAP.csv](FastPert/data/chemical_top10gsea_reactome_VCAP.csv)

</details>



This document covers the pathway enrichment analysis results available in the FastPert platform, specifically the Gene Set Enrichment Analysis (GSEA) data using Reactome pathways for chemical perturbations across multiple cell lines. For information about the interactive pathway analysis tool that uses this data, see [Pathway Analysis Tool](#2.2). For details about chemical perturbation datasets containing differentially expressed genes, see [Chemical Perturbation Data](#3.2).

## Data Structure and Format

The pathway enrichment data consists of pre-computed GSEA results stored as CSV files in the `FastPert/data/` directory. Each file follows the naming convention `chemical_top10gsea_reactome_[CELL_LINE].csv` and contains the top 10 enriched pathways per chemical perturbation.

```mermaid
erDiagram
    PATHWAY_ENRICHMENT_FILE {
        string Term "Reactome pathway name"
        float NES "Normalized Enrichment Score"
        float FDR_q_val "False Discovery Rate q-value"
        string Perturbation "Chemical compound name"
    }
```

**Data Schema**
Each CSV file contains four columns:
- `Term`: Reactome pathway identifier (e.g., "METABOLISM_OF_RNA", "CELL_CYCLE_CHECKPOINTS")
- `NES`: Normalized Enrichment Score indicating pathway enrichment direction and magnitude
- `FDR q-val`: False Discovery Rate adjusted p-value for statistical significance
- `Perturbation`: Chemical compound name used for the perturbation

Sources: [FastPert/data/chemical_top10gsea_reactome_A375.csv:1-10](), [FastPert/data/chemical_top10gsea_reactome_A549.csv:1-10](), [FastPert/data/chemical_top10gsea_reactome_BT20.csv:1-10]()

## Cell Line Coverage

The pathway enrichment data spans 8 different cancer cell lines, each represented by a separate CSV file in the data directory.

```mermaid
graph TD
    DATA_DIR["FastPert/data/"] --> A375["chemical_top10gsea_reactome_A375.csv"]
    DATA_DIR --> A549["chemical_top10gsea_reactome_A549.csv"] 
    DATA_DIR --> BT20["chemical_top10gsea_reactome_BT20.csv"]
    DATA_DIR --> HELA["chemical_top10gsea_reactome_HELA.csv"]
    DATA_DIR --> HT29["chemical_top10gsea_reactome_HT29.csv"]
    DATA_DIR --> MCF7["chemical_top10gsea_reactome_MCF7.csv"]
    DATA_DIR --> MDAMB231["chemical_top10gsea_reactome_MDAMB231.csv"]
    DATA_DIR --> PC3["chemical_top10gsea_reactome_PC3.csv"]
    
    A375 --> A375_DESC["Melanoma cell line"]
    A549 --> A549_DESC["Lung adenocarcinoma"]
    BT20 --> BT20_DESC["Breast cancer"]
    HELA --> HELA_DESC["Cervical cancer"]
    HT29 --> HT29_DESC["Colorectal cancer"]
    MCF7 --> MCF7_DESC["Breast cancer"]
    MDAMB231 --> MDAMB231_DESC["Breast cancer"]
    PC3 --> PC3_DESC["Prostate cancer"]
```

**Cell Line Details**
| Cell Line | Cancer Type | File Path |
|-----------|-------------|-----------|
| A375 | Melanoma | `chemical_top10gsea_reactome_A375.csv` |
| A549 | Lung adenocarcinoma | `chemical_top10gsea_reactome_A549.csv` |
| BT20 | Breast cancer | `chemical_top10gsea_reactome_BT20.csv` |
| HeLa | Cervical cancer | `chemical_top10gsea_reactome_HELA.csv` |
| HT29 | Colorectal cancer | `chemical_top10gsea_reactome_HT29.csv` |
| MCF7 | Breast cancer | `chemical_top10gsea_reactome_MCF7.csv` |
| MDA-MB-231 | Breast cancer | `chemical_top10gsea_reactome_MDAMB231.csv` |
| PC3 | Prostate cancer | `chemical_top10gsea_reactome_PC3.csv` |

Sources: [FastPert/data/chemical_top10gsea_reactome_A375.csv:1](), [FastPert/data/chemical_top10gsea_reactome_A549.csv:1](), [FastPert/data/chemical_top10gsea_reactome_BT20.csv:1](), [FastPert/data/chemical_top10gsea_reactome_HELA.csv:1](), [FastPert/data/chemical_top10gsea_reactome_HT29.csv:1](), [FastPert/data/chemical_top10gsea_reactome_MCF7.csv:1](), [FastPert/data/chemical_top10gsea_reactome_MDAMB231.csv:1](), [FastPert/data/chemical_top10gsea_reactome_PC3.csv:1]()

## Chemical Perturbation Coverage

The dataset includes pathway enrichment results for diverse chemical compounds ranging from FDA-approved drugs to experimental compounds. Each perturbation shows its top 10 most significantly enriched pathways.

**Example Chemical Perturbations by Category**
- **Kinase Inhibitors**: imatinib, neratinib, palbociclib, dasatinib, erlotinib
- **HDAC Inhibitors**: vorinostat 
- **Hormones**: progesterone, estradiol, tamoxifen
- **Metabolic Modulators**: rosiglitazone, metformin
- **Chemotherapy Agents**: doxorubicin, gemcitabine, mitoxantrone
- **Natural Compounds**: resveratrol, curcumin, gossypol

Sources: [FastPert/data/chemical_top10gsea_reactome_A375.csv:2-11](), [FastPert/data/chemical_top10gsea_reactome_BT20.csv:2-11](), [FastPert/data/chemical_top10gsea_reactome_MCF7.csv:132-141]()

## Reactome Pathway Database Integration

All pathway enrichment results use the Reactome pathway database as the reference gene set collection. Reactome provides hierarchically organized biological pathways covering key cellular processes.

```mermaid
graph TB
    REACTOME["Reactome Database"] --> METABOLISM["Metabolism Pathways"]
    REACTOME --> CELL_CYCLE["Cell Cycle Pathways"] 
    REACTOME --> SIGNALING["Signal Transduction"]
    REACTOME --> IMMUNE["Immune System"]
    REACTOME --> TRANSPORT["Transport Pathways"]
    
    METABOLISM --> RNA_MET["METABOLISM_OF_RNA"]
    METABOLISM --> AMINO_MET["METABOLISM_OF_AMINO_ACIDS_AND_DERIVATIVES"]
    
    CELL_CYCLE --> G2M_CHECK["G2_M_CHECKPOINTS"]
    CELL_CYCLE --> MITOTIC["CELL_CYCLE_MITOTIC"]
    CELL_CYCLE --> DNA_REP["DNA_REPLICATION"]
    
    SIGNALING --> GPCR["GPCR_LIGAND_BINDING"]
    SIGNALING --> TCR["TCR_SIGNALING"]
    
    IMMUNE --> NEUTROPHIL["NEUTROPHIL_DEGRANULATION"]
    IMMUNE --> INTERFERON["INTERFERON_SIGNALING"]
    
    TRANSPORT --> TRANSLATION["TRANSLATION"]
    TRANSPORT --> VESICLE["VESICLE_MEDIATED_TRANSPORT"]
```

**Common Pathway Categories**
- **Translation & RNA Processing**: `TRANSLATION`, `RRNA_PROCESSING`, `METABOLISM_OF_RNA`
- **Cell Cycle Control**: `CELL_CYCLE_CHECKPOINTS`, `G2_M_CHECKPOINTS`, `MITOTIC_METAPHASE_AND_ANAPHASE`
- **Signal Transduction**: `GPCR_LIGAND_BINDING`, `CLASS_A_1_RHODOPSIN_LIKE_RECEPTORS`
- **Immune Response**: `NEUTROPHIL_DEGRANULATION`, `INTERFERON_SIGNALING`
- **Metabolism**: `RESPIRATORY_ELECTRON_TRANSPORT`, `AEROBIC_RESPIRATION_AND_RESPIRATORY_ELECTRON_TRANSPORT`

Sources: [FastPert/data/chemical_top10gsea_reactome_A375.csv:2-31](), [FastPert/data/chemical_top10gsea_reactome_BT20.csv:2-31]()

## GSEA Analysis Results Structure

The pathway enrichment data represents the output of Gene Set Enrichment Analysis, with each row containing quantitative measures of pathway perturbation for specific chemical-cell line combinations.

```mermaid
flowchart LR
    CHEMICAL["Chemical Perturbation"] --> GSEA_ANALYSIS["GSEA Analysis"]
    CELL_LINE["Cell Line"] --> GSEA_ANALYSIS
    REACTOME_DB["Reactome Pathways"] --> GSEA_ANALYSIS
    
    GSEA_ANALYSIS --> NES["Normalized Enrichment Score"]
    GSEA_ANALYSIS --> FDR["FDR q-value"] 
    GSEA_ANALYSIS --> TOP10["Top 10 Pathways"]
    
    NES --> POSITIVE["Positive NES: Pathway Upregulated"]
    NES --> NEGATIVE["Negative NES: Pathway Downregulated"]
    
    FDR --> SIGNIFICANT["FDR < 0.05: Significant"]
    FDR --> NON_SIG["FDR ≥ 0.05: Non-significant"]
```

**Enrichment Score Interpretation**
- **Positive NES**: Pathway is upregulated/activated by the chemical perturbation
- **Negative NES**: Pathway is downregulated/inhibited by the chemical perturbation  
- **FDR q-val < 0.05**: Statistically significant enrichment
- **FDR q-val = 0**: Highly significant enrichment (common in this dataset)

**Example Analysis Results**
```
Term: CELL_CYCLE_CHECKPOINTS
NES: -4.445030543
FDR q-val: 0
Perturbation: mitoxantrone
```
This indicates that mitoxantrone strongly downregulates cell cycle checkpoint pathways (NES = -4.45) with high statistical significance (FDR = 0).

Sources: [FastPert/data/chemical_top10gsea_reactome_A549.csv:82-91](), [FastPert/data/chemical_top10gsea_reactome_MCF7.csv:162-171]()

## Integration with FastPert Platform

The pathway enrichment data integrates with the broader FastPert platform through the `check_pathways.py` application, enabling interactive exploration of chemical-pathway relationships.

```mermaid
graph TB
    USER["Researcher"] --> STREAMLIT["Streamlit Interface"]
    STREAMLIT --> CHECK_PATHWAYS["check_pathways.py"]
    
    CHECK_PATHWAYS --> CSV_PARSER["CSV Data Parser"]
    CSV_PARSER --> PATHWAY_FILES["Pathway Enrichment CSVs"]
    
    PATHWAY_FILES --> A375_DATA["A375 Pathway Data"]
    PATHWAY_FILES --> A549_DATA["A549 Pathway Data"] 
    PATHWAY_FILES --> OTHER_LINES["6 Other Cell Lines"]
    
    CSV_PARSER --> DATA_FILTER["Pathway Filtering"]
    DATA_FILTER --> CHEMICAL_SEARCH["Chemical Selection"]
    DATA_FILTER --> CELL_LINE_SEARCH["Cell Line Selection"]
    DATA_FILTER --> PATHWAY_SEARCH["Pathway Search"]
    
    DATA_FILTER --> RESULTS_DISPLAY["Interactive Results"]
    RESULTS_DISPLAY --> PATHWAY_TABLE["Enrichment Table"]
    RESULTS_DISPLAY --> NES_VISUALIZATION["NES Score Display"]
```

**Platform Integration Points**
- **Data Source**: CSV files in `FastPert/data/` directory
- **Access Method**: Through `check_pathways.py` Streamlit application
- **Query Capabilities**: Filter by chemical compound, cell line, or pathway name
- **Output Format**: Interactive tables showing Term, NES, FDR q-val, and Perturbation

Sources: [FastPert/data/chemical_top10gsea_reactome_A375.csv:1](), diagrams from repository overview

## Data Usage Patterns

The pathway enrichment data supports several key research applications within the single-cell perturbation analysis workflow.

**Primary Use Cases**
1. **Mechanism of Action Analysis**: Identify biological pathways affected by specific chemical perturbations
2. **Cross-Cell Line Comparison**: Compare pathway responses across different cancer cell types  
3. **Drug Target Validation**: Confirm expected pathway modulation for known therapeutic compounds
4. **Biomarker Discovery**: Identify pathway signatures associated with drug sensitivity/resistance

**Data Access Pattern**
```
chemical_top10gsea_reactome_[CELL_LINE].csv
├── Column 1: Term (Reactome pathway)
├── Column 2: NES (enrichment direction/magnitude)  
├── Column 3: FDR q-val (statistical significance)
└── Column 4: Perturbation (chemical compound)
```

**Example Query Workflow**
1. Select cell line of interest (e.g., A375 melanoma)
2. Load corresponding CSV file (`chemical_top10gsea_reactome_A375.csv`)
3. Filter by chemical perturbation (e.g., "imatinib")
4. Review top enriched pathways with their NES scores and significance values

Sources: [FastPert/data/chemical_top10gsea_reactome_A375.csv:1-11](), [FastPert/data/chemical_top10gsea_reactome_BT20.csv:1-11]()

---