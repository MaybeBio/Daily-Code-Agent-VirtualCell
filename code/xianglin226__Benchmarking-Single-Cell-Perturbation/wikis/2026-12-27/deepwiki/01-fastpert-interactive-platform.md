# FastPert Interactive Platform

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [FastPert/check_degs.py](FastPert/check_degs.py)
- [FastPert/check_pathways.py](FastPert/check_pathways.py)

</details>



## Purpose and Scope

The FastPert Interactive Platform provides web-based tools for exploring pre-computed single-cell perturbation analysis results. This system enables researchers to interactively query differentially expressed genes (DEGs) and pathway enrichment data across 14 cell lines for both genetic and chemical perturbations. For information about the underlying data resources, see [Data Resources](#3). For details about the development environment setup, see [Development Environment](#5).

## System Overview

FastPert consists of two Streamlit-based web applications that provide complementary analysis capabilities:

1. **DEG Query Tool** (`check_degs.py`) - Interactive interface for exploring differentially expressed genes
2. **Pathway Analysis Tool** (`check_pathways.py`) - Interface for examining GSEA pathway enrichment results

Both applications follow a consistent architecture pattern: user input collection, file path construction, CSV data loading, and result visualization through Streamlit's dataframe component.

## Application Architecture

### FastPert Component Structure
```mermaid
graph TB
    subgraph "FastPert Platform"
        STREAMLIT_INTERFACE["Streamlit Web Interface"]
        
        subgraph "Applications"
            DEG_APP[check_degs.py<br/>"DEG Query Application"]
            PATHWAY_APP[check_pathways.py<br/>"Pathway Analysis Application"]
        end
        
        subgraph "User Input Components"
            DRUG_INPUT["st.text_input()<br/>Perturbagen Entry"]
            CELL_SELECT["st.selectbox()<br/>Cell Line Selection"]
            TYPE_SELECT["st.selectbox()<br/>Data Type Selection"]
            LOAD_BUTTON["st.button()<br/>Load Trigger"]
        end
        
        subgraph "Data Processing"
            FILE_PATH_CONSTRUCT["File Path Construction<br/>f'{type}_top20degs_{cell_line}.csv'"]
            CSV_LOADER["pd.read_csv()"]
            DATA_FILTER["DataFrame Filtering<br/>dat[dat['condition'] == drug]"]
            SORT_DISPLAY["Data Sorting & Display<br/>st.dataframe()"]
        end
    end
    
    STREAMLIT_INTERFACE --> DEG_APP
    STREAMLIT_INTERFACE --> PATHWAY_APP
    
    DEG_APP --> DRUG_INPUT
    DEG_APP --> CELL_SELECT
    DEG_APP --> TYPE_SELECT
    DEG_APP --> LOAD_BUTTON
    
    PATHWAY_APP --> DRUG_INPUT
    PATHWAY_APP --> CELL_SELECT
    PATHWAY_APP --> LOAD_BUTTON
    
    LOAD_BUTTON --> FILE_PATH_CONSTRUCT
    FILE_PATH_CONSTRUCT --> CSV_LOADER
    CSV_LOADER --> DATA_FILTER
    DATA_FILTER --> SORT_DISPLAY
```

Sources: [FastPert/check_degs.py:1-26](), [FastPert/check_pathways.py:1-24]()

### Data Flow Architecture
```mermaid
graph LR
    subgraph "User Interface Layer"
        USER_INPUT["User Inputs<br/>drug, cell_line, type"]
        STREAMLIT_UI["Streamlit Components<br/>st.text_input, st.selectbox"]
    end
    
    subgraph "Processing Layer"
        INPUT_VALIDATION["Input Processing<br/>drug.lower() / drug.upper()"]
        PATH_BUILDER["File Path Builder<br/>f'/mount/src/.../data/{type}_top20degs_{cell_line}.csv'"]
        FILE_CHECKER["os.path.exists()"]
    end
    
    subgraph "Data Layer"
        CSV_FILES["CSV Data Files<br/>genetic_top20degs_*.csv<br/>chemical_top20degs_*.csv<br/>chemical_top10gsea_reactome_*.csv"]
        PANDAS_DF["DataFrame Operations<br/>filtering, sorting, selection"]
    end
    
    subgraph "Output Layer"
        ERROR_MSG["Error Messages<br/>st.write('DEGs not found')"]
        DATA_DISPLAY["Data Display<br/>st.dataframe(dat)"]
    end
    
    USER_INPUT --> STREAMLIT_UI
    STREAMLIT_UI --> INPUT_VALIDATION
    INPUT_VALIDATION --> PATH_BUILDER
    PATH_BUILDER --> FILE_CHECKER
    
    FILE_CHECKER -->|exists| CSV_FILES
    FILE_CHECKER -->|missing| ERROR_MSG
    
    CSV_FILES --> PANDAS_DF
    PANDAS_DF --> DATA_DISPLAY
```

Sources: [FastPert/check_degs.py:5-24](), [FastPert/check_pathways.py:5-23]()

## Application Components

### DEG Query Tool Implementation

The `check_degs.py` application provides access to differentially expressed gene data through the following components:

| Component | Code Entity | Purpose |
|-----------|-------------|---------|
| Perturbagen Input | `st.text_input("Enter perturbagen...")` | Accepts drug names or gene symbols |
| Cell Line Selector | `st.selectbox("Select Cell Line", [...])` | 14 available cell lines |
| Data Type Selector | `st.selectbox("Select data type", ['chemical','genetic'])` | Perturbation type selection |
| Load Trigger | `st.button("Load DEGs")` | Initiates data retrieval |

The application supports both chemical and genetic perturbations with automatic case conversion: chemical perturbagens are converted to lowercase [FastPert/check_degs.py:9](), while genetic perturbagens are converted to uppercase [FastPert/check_degs.py:11]().

Data processing follows this sequence:
1. File path construction using f-string formatting [FastPert/check_degs.py:14]()
2. File existence validation using `os.path.exists()` [FastPert/check_degs.py:15]()
3. CSV loading with `pd.read_csv()` [FastPert/check_degs.py:18]()
4. Condition filtering: `dat[dat["condition"] == drug]` [FastPert/check_degs.py:19]()
5. Sorting by log fold changes: `sort_values(by="logfoldchanges", ascending=False)` [FastPert/check_degs.py:20]()
6. Column selection: `dat[['names','logfoldchanges']]` [FastPert/check_degs.py:21]()

Sources: [FastPert/check_degs.py:5-24]()

### Pathway Analysis Tool Implementation

The `check_pathways.py` application focuses on GSEA pathway enrichment analysis with a simplified interface:

| Component | Code Entity | Purpose |
|-----------|-------------|---------|
| Perturbagen Input | `st.text_input("Enter perturbagen...")` | Chemical perturbagen entry only |
| Cell Line Selector | Same 14 cell lines as DEG tool | Consistent cell line options |
| Data Type | Fixed to `['chemical']` | Currently supports only chemical perturbations |
| Load Trigger | `st.button("Load Enriched Genesets")` | Initiates GSEA data retrieval |

The data processing pipeline includes:
1. File path construction: `f"{type}_top10gsea_reactome_{cell_line}.csv"` [FastPert/check_pathways.py:14]()
2. Perturbation filtering: `dat[dat["Perturbation"] == drug]` [FastPert/check_pathways.py:19]()
3. NES-based sorting: `sort_values(by="NES", ascending=False)` [FastPert/check_pathways.py:20]()

Sources: [FastPert/check_pathways.py:5-23]()

## Technical Implementation Details

### Supported Cell Lines

Both applications support the same 14 cell lines defined in their selectbox components:

```
['A549', 'MCF7', 'PC3', 'VCAP', 'MDAMB231', 'BT20', 'HT29', 'A375', 'HELA', 'BICR6', 'YAPC', 'AGS', 'U251MG', 'ES2']
```

### Data File Naming Convention

The platform uses consistent file naming patterns:

- **DEG Data**: `{type}_top20degs_{cell_line}.csv`
- **Pathway Data**: `{type}_top10gsea_reactome_{cell_line}.csv`

Where `{type}` is either "chemical" or "genetic", and `{cell_line}` matches the selectbox options.

### Error Handling

Both applications implement basic error handling through file existence checking. When data files are missing, users receive informative error messages via `st.write()` components [FastPert/check_degs.py:16](), [FastPert/check_pathways.py:16]().

### Data Structure Requirements

The applications expect specific CSV column structures:
- **DEG files**: Must contain `condition`, `names`, and `logfoldchanges` columns
- **Pathway files**: Must contain `Perturbation` and `NES` columns

Sources: [FastPert/check_degs.py:1-26](), [FastPert/check_pathways.py:1-24]()

---