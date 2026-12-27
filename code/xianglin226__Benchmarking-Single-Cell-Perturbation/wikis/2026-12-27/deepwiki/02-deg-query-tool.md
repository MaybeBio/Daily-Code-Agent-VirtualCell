# DEG Query Tool

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [FastPert/check_degs.py](FastPert/check_degs.py)

</details>



This document covers the DEG (Differentially Expressed Genes) Query Tool, an interactive Streamlit web application that enables researchers to explore gene expression changes across different perturbations and cell lines. The tool provides a user-friendly interface for querying pre-computed differential gene expression data from both genetic and chemical perturbation experiments.

For information about pathway enrichment analysis, see [Pathway Analysis Tool](#2.2). For details about the underlying data structure and organization, see [Data Resources](#3).

## Purpose and User Interface

The DEG Query Tool serves as the primary interface for exploring differentially expressed genes in the FastPert platform. It allows researchers to query specific perturbagens (drugs or genetic knockouts) across 14 different cell lines and retrieve the top 20 most significantly differentially expressed genes ranked by log fold change.

### User Interface Components

The application presents three main input controls:

| Input Field | Type | Options/Format |
|-------------|------|----------------|
| Perturbagen | Text Input | Drug names (e.g., pazopanib) or genes (e.g., CCL1) |
| Cell Line | Dropdown | 14 options: A549, MCF7, PC3, VCAP, MDAMB231, BT20, HT29, A375, HELA, BICR6, YAPC, AGS, U251MG, ES2 |
| Data Type | Dropdown | chemical, genetic |

**DEG Query Interface Flow**
```mermaid
graph TD
    UI_INPUT["User Interface Inputs"]
    DRUG_INPUT["st.text_input()"]
    CELL_SELECT["st.selectbox() - Cell Line"]
    TYPE_SELECT["st.selectbox() - Data Type"]
    
    PROCESSING["Input Processing"]
    CASE_CONVERT["Case Conversion Logic"]
    LOAD_BUTTON["st.button('Load DEGs')"]
    
    DATA_ACCESS["Data File Access"]
    FILE_PATH["f'{type}_top20degs_{cell_line}.csv'"]
    
    RESULTS["Results Display"]
    DATAFRAME["st.dataframe()"]
    
    UI_INPUT --> DRUG_INPUT
    UI_INPUT --> CELL_SELECT
    UI_INPUT --> TYPE_SELECT
    
    DRUG_INPUT --> PROCESSING
    TYPE_SELECT --> PROCESSING
    PROCESSING --> CASE_CONVERT
    CASE_CONVERT --> LOAD_BUTTON
    
    LOAD_BUTTON --> DATA_ACCESS
    CELL_SELECT --> FILE_PATH
    FILE_PATH --> DATA_ACCESS
    
    DATA_ACCESS --> RESULTS
    RESULTS --> DATAFRAME
```

Sources: [FastPert/check_degs.py:5-7]()

## Data Processing Workflow

The tool implements a systematic data processing pipeline that handles user input normalization, file access, and result formatting.

**Data Processing Pipeline**
```mermaid
flowchart TD
    INPUT_NORM["Input Normalization"]
    CHEM_LOWER["drug.lower() for chemical"]
    GEN_UPPER["drug.upper() for genetic"]
    
    FILE_RESOLUTION["File Path Resolution"]
    PATH_CONSTRUCT["/mount/src/.../data/{type}_top20degs_{cell_line}.csv"]
    
    DATA_LOADING["Data Loading & Filtering"]
    CSV_READ["pd.read_csv()"]
    CONDITION_FILTER["dat[dat['condition'] == drug]"]
    
    RESULT_PROCESSING["Result Processing"]
    SORT_LFC["sort_values(by='logfoldchanges', ascending=False)"]
    COLUMN_SELECT["dat[['names','logfoldchanges']]"]
    INDEX_RESET["reset_index(drop=True)"]
    
    INPUT_NORM --> CHEM_LOWER
    INPUT_NORM --> GEN_UPPER
    CHEM_LOWER --> FILE_RESOLUTION
    GEN_UPPER --> FILE_RESOLUTION
    
    FILE_RESOLUTION --> PATH_CONSTRUCT
    PATH_CONSTRUCT --> DATA_LOADING
    DATA_LOADING --> CSV_READ
    CSV_READ --> CONDITION_FILTER
    
    CONDITION_FILTER --> RESULT_PROCESSING
    RESULT_PROCESSING --> SORT_LFC
    SORT_LFC --> COLUMN_SELECT
    COLUMN_SELECT --> INDEX_RESET
```

Sources: [FastPert/check_degs.py:8-24]()

### Input Normalization Logic

The application applies different case conversion rules based on perturbation type:

- **Chemical perturbations**: Drug names converted to lowercase using `drug.lower()` [FastPert/check_degs.py:9]()
- **Genetic perturbations**: Gene names converted to uppercase using `drug.upper()` [FastPert/check_degs.py:11]()

This normalization ensures consistent matching against the condition identifiers stored in the CSV data files.

## File Structure and Data Access

The tool accesses pre-computed DEG data through a standardized file naming convention and directory structure.

### File Path Resolution

Data files follow the pattern: `{type}_top20degs_{cell_line}.csv` where:
- `{type}` is either "chemical" or "genetic"
- `{cell_line}` is one of the 14 supported cell lines

The complete file path is constructed as: `/mount/src/benchmarking-single-cell-perturbation/FastPert/data/{type}_top20degs_{cell_line}.csv` [FastPert/check_degs.py:14]()

### Data File Schema

Each CSV file contains the following key columns:
- `condition`: Perturbagen identifier (drug name or gene symbol)
- `names`: Gene symbols for differentially expressed genes
- `logfoldchanges`: Log fold change values for ranking

Sources: [FastPert/check_degs.py:19-21]()

## Technical Implementation Details

The application is built using Streamlit and implements a reactive user interface pattern where results are generated on-demand when the "Load DEGs" button is pressed.

### Core Data Operations

1. **File Existence Validation**: Uses `os.path.exists()` to verify data availability [FastPert/check_degs.py:15]()
2. **Pandas DataFrame Operations**: Leverages pandas for CSV reading, filtering, and sorting [FastPert/check_degs.py:18-22]()
3. **Conditional Filtering**: Filters dataset by matching the `condition` column against the user-specified perturbagen [FastPert/check_degs.py:19]()

### Result Presentation

The tool displays results in a structured format:
- Header text indicating the query parameters [FastPert/check_degs.py:23]()
- Interactive Streamlit dataframe showing gene names and log fold changes [FastPert/check_degs.py:24]()

## Error Handling

The application implements basic error handling for missing data files. When a requested combination of cell line and perturbation type has no corresponding data file, the tool displays an informative message: "DEGs not found for: {cell_line} with {type} perturbation" [FastPert/check_degs.py:16]()

This error handling ensures graceful degradation when users query combinations that may not be available in the pre-computed dataset.

Sources: [FastPert/check_degs.py:15-16]()

---