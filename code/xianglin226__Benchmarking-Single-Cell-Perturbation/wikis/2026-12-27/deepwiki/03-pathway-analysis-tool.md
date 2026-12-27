# Pathway Analysis Tool

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [FastPert/check_pathways.py](FastPert/check_pathways.py)

</details>



## Purpose and Scope

The Pathway Analysis Tool is a Streamlit-based web interface within the FastPert platform that enables researchers to explore gene set enrichment analysis (GSEA) results for chemical perturbations. This tool provides access to pre-computed pathway enrichment data using the Reactome database across multiple cell lines. For information about differential gene expression analysis, see [DEG Query Tool](#2.1). For details about the underlying pathway enrichment datasets, see [Pathway Enrichment Data](#3.3).

## System Architecture

The Pathway Analysis Tool operates as a standalone Streamlit application that queries pre-computed GSEA results stored in CSV files.

### Application Flow Diagram

```mermaid
graph TD
    USER["User Interface"]
    DRUG_INPUT["drug (text_input)"]
    CELL_SELECT["cell_line (selectbox)"]
    TYPE_SELECT["type (selectbox)"]
    LOAD_BUTTON["Load Enriched Genesets (button)"]
    
    FILE_PATH["file_path generation"]
    FILE_CHECK["os.path.exists() check"]
    CSV_LOAD["pd.read_csv()"]
    DATA_FILTER["dat[dat['Perturbation'] == drug]"]
    DATA_SORT["dat.sort_values(by='NES')"]
    DISPLAY["st.dataframe(dat)"]
    
    USER --> DRUG_INPUT
    USER --> CELL_SELECT
    USER --> TYPE_SELECT
    USER --> LOAD_BUTTON
    
    LOAD_BUTTON --> FILE_PATH
    FILE_PATH --> FILE_CHECK
    FILE_CHECK --> CSV_LOAD
    CSV_LOAD --> DATA_FILTER
    DATA_FILTER --> DATA_SORT
    DATA_SORT --> DISPLAY
```

Sources: [FastPert/check_pathways.py:1-24]()

### Code Entity Mapping

```mermaid
graph LR
    subgraph "UI_Components"
        st_text_input["st.text_input()"]
        st_selectbox["st.selectbox()"]
        st_button["st.button()"]
        st_dataframe["st.dataframe()"]
    end
    
    subgraph "Data_Processing"
        pd_read_csv["pd.read_csv()"]
        sort_values["sort_values()"]
        reset_index["reset_index()"]
    end
    
    subgraph "File_System"
        os_path_exists["os.path.exists()"]
        file_path_template["/mount/src/.../data/{type}_top10gsea_reactome_{cell_line}.csv"]
    end
    
    subgraph "Data_Columns"
        Perturbation["'Perturbation' column"]
        NES["'NES' column"]
    end
    
    st_text_input --> Perturbation
    st_selectbox --> file_path_template
    st_button --> os_path_exists
    pd_read_csv --> sort_values
    sort_values --> NES
    sort_values --> st_dataframe
```

Sources: [FastPert/check_pathways.py:5-23]()

## User Interface Components

### Input Controls

The tool provides three primary input controls for users to specify their query parameters:

| Component | Type | Purpose | Values |
|-----------|------|---------|--------|
| `drug` | `st.text_input()` | Perturbagen identifier | Free text (e.g., "pazopanib") |
| `cell_line` | `st.selectbox()` | Target cell line | 14 predefined options |
| `type` | `st.selectbox()` | Perturbation type | Currently only "chemical" |

The supported cell lines are: `A549`, `MCF7`, `PC3`, `VCAP`, `MDAMB231`, `BT20`, `HT29`, `A375`, `HELA`, `BICR6`, `YAPC`, `AGS`, `U251MG`, `ES2`.

Sources: [FastPert/check_pathways.py:5-7]()

### Input Processing

The application performs case normalization on the drug input when the type is "chemical":

```python
if type == 'chemical':
    drug = drug.lower()
```

Sources: [FastPert/check_pathways.py:8-9]()

## Data Processing Workflow

### File Path Resolution

The tool constructs file paths using a standardized naming convention:

```python
file_path = f"/mount/src/benchmarking-single-cell-perturbation/FastPert/data/{type}_top10gsea_reactome_{cell_line}.csv"
```

Sources: [FastPert/check_pathways.py:14]()

### Data Loading and Filtering Pipeline

```mermaid
graph TD
    START["User clicks 'Load Enriched Genesets'"]
    PATH_GEN["Generate file_path from inputs"]
    EXISTS_CHECK["Check os.path.exists(file_path)"]
    ERROR_MSG["Display 'Genesets not found' message"]
    LOAD_CSV["dat = pd.read_csv(file_path)"]
    FILTER_DRUG["dat = dat[dat['Perturbation'] == drug]"]
    SORT_NES["dat = dat.sort_values(by='NES', ascending=False)"]
    RESET_IDX["dat = dat.reset_index(drop=True)"]
    DISPLAY_DATA["st.dataframe(dat)"]
    
    START --> PATH_GEN
    PATH_GEN --> EXISTS_CHECK
    EXISTS_CHECK -->|False| ERROR_MSG
    EXISTS_CHECK -->|True| LOAD_CSV
    LOAD_CSV --> FILTER_DRUG
    FILTER_DRUG --> SORT_NES
    SORT_NES --> RESET_IDX
    RESET_IDX --> DISPLAY_DATA
```

Sources: [FastPert/check_pathways.py:13-23]()

### Data Sorting and Display

The results are sorted by the `NES` (Normalized Enrichment Score) column in descending order, showing the most positively enriched pathways first. The data is then displayed using Streamlit's `st.dataframe()` component with a descriptive message.

Sources: [FastPert/check_pathways.py:20-23]()

## Technical Implementation Details

### Error Handling

The application implements basic file existence checking and provides user-friendly error messages when pathway data is not available for a specific cell line and perturbation type combination.

Sources: [FastPert/check_pathways.py:15-16]()

### Data Structure Requirements

The tool expects CSV files with the following column structure:
- `Perturbation`: String identifier for the perturbagen
- `NES`: Normalized Enrichment Score (numeric)
- Additional pathway metadata columns

Sources: [FastPert/check_pathways.py:19-20]()

### Future Extensions

The code includes commented sections indicating planned support for genetic perturbations, with uppercase normalization for genetic perturbagen names.

Sources: [FastPert/check_pathways.py:10-11]()

---