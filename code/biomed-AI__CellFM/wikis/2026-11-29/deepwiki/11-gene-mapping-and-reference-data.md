# Gene Mapping and Reference Data

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [csv/.ipynb_checkpoints/dump-checkpoint.json](csv/.ipynb_checkpoints/dump-checkpoint.json)
- [csv/.ipynb_checkpoints/gene_info-checkpoint.csv](csv/.ipynb_checkpoints/gene_info-checkpoint.csv)
- [csv/.ipynb_checkpoints/genemap-checkpoint.csv](csv/.ipynb_checkpoints/genemap-checkpoint.csv)
- [csv/.ipynb_checkpoints/updated_hgcn-checkpoint.tsv](csv/.ipynb_checkpoints/updated_hgcn-checkpoint.tsv)
- [csv/dump.json](csv/dump.json)
- [tutorials/process.ipynb](tutorials/process.ipynb)

</details>



Gene Mapping and Reference Data Management are critical components of the CellFM data processing pipeline that standardize gene names across different single-cell RNA sequencing datasets and manage the reference gene information. This system addresses the challenge of inconsistent gene naming conventions used by different researchers and databases by mapping various gene identifiers to a standardized nomenclature using HGNC (HUGO Gene Nomenclature Committee) standards.

## Purpose and Functionality

The Gene Mapping and Reference Data system resolves inconsistencies in gene nomenclature by:

1. Converting non-standard gene names to approved HUGO Gene Nomenclature Committee (HGNC) symbols
2. Handling gene aliases and previous symbols that may appear in datasets
3. Managing comprehensive gene reference data including biotype and structural information
4. Creating numerical gene indices (`genemap`) for efficient model processing
5. Ensuring consistent gene identifiers are used throughout the CellFM pipeline
6. Filtering out genes that cannot be mapped to the reference set

This standardization is essential for enabling cross-dataset analysis and ensuring the foundation model can effectively learn from diverse data sources.

Sources: [tutorials/process.ipynb:103-124](), [tutorials/process.ipynb:57-60]()

## Gene Mapping Workflow

### Reference Data Loading and Processing

```mermaid
flowchart TD
    subgraph "Reference Files"
        GeneInfoCsv["gene_info.csv"]
        HgncTsv["updated_hgcn.tsv"]
    end

    subgraph "Data Loading"
        LoadGeneInfo["pd.read_csv(gene_info.csv)"]
        LoadHgnc["pd.read_csv(updated_hgcn.tsv)"]
        FilterApproved["hgcn[hgcn['Status']=='Approved']"]
    end

    subgraph "Dictionary Creation"
        CreateGeneset["geneset = gene_info.index"]
        CreateGenemap["genemap = {j:i+1 for i,j in enumerate(geneset)}"]
        BuildMapDict["Build map_dict from aliases and previous symbols"]
    end

    subgraph "map_dict Construction"
        ProcessAliases["Process 'Alias symbols' column"]
        ProcessPrevious["Process 'Previous symbols' column"]
        FinalMapDict["map_dict[alternative] = official"]
    end

    GeneInfoCsv --> LoadGeneInfo
    HgncTsv --> LoadHgnc
    LoadHgnc --> FilterApproved
    
    LoadGeneInfo --> CreateGeneset
    CreateGeneset --> CreateGenemap
    FilterApproved --> BuildMapDict
    
    BuildMapDict --> ProcessAliases
    BuildMapDict --> ProcessPrevious
    ProcessAliases --> FinalMapDict
    ProcessPrevious --> FinalMapDict
```

### Gene Mapping Process

```mermaid
flowchart TD
    subgraph "Input"
        AnnData["adata (AnnData object)"]
        Geneset["geneset (reference genes)"]
        MapDict["map_dict (alias mappings)"]
    end

    subgraph "map_gene Function"
        SetKey["Set gene key: adata.var['gene'] = adata.var_names"]
        FindDiff1["diff = np.setdiff1d(adata.var[key], geneset)"]
        Print1["print(diff.shape) # Unmapped count"]
        StoreNames["Store old_name, new_name, origin"]
        MapLoop["for i in diff: map using map_dict.get(i)"]
        FindDiff2["diff = np.setdiff1d(adata.var['new_name'], geneset)"]
        Print2["print(diff.shape) # Final unmapped count"]
        UpdateVarNames["adata.var_names = adata.var['new_name']"]
    end

    subgraph "Output"
        MappedAdata["Updated AnnData with standardized gene names"]
        UnmappedGenes["diff array (unmapped genes)"]
    end

    AnnData --> SetKey
    Geneset --> FindDiff1
    MapDict --> MapLoop
    
    SetKey --> FindDiff1
    FindDiff1 --> Print1
    Print1 --> StoreNames
    StoreNames --> MapLoop
    MapLoop --> FindDiff2
    FindDiff2 --> Print2
    Print2 --> UpdateVarNames
    
    UpdateVarNames --> MappedAdata
    FindDiff2 --> UnmappedGenes
```

Sources: [tutorials/process.ipynb:57-78](), [tutorials/process.ipynb:96-124]()

## Reference Data Structure

### Core Reference Files

The gene mapping process relies on three primary reference data sources:

| File | Purpose | Key Contents |
|------|---------|--------------|
| `gene_info.csv` | CellFM gene reference database | HGNC symbols, biotype, gene length, exon data, expression frequency |
| `updated_hgcn.tsv` | Official HGNC nomenclature | Approved symbols, aliases, previous symbols, Ensembl IDs |
| `genemap.csv` | Gene index mapping | Gene name to numerical index mapping for model processing |

### gene_info.csv Structure

The `gene_info.csv` file contains comprehensive information about each gene in the CellFM reference set:

| Column | Description |
|--------|-------------|
| `HGNC_gene` | Official HGNC gene symbol (index) |
| `h5_sample_frequency` | Frequency of gene appearance in training datasets |
| `biotype` | Gene type (e.g., "gene with protein product", "RNA, long non-coding") |
| `gene_length` | Total gene length in base pairs |
| `exon_count` | Number of exons |
| `exon_length_total` | Total length of all exons |
| `unique_exon_count` | Number of unique exons |
| `unique_exon_length_total` | Total length of unique exons |
| `feature` | Gene feature type (e.g., "protein coding", "lncRNA") |

### HGNC Reference Data

The `updated_hgcn.tsv` file provides official HGNC nomenclature data:

- **Approved symbols**: Current official gene names
- **Alias symbols**: Alternative names (separated by ", ")
- **Previous symbols**: Historical names (separated by ", ")
- **Status**: Gene approval status (filtered to "Approved" only)
- **Ensembl gene ID**: Cross-reference to Ensembl database
- **Locus type**: Genetic element classification

### Gene Index Mapping

The `genemap` dictionary and `genemap.csv` provide numerical indices for genes:
- Maps each gene name to a unique integer index starting from 1
- Enables efficient processing in the neural network model
- Created using: `genemap = {j:i+1 for i,j in enumerate(gene_info.index)}`

Sources: [tutorials/process.ipynb:57-60](), [csv/gene_info.csv:1-10](), [csv/updated_hgcn.tsv:1-10](), [csv/genemap.csv:1-10]()

## Implementation Details

### Key Data Structures

The system creates several key data structures for gene mapping and reference management:

| Structure | Type | Purpose | Creation |
|-----------|------|---------|----------|
| `geneset` | pandas Index | Set of all standardized gene names | `gene_info.index` |
| `genemap` | dict | Gene name to numerical index mapping | `{j:i+1 for i,j in enumerate(geneset)}` |
| `map_dict` | dict | Alternative names to standard names | Built from HGNC aliases and previous symbols |
| `gene_info` | pandas DataFrame | Comprehensive gene reference data | Loaded from `gene_info.csv` |
| `hgcn` | pandas DataFrame | HGNC nomenclature data | Loaded and filtered from `updated_hgcn.tsv` |

### map_dict Construction Process

```mermaid
flowchart TD
    subgraph "HGNC Data Processing"
        LoadHgnc["hgcn = pd.read_csv('updated_hgcn.tsv')"]
        FilterStatus["hgcn = hgcn[hgcn['Status']=='Approved']"]
        InitDict["map_dict = {}"]
        GetAlias["alias = hgcn['Alias symbols']"]
        GetPrev["prev = hgcn['Previous symbols']"]
    end

    subgraph "Alias Processing Loop"
        LoopAlias["for i in hgcn.index:"]
        CheckAliasNan["if alias.loc[i] is not np.nan:"]
        SplitAlias["for j in alias.loc[i].split(', '):"]
        CheckAliasNotInIndex["if j not in hgcn.index:"]
        AddAliasMapping["map_dict[j] = i"]
    end

    subgraph "Previous Symbols Processing Loop"
        LoopPrev["for i in hgcn.index:"]
        CheckPrevNan["if prev.loc[i] is not np.nan:"]
        SplitPrev["for j in prev.loc[i].split(', '):"]
        CheckPrevNotInIndex["if j not in hgcn.index:"]
        AddPrevMapping["map_dict[j] = i"]
    end

    LoadHgnc --> FilterStatus
    FilterStatus --> InitDict
    InitDict --> GetAlias
    GetAlias --> GetPrev
    
    GetAlias --> LoopAlias
    LoopAlias --> CheckAliasNan
    CheckAliasNan --> SplitAlias
    SplitAlias --> CheckAliasNotInIndex
    CheckAliasNotInIndex --> AddAliasMapping
    
    GetPrev --> LoopPrev
    LoopPrev --> CheckPrevNan
    CheckPrevNan --> SplitPrev
    SplitPrev --> CheckPrevNotInIndex
    CheckPrevNotInIndex --> AddPrevMapping
```

Sources: [tutorials/process.ipynb:62-78]()

### The `map_gene` Function

The core functionality is implemented in the `map_gene` function, which standardizes gene names in AnnData objects:

#### Function Signature
```python
def map_gene(adata, geneset, map_dict, key=None):
```

#### Parameters

| Parameter | Type | Description |
|-----------|------|-------------|
| `adata` | AnnData | The single-cell dataset in AnnData format |
| `geneset` | pandas Index | Reference set of standardized gene names from `gene_info.index` |
| `map_dict` | dict | Dictionary mapping alternative names to standard names |
| `key` | str, optional | Column in `adata.var` containing gene names (defaults to `'gene'`) |

#### Function Workflow

1. **Initialize gene key**: If `key=None`, sets `adata.var['gene'] = adata.var_names`
2. **Convert to string**: `adata.var[key] = adata.var[key].astype(str)`
3. **Find unmapped genes**: `diff = np.setdiff1d(adata.var[key], geneset)`
4. **Store original names**: Creates `old_name`, `new_name`, and `origin` columns
5. **Apply mapping**: Uses `map_dict.get(i)` to find standard names for unmapped genes
6. **Update gene names**: Sets `adata.var_names = adata.var['new_name']`
7. **Report results**: Prints unmapped gene counts before and after mapping

#### Return Value

Returns a numpy array containing genes that couldn't be mapped to the reference set after applying the mapping dictionary.

#### AnnData Transformations

| Column | Content | Purpose |
|--------|---------|---------|
| `adata.var['origin']` | Original `adata.var_names` | Preserve original identifiers |
| `adata.var['old_name']` | Pre-mapping gene names | Track input names |
| `adata.var['new_name']` | Post-mapping gene names | Store standardized names |
| `adata.var_names` | Updated to `new_name` | Current gene identifiers |

Sources: [tutorials/process.ipynb:96-124]()

## Implementation Example

### Complete Reference Data Setup

The following example demonstrates the complete workflow for setting up reference data and applying gene mapping:

```python
# Load gene reference data
gene_info = pd.read_csv('../csv/gene_info.csv', header=0, index_col=0)
geneset = gene_info.index
genemap = {j:i+1 for i,j in enumerate(gene_info.index)}

# Load HGNC nomenclature data
hgcn = pd.read_csv('../csv/updated_hgcn.tsv', index_col=1, header=0, sep='\t')
hgcn = hgcn[hgcn['Status']=='Approved']

# Build mapping dictionary from aliases
map_dict = {}
alias = hgcn['Alias symbols']
prev = hgcn['Previous symbols']

# Process alias symbols
for i in hgcn.index:
    if alias.loc[i] is not np.nan:
        for j in alias.loc[i].split(', '):
            if j not in hgcn.index:
                map_dict[j] = i

# Process previous symbols
for i in hgcn.index:
    if prev.loc[i] is not np.nan:
        for j in prev.loc[i].split(', '):
            if j not in hgcn.index:
                map_dict[j] = i
```

### Dataset Processing

```python
# Load single-cell dataset
adata = sc.read_h5ad('Pancrm.h5ad')
adata.X = csr(adata.X)

# Apply filtering
sc.pp.filter_cells(adata, min_genes=1)
sc.pp.filter_genes(adata, min_cells=1)

# Apply gene mapping
diff = map_gene(adata, geneset, map_dict, key=None)
adata.var_names = adata.var['new_name']
```

### Expected Output

The `map_gene` function prints two numbers:
- First: Number of unmapped genes before applying the mapping dictionary
- Second: Number of unmapped genes after applying the mapping dictionary

Example output:
```
(1017,)  # Genes not in reference before mapping
(273,)   # Genes still unmapped after applying aliases/previous names
```

This indicates that 744 genes (1017 - 273) were successfully mapped using the alias and previous symbol mappings.

Sources: [tutorials/process.ipynb:57-78](), [tutorials/process.ipynb:196-277](), [tutorials/process.ipynb:267-272]()

## Integration with CellFM Pipeline

Gene mapping is a crucial step in the data processing pipeline that comes after initial filtering and before data splitting for model training.

```mermaid
flowchart LR
    subgraph "CellFM Data Processing Pipeline"
        direction LR
        RawData["Raw scRNA-seq\nData (h5/h5ad)"] --> Filter["Filter Cells\nand Genes"]
        Filter --> GeneMap["Gene Mapping\n(map_gene)"]
        GeneMap --> Split["Data Splitting\n(train_split)"]
        Split --> Prepare["Data Preparation\nfor Training"]
    end
    
    classDef process fill:#f9f9f9,stroke:#333,stroke-width:1px;
    classDef data fill:#f9f9f9,stroke:#333,stroke-width:1px;
    
    class RawData data;
    class Filter,GeneMap,Split,Prepare process;
```

### Data Transformation

During gene mapping, the AnnData object undergoes the following transformations:

1. Original gene names are preserved in `adata.var['origin']`
2. Pre-mapping names are stored in `adata.var['old_name']`
3. Post-mapping names are stored in `adata.var['new_name']`
4. The `adata.var_names` attribute is updated to use the mapped names

This approach ensures traceability while standardizing the gene identifiers for downstream analysis.

Sources: [tutorials/process.ipynb:103-124]()

## Performance Considerations

The gene mapping process outputs information about unmapped genes at two points:

1. After initially identifying non-matching genes (first `print(diff.shape)`)
2. After attempting to map non-standard names (second `print(diff.shape)`)

The difference between these numbers indicates how many genes were successfully mapped using the alternative name dictionary. A large number of unmapped genes after the process may indicate:

- The dataset uses a different naming convention not covered by the reference
- The dataset contains novel genes not in the reference
- There might be issues with the dataset format or quality

For optimal performance, it's recommended to check the unmapped gene report and consider updating the reference data if needed.

Sources: [tutorials/process.ipynb:103-124]()

## Relationship to Other Components

Gene mapping is an essential preprocessing step that enables other CellFM capabilities:

- **Data Preprocessing**: Gene mapping is integrated into the preprocessing pipeline after basic filtering
- **Model Training**: The standardized gene names ensure consistent input features for the foundation model
- **Cross-Dataset Analysis**: Common gene identifiers allow knowledge transfer across different datasets

For information about other data preprocessing steps, see [Preprocessing Pipeline](#3.2).

Sources: [tutorials/process.ipynb:247-249]()

---