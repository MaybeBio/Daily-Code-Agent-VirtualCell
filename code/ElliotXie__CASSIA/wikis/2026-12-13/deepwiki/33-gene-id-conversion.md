# Gene ID Conversion

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/R/data.R](CASSIA_R/R/data.R)
- [CASSIA_R/R/model_settings.R](CASSIA_R/R/model_settings.R)
- [CASSIA_R/inst/python/CASSIA/__init__.py](CASSIA_R/inst/python/CASSIA/__init__.py)
- [CASSIA_python/CASSIA.egg-info/PKG-INFO](CASSIA_python/CASSIA.egg-info/PKG-INFO)
- [CASSIA_python/CASSIA.egg-info/SOURCES.txt](CASSIA_python/CASSIA.egg-info/SOURCES.txt)
- [CASSIA_python/CASSIA.egg-info/requires.txt](CASSIA_python/CASSIA.egg-info/requires.txt)
- [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py)
- [CASSIA_python/setup.py](CASSIA_python/setup.py)
- [Test/156_input_validation/test_ensembl_markers.csv](Test/156_input_validation/test_ensembl_markers.csv)
- [Test/156_input_validation/test_entrez_markers.csv](Test/156_input_validation/test_entrez_markers.csv)
- [Test/156_input_validation/test_symbol_markers.csv](Test/156_input_validation/test_symbol_markers.csv)
- [docs/cassia_javascript/cassia-web/app/layout.tsx](docs/cassia_javascript/cassia-web/app/layout.tsx)
- [docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts](docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts)

</details>



This page documents CASSIA's automatic gene ID conversion system, which translates non-standard gene identifiers (Ensembl IDs, Entrez IDs) into human-readable gene symbols before annotation. This preprocessing step ensures that Large Language Models receive standardized gene nomenclature for optimal cell type identification.

For information about the overall input data format requirements, see [Input Data Formats](#10.1). For details on how gene conversion fits into the complete analysis pipeline, see [Analysis Workflows](#7).

---

## Overview

Single-cell RNA-seq analysis tools often output marker gene lists using database-specific identifiers rather than standard gene symbols. CASSIA's gene ID conversion system automatically detects and translates:

- **Ensembl IDs** (e.g., `ENSG00000167286`) → Gene symbols (e.g., `CD3D`)
- **Entrez IDs** (e.g., `915`) → Gene symbols (e.g., `CD3D`)
- **Mixed formats** → Standardized gene symbols

The conversion system is powered by the `mygene` Python package, which queries the MyGene.info API for ID mapping.

**Key capabilities:**
- Automatic detection of non-symbol gene identifiers
- Batch conversion with intelligent error handling
- Preservation of original data structure
- Configurable via the `auto_convert_ids` parameter
- Falls back gracefully when conversion is unavailable or fails

Sources: [CASSIA_python/CASSIA/__init__.py:96-103](), [CASSIA_python/setup.py:19]()

---

## Gene ID Format Detection and Conversion Flow

```mermaid
flowchart TD
    Input["Input Marker DataFrame<br/>(gene column)"]
    
    Detect{"detect_id_format()<br/>Analyze gene identifiers"}
    
    Ensembl["Ensembl ID Pattern<br/>ENSG/ENSMUSG + digits"]
    Entrez["Entrez ID Pattern<br/>Pure numeric IDs"]
    Symbol["Gene Symbol Pattern<br/>Alphabetic names"]
    
    CheckMyGene{"is_mygene_available()"}
    
    ConvertEnsembl["convert_gene_ids()<br/>scopes=['ensembl.gene']<br/>species parameter"]
    ConvertEntrez["convert_gene_ids()<br/>scopes=['entrezgene']<br/>species parameter"]
    
    MyGeneAPI["MyGene.info API<br/>mygene.MyGeneInfo()"]
    
    ParseResults["parse_conversion_results()<br/>Extract symbol from query result"]
    
    UpdateDF["convert_dataframe_gene_ids()<br/>Replace gene column with symbols"]
    
    Warnings["Log warnings for<br/>unconverted IDs"]
    
    Output["Standardized DataFrame<br/>with gene symbols"]
    
    SkipConversion["Skip conversion<br/>Use original IDs"]
    
    Input --> Detect
    
    Detect --> Ensembl
    Detect --> Entrez
    Detect --> Symbol
    
    Ensembl --> CheckMyGene
    Entrez --> CheckMyGene
    Symbol --> Output
    
    CheckMyGene -->|Available| ConvertEnsembl
    CheckMyGene -->|Available| ConvertEntrez
    CheckMyGene -->|Not Available| SkipConversion
    
    ConvertEnsembl --> MyGeneAPI
    ConvertEntrez --> MyGeneAPI
    
    MyGeneAPI --> ParseResults
    
    ParseResults --> UpdateDF
    
    UpdateDF --> Warnings
    
    Warnings --> Output
    SkipConversion --> Output
```

**Diagram: Gene ID conversion detection and processing pipeline**

The system first analyzes the `gene` column to detect the ID format. For Ensembl or Entrez IDs, it checks if `mygene` is available, then performs batch conversion via the MyGene.info API. Failed conversions are logged but do not halt analysis.

Sources: [CASSIA_python/CASSIA/core/gene_id_converter.py]()

---

## Supported Gene Identifier Formats

CASSIA recognizes and converts three primary gene identifier types:

| Format | Pattern | Example | Species Support |
|--------|---------|---------|-----------------|
| **Ensembl Gene ID** | `ENS[species]G[0-9]+` | `ENSG00000167286` (human)<br/>`ENSMUSG00000028639` (mouse) | Human, Mouse, Other model organisms |
| **Entrez Gene ID** | Numeric only | `915`, `3569`, `22914` | Multi-species (requires `species` parameter) |
| **Gene Symbol** | Alphabetic with optional digits/hyphens | `CD3D`, `IL7R`, `HLA-DRA` | No conversion needed |

**Mixed format handling:** If a dataset contains a mix of ID types (e.g., some symbols, some Ensembl IDs), only the non-symbol entries are converted, preserving existing gene symbols.

**Case sensitivity:** Gene symbols are case-sensitive. The converter preserves the case returned by MyGene.info, which typically follows HGNC (human) or MGI (mouse) conventions.

Sources: [Test/156_input_validation/test_ensembl_markers.csv:1-27](), [Test/156_input_validation/test_entrez_markers.csv:1-27](), [Test/156_input_validation/test_symbol_markers.csv:1-27]()

---

## Integration with Analysis Pipeline

Gene ID conversion occurs during the preprocessing stage, before marker data reaches any LLM agent:

```mermaid
flowchart LR
    subgraph "Data Input"
        RawMarkers["Raw Marker DataFrame<br/>FindAllMarkers/rank_genes_groups output"]
    end
    
    subgraph "Preprocessing Stage"
        ValidateDF["validate_marker_dataframe()"]
        CheckAutoConvert{"auto_convert_ids<br/>parameter"}
        ConvertIDs["convert_dataframe_gene_ids()"]
        Filtering["Additional preprocessing<br/>• Ranking<br/>• Filtering<br/>• Splitting"]
    end
    
    subgraph "Agent Processing"
        AnnotationAgent["Annotation Agent<br/>Receives standardized<br/>gene symbols"]
    end
    
    RawMarkers --> ValidateDF
    ValidateDF --> CheckAutoConvert
    
    CheckAutoConvert -->|True| ConvertIDs
    CheckAutoConvert -->|False| Filtering
    
    ConvertIDs --> Filtering
    Filtering --> AnnotationAgent
```

**Diagram: Gene ID conversion in the CASSIA preprocessing pipeline**

The conversion happens early in the workflow, ensuring all downstream agents work with standardized gene nomenclature. This is crucial because:

1. **LLM comprehension:** Models are trained on scientific literature that uses standard gene symbols
2. **Validation consistency:** The Validation Agent checks marker-celltype consistency using literature knowledge
3. **Reference retrieval:** The Reference Agent searches literature using gene symbols
4. **Report clarity:** HTML reports display human-readable gene names

Sources: [CASSIA_python/CASSIA/core/validation.py](), Diagram 2 from system architecture overview

---

## The mygene Package Integration

CASSIA uses the `mygene` Python package as its ID conversion engine. This package provides a Python interface to the MyGene.info API, a comprehensive gene annotation service.

**Installation:**
```
pip install mygene>=3.2.0
```

The `mygene` package is listed as a core dependency in CASSIA's installation requirements, so it is automatically installed with `pip install CASSIA`.

**API query structure:**

```mermaid
graph TB
    subgraph "Python Environment"
        CASSIAConverter["convert_gene_ids()<br/>Function call"]
        MyGeneClient["mygene.MyGeneInfo()<br/>Client instance"]
    end
    
    subgraph "MyGene.info Service"
        API["MyGene.info REST API<br/>https://mygene.info/v3"]
        Database["Gene annotation database<br/>• NCBI Gene<br/>• Ensembl<br/>• UniProt<br/>• HGNC/MGI"]
    end
    
    CASSIAConverter -->|"querymany(ids, scopes, species)"| MyGeneClient
    MyGeneClient -->|HTTP POST request| API
    API -->|Query database| Database
    Database -->|Return results| API
    API -->|JSON response| MyGeneClient
    MyGeneClient -->|Parsed results| CASSIAConverter
```

**Diagram: mygene package integration architecture**

**Query parameters:**
- `ids`: List of gene identifiers to convert
- `scopes`: Search scope (`'ensembl.gene'` or `'entrezgene'`)
- `species`: Target species (e.g., `'human'`, `'mouse'`, `'rat'`)
- `fields`: Requested fields (CASSIA requests `'symbol'`)

**Batch processing:** `mygene` supports batch queries of up to 1000 IDs per request. CASSIA automatically chunks larger marker lists to stay within this limit.

Sources: [CASSIA_python/setup.py:19](), [CASSIA_python/CASSIA/core/gene_id_converter.py]()

---

## Core Functions

### is_mygene_available()

Checks if the `mygene` package is installed and functional.

**Signature:**
```python
def is_mygene_available() -> bool
```

**Returns:** `True` if `mygene` can be imported, `False` otherwise.

**Usage in CASSIA:** This function is called before attempting any conversion to provide graceful degradation. If `mygene` is unavailable, CASSIA logs a warning and proceeds with the original gene identifiers.

**Example:**
```python
from CASSIA import is_mygene_available

if is_mygene_available():
    print("Gene ID conversion available")
else:
    print("mygene not installed - using original IDs")
```

Sources: [CASSIA_python/CASSIA/__init__.py:99-103]()

---

### convert_gene_ids()

Converts a list of gene identifiers from one format to gene symbols.

**Signature:**
```python
def convert_gene_ids(
    gene_ids: List[str],
    from_type: str,
    species: str = "human"
) -> Dict[str, str]
```

**Parameters:**
- `gene_ids`: List of gene identifiers to convert
- `from_type`: Source ID type (`'ensembl'` or `'entrez'`)
- `species`: Target species (`'human'`, `'mouse'`, etc.)

**Returns:** Dictionary mapping original IDs to gene symbols. IDs that fail conversion are not included in the result.

**Example:**
```python
from CASSIA import convert_gene_ids

ensembl_ids = ['ENSG00000167286', 'ENSG00000198851', 'ENSG00000110448']
mapping = convert_gene_ids(ensembl_ids, from_type='ensembl', species='human')
# Returns: {'ENSG00000167286': 'CD3D', 'ENSG00000198851': 'CD3E', ...}

entrez_ids = ['915', '916', '920']
mapping = convert_gene_ids(entrez_ids, from_type='entrez', species='human')
# Returns: {'915': 'CD3D', '916': 'CD3E', '920': 'CD4'}
```

**Error handling:** Failed conversions (no match found, network errors) are silently skipped. The function returns only successful mappings, allowing analysis to continue with partial conversion.

Sources: [CASSIA_python/CASSIA/__init__.py:99-103]()

---

### convert_dataframe_gene_ids()

Converts gene IDs in a marker DataFrame's `gene` column to gene symbols.

**Signature:**
```python
def convert_dataframe_gene_ids(
    df: pd.DataFrame,
    species: str = "human",
    gene_column: str = "gene"
) -> pd.DataFrame
```

**Parameters:**
- `df`: Marker DataFrame with gene identifiers
- `species`: Target species for conversion
- `gene_column`: Name of the column containing gene IDs (default: `'gene'`)

**Returns:** Modified DataFrame with gene symbols in the `gene` column.

**Behavior:**
1. Detects the ID format in the `gene` column
2. If non-symbol IDs detected, calls `convert_gene_ids()`
3. Replaces original IDs with symbols where conversion succeeded
4. Logs warnings for unconverted IDs
5. Returns the modified DataFrame

**Example:**
```python
import pandas as pd
from CASSIA import convert_dataframe_gene_ids

# DataFrame with Ensembl IDs
markers = pd.DataFrame({
    'gene': ['ENSG00000167286', 'ENSG00000198851', 'ENSG00000110448'],
    'cluster': ['T cells', 'T cells', 'T cells'],
    'avg_log2FC': [2.5, 2.3, 2.1]
})

converted_markers = convert_dataframe_gene_ids(markers, species='human')
# Now markers['gene'] contains: ['CD3D', 'CD3E', 'CD4']
```

**In-place modification:** The function modifies the input DataFrame in place and also returns it for chaining.

Sources: [CASSIA_python/CASSIA/__init__.py:99-103]()

---

## Automatic Conversion via auto_convert_ids Parameter

All major CASSIA analysis functions support the `auto_convert_ids` parameter to control automatic gene ID conversion:

### Function Support Matrix

| Function | auto_convert_ids Parameter | Default Value |
|----------|----------------------------|---------------|
| `runCASSIA()` | ✓ | `True` |
| `runCASSIA_batch()` | ✓ | `True` |
| `runCASSIA_with_reference()` | ✓ | `True` |
| `runCASSIA_batch_with_reference()` | ✓ | `True` |
| `runCASSIA_pipeline()` | ✓ | `True` |
| `runCASSIA_score_batch()` | ✓ | `True` |
| `runCASSIA_annotationboost()` | ✓ | `True` |

### Behavior by Setting

**When `auto_convert_ids=True` (default):**
```python
from CASSIA import runCASSIA_batch

results = runCASSIA_batch(
    marker=markers_with_ensembl_ids,
    tissue="blood",
    species="human",
    auto_convert_ids=True  # Default behavior
)
# Gene IDs automatically converted before annotation
```

**When `auto_convert_ids=False`:**
```python
results = runCASSIA_batch(
    marker=markers_with_gene_symbols,
    tissue="blood",
    species="human",
    auto_convert_ids=False  # Skip conversion
)
# Original gene identifiers used as-is
```

**Use case for disabling:** Set `auto_convert_ids=False` when:
- Your markers already use standard gene symbols
- You want to preserve custom gene naming conventions
- You're working with non-standard organisms not supported by MyGene.info
- You want to avoid API calls for performance reasons

Sources: [CASSIA_python/CASSIA/engine/tools_function.py]()

---

## Conversion Process Details

### ID Format Detection Algorithm

CASSIA uses pattern matching to detect gene ID formats:

```mermaid
flowchart TD
    Start["Analyze gene column<br/>Sample first 100 entries"]
    
    CheckEnsembl{"Pattern match:<br/>^ENS[A-Z]*G[0-9]+"}
    CheckEntrez{"Pattern match:<br/>^[0-9]+$"}
    
    EnsemblDetect["Format: Ensembl<br/>Extract species prefix"]
    EntrezDetect["Format: Entrez<br/>Pure numeric"]
    SymbolDetect["Format: Gene Symbol<br/>Contains letters"]
    
    NoConversion["No conversion needed<br/>Already gene symbols"]
    
    Start --> CheckEnsembl
    CheckEnsembl -->|Matches| EnsemblDetect
    CheckEnsembl -->|No match| CheckEntrez
    
    CheckEntrez -->|Matches| EntrezDetect
    CheckEntrez -->|No match| SymbolDetect
    
    SymbolDetect --> NoConversion
    
    EnsemblDetect --> Convert["Proceed to conversion"]
    EntrezDetect --> Convert
```

**Diagram: Gene ID format detection logic**

**Pattern details:**
- **Ensembl:** Must start with `ENS`, optionally followed by species code (`H` for human, `MUS` for mouse), then `G`, then digits
- **Entrez:** Must be purely numeric (no letters or special characters)
- **Symbol:** Any identifier containing letters that doesn't match Ensembl pattern

**Species detection from Ensembl IDs:**
- `ENSG*` → Human (Homo sapiens)
- `ENSMUSG*` → Mouse (Mus musculus)
- `ENSRNOG*` → Rat (Rattus norvegicus)
- Generic `ENS*G*` → Uses provided `species` parameter

Sources: [CASSIA_python/CASSIA/core/gene_id_converter.py]()

---

### Batch Conversion and Error Handling

```mermaid
sequenceDiagram
    participant DF as "Input DataFrame"
    participant Conv as "convert_dataframe_gene_ids()"
    participant Batch as "Batch Processor"
    participant API as "MyGene.info API"
    participant Log as "Logger"
    
    DF->>Conv: DataFrame with IDs
    Conv->>Conv: Detect ID format
    Conv->>Batch: Split into chunks (max 1000/batch)
    
    loop For each chunk
        Batch->>API: querymany(ids, scopes, species)
        API-->>Batch: JSON results
        Batch->>Batch: Parse results
        
        alt Conversion successful
            Batch->>Conv: Add to mapping dict
        else Conversion failed
            Batch->>Log: Log warning for failed IDs
            Batch->>Conv: Keep original ID
        end
    end
    
    Conv->>Conv: Update DataFrame gene column
    Conv->>DF: Return modified DataFrame
    DF->>Log: Summary: X/Y converted
```

**Diagram: Batch conversion sequence with error handling**

**Error resilience strategies:**

1. **Partial conversion:** If only some IDs convert successfully, CASSIA uses the converted symbols and retains original IDs for failures
2. **Network errors:** API timeouts or connection failures are logged but don't halt analysis
3. **Missing `mygene`:** If package isn't installed, conversion is skipped entirely with a warning
4. **Invalid species:** If species is unrecognized, conversion falls back to no species filter

**Performance considerations:**
- API calls are batched to minimize network overhead
- Conversion happens once during preprocessing, not per-cluster
- Results can be cached if processing the same marker set multiple times

Sources: [CASSIA_python/CASSIA/core/gene_id_converter.py](), [CASSIA_python/CASSIA/core/logging_config.py]()

---

## Usage Examples

### Example 1: Batch Analysis with Ensembl IDs

```python
import pandas as pd
from CASSIA import runCASSIA_batch

# Load markers with Ensembl IDs
markers = pd.read_csv('ensembl_markers.csv')
# gene column contains: ENSG00000167286, ENSG00000198851, etc.

results = runCASSIA_batch(
    marker=markers,
    tissue="blood",
    species="human",
    output_file_name="batch_results",
    auto_convert_ids=True  # Automatically converts to CD3D, CD3E, etc.
)
```

### Example 2: Pipeline Mode with Entrez IDs

```python
from CASSIA import runCASSIA_pipeline

# Markers with Entrez gene IDs
entrez_markers = pd.read_csv('entrez_markers.csv')
# gene column contains: 915, 916, 920, etc.

runCASSIA_pipeline(
    marker=entrez_markers,
    tissue="brain",
    species="mouse",
    output_file_name="pipeline_results",
    auto_convert_ids=True,  # Converts to Cd3d, Cd3e, etc.
    max_workers=4
)
```

### Example 3: Manual Conversion Before Analysis

```python
from CASSIA import convert_dataframe_gene_ids, runCASSIA_batch

# Load markers
markers = pd.read_csv('mixed_id_markers.csv')

# Manually convert first (for logging/inspection)
converted_markers = convert_dataframe_gene_ids(
    markers,
    species="human"
)

# Check conversion results
print(f"Converted {len(converted_markers)} genes")
print(converted_markers['gene'].head())

# Run analysis with pre-converted data
results = runCASSIA_batch(
    marker=converted_markers,
    tissue="lung",
    species="human",
    auto_convert_ids=False  # Already converted
)
```

### Example 4: R Package Usage

```r
library(CASSIA)

# Load markers with Ensembl IDs
markers <- read.csv("ensembl_markers.csv")

# Run batch analysis with auto-conversion
results <- runCASSIA_batch(
  marker = markers,
  tissue = "blood",
  species = "human",
  output_file_name = "batch_results",
  auto_convert_ids = TRUE  # Default in R package
)

# Or manually convert
converted_markers <- py_cassia$convert_dataframe_gene_ids(
  df = markers,
  species = "human"
)
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py](), [CASSIA_R/inst/python/CASSIA/__init__.py:99-103]()

---

## Species Support

CASSIA's gene ID conversion supports multiple species through the `species` parameter:

| Species | Common Name | Parameter Value | Ensembl Prefix | Example Symbol |
|---------|-------------|-----------------|----------------|----------------|
| Homo sapiens | Human | `"human"` | `ENSG` | CD3D |
| Mus musculus | Mouse | `"mouse"` | `ENSMUSG` | Cd3d |
| Rattus norvegicus | Rat | `"rat"` | `ENSRNOG` | Cd3d |
| Danio rerio | Zebrafish | `"zebrafish"` | `ENSDARG` | cd3d |
| Drosophila melanogaster | Fruit fly | `"fruitfly"` | `FBGN` | (varies) |
| Caenorhabditis elegans | C. elegans | `"worm"` | `WBGene` | (varies) |

**Extended species support:** Any species supported by MyGene.info can be used. The `species` parameter is passed directly to the MyGene.info API.

**Case sensitivity:** Gene symbol casing follows the conventions of each species' nomenclature committee:
- Human: UPPERCASE (HGNC convention)
- Mouse: Sentence case (MGI convention)
- Rat: Sentence case (RGD convention)

**Cross-species homology:** The conversion system does not perform homology mapping. If analyzing mouse data but wanting human gene names, you must use a separate homology conversion tool before using CASSIA.

Sources: [CASSIA_python/CASSIA/core/gene_id_converter.py]()

---

## Troubleshooting

### Conversion Warnings and Errors

**Warning: "mygene package not available"**
- **Cause:** `mygene` is not installed
- **Solution:** `pip install mygene>=3.2.0`
- **Fallback:** Analysis continues with original IDs

**Warning: "Failed to convert X gene IDs"**
- **Cause:** Some IDs couldn't be mapped to symbols
- **Possible reasons:**
  - Obsolete gene IDs
  - Species mismatch
  - Non-coding RNA or pseudogene IDs not in symbol nomenclature
- **Impact:** Analysis proceeds with original IDs for failed conversions

**Error: "Network timeout connecting to MyGene.info"**
- **Cause:** Network connectivity issues or API downtime
- **Solution:** 
  - Check internet connection
  - Retry after a few minutes
  - If persistent, set `auto_convert_ids=False` and use pre-converted data

**Warning: "Ambiguous gene ID format detected"**
- **Cause:** Mixed ID types in gene column (e.g., some Ensembl, some symbols)
- **Behavior:** System attempts to convert only the non-symbol IDs
- **Recommendation:** Standardize input data to one ID type for consistency

### Performance Optimization

**Large marker datasets (>10,000 genes):**
- Conversion may take 30-60 seconds due to API batch limits
- Consider pre-converting and caching results if running multiple analyses
- Example caching strategy:
  ```python
  from CASSIA import convert_dataframe_gene_ids
  
  # Convert once
  converted = convert_dataframe_gene_ids(large_markers, species="human")
  
  # Save for reuse
  converted.to_csv("converted_markers.csv", index=False)
  
  # Use in multiple analyses
  results1 = runCASSIA_batch(marker=converted, auto_convert_ids=False, ...)
  results2 = runCASSIA_pipeline(marker=converted, auto_convert_ids=False, ...)
  ```

**Offline analysis:**
- If internet access is unavailable, set `auto_convert_ids=False`
- Pre-convert data on a machine with internet access
- Transfer converted files to offline environment

### Validation After Conversion

To verify conversion results before running full analysis:

```python
import pandas as pd
from CASSIA import convert_dataframe_gene_ids

# Load markers
markers = pd.read_csv('ensembl_markers.csv')
print(f"Original genes: {markers['gene'].head()}")

# Convert
converted = convert_dataframe_gene_ids(markers, species="human")
print(f"Converted genes: {converted['gene'].head()}")

# Check for unconverted IDs
unconverted = converted[converted['gene'].str.startswith('ENS')]
if len(unconverted) > 0:
    print(f"Warning: {len(unconverted)} genes not converted:")
    print(unconverted['gene'].unique())
```

Sources: [CASSIA_python/CASSIA/core/gene_id_converter.py](), [CASSIA_python/CASSIA/core/logging_config.py]()

---

## Integration with Validation System

The gene ID conversion interacts with CASSIA's input validation system:

```mermaid
flowchart TD
    Input["Input marker DataFrame"]
    
    ValidateStructure["validate_marker_dataframe()<br/>Check required columns:<br/>• gene<br/>• cluster"]
    
    ValidateGenes{"validate_marker_list()<br/>Check gene column"}
    
    CheckIDs{"Gene ID format"}
    
    AutoConvert{"auto_convert_ids<br/>parameter"}
    
    ConvertIDs["convert_dataframe_gene_ids()<br/>Translate to symbols"]
    
    ValidateSymbols["validate_marker_list()<br/>Re-check after conversion"]
    
    PassValidation["Pass to annotation"]
    
    RaiseError["MarkerValidationError:<br/>Invalid gene identifiers"]
    
    Input --> ValidateStructure
    ValidateStructure --> ValidateGenes
    
    ValidateGenes -->|Valid| CheckIDs
    ValidateGenes -->|Invalid| RaiseError
    
    CheckIDs -->|Non-symbol IDs| AutoConvert
    CheckIDs -->|Gene symbols| PassValidation
    
    AutoConvert -->|True| ConvertIDs
    AutoConvert -->|False| PassValidation
    
    ConvertIDs --> ValidateSymbols
    
    ValidateSymbols -->|Valid| PassValidation
    ValidateSymbols -->|Invalid| RaiseError
```

**Diagram: Integration of gene ID conversion with validation pipeline**

**Validation sequence:**
1. **Structure validation:** Checks for required columns (`gene`, `cluster`)
2. **Gene format detection:** Identifies ID type
3. **Conditional conversion:** If `auto_convert_ids=True` and non-symbols detected
4. **Post-conversion validation:** Ensures converted symbols are valid
5. **Error handling:** Raises `MarkerValidationError` if critical issues found

**Validation rules:**
- Gene column must not be empty
- Gene identifiers must not contain null values
- After conversion, at least 50% of genes should have valid symbols
- If conversion fails for >50% of genes, a warning is logged but analysis proceeds

Sources: [CASSIA_python/CASSIA/core/validation.py](), [CASSIA_python/CASSIA/core/exceptions.py:69-78]()

---