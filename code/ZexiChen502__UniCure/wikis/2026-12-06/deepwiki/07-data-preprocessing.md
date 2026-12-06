# Data Preprocessing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [preprocessing.py](preprocessing.py)

</details>



## Purpose and Scope

This document covers the data preprocessing pipeline in UniCure, which transforms raw biological and chemical data into model-ready embeddings and representations. The preprocessing system handles multiple datasets (LINCS, SciPlex, Tahoe) and generates cell sentences, ESM2 embeddings, and prepares data loaders for training and evaluation.

For information about the data loading infrastructure that consumes these preprocessed outputs, see [Data Loading](#4.2.1). For details about the overall data processing pipeline architecture, see [Data Processing Pipeline](#4.2).

## Preprocessing Pipeline Overview

The UniCure preprocessing system follows a multi-stage approach that transforms raw gene expression data into structured representations suitable for the multimodal foundation model.

```mermaid
flowchart TD
    RawData["Raw Gene Expression Data<br/>(Parquet files)"]
    ESM2["generate_esm2_emb()<br/>ESM2 Embedding Generation"]
    CellSent["sample_cell_sentences()<br/>Cell Sentence Creation"]
    DataValidation["Data Validation<br/>& Filtering"]
    DataLoaders["Dataset-specific<br/>Preprocessing Functions"]
    
    RawData --> ESM2
    ESM2 --> CellSent
    CellSent --> DataValidation
    DataValidation --> DataLoaders
    
    subgraph "Dataset Functions"
        LINCS["lincs_step2_preprocessing()"]
        SciPlex3["sciplex3_preprocessing()"]
        SciPlex4["sciplex4_preprocessing()"]
        Tahoe["tahoe_preprocessing()"]
    end
    
    DataLoaders --> LINCS
    DataLoaders --> SciPlex3
    DataLoaders --> SciPlex4
    DataLoaders --> Tahoe
    
    subgraph "Outputs"
        TrainLoader["train_loader"]
        ValLoader["val_loader"]
        TestLoader["test_loader"]
    end
    
    LINCS --> TrainLoader
    SciPlex3 --> ValLoader
    Tahoe --> TestLoader
```

Sources: [preprocessing.py:1-752]()

## Cell Sentence Generation

The core preprocessing algorithm converts gene expression profiles into structured "cell sentences" that can be processed by transformer models. This process involves weighted gene sampling, chromosomal ordering, and sequence tokenization.

### Cell Sentence Algorithm

```mermaid
flowchart TD
    GeneExpr["Gene Expression Vector<br/>(counts)"]
    Weights["Expression Weights<br/>(normalized)"]
    GeneSample["Weighted Gene Sampling<br/>(1024 genes)"]
    ChromSort["Chromosomal Sorting<br/>(by chromosome & position)"]
    TokenSeq["Token Sequence Generation<br/>(1536 tokens max)"]
    CellMask["Attention Mask Creation"]
    
    GeneExpr --> Weights
    Weights --> GeneSample
    GeneSample --> ChromSort
    ChromSort --> TokenSeq
    TokenSeq --> CellMask
    
    subgraph "Token Structure"
        CLS["CLS Token (position 0)"]
        ChromOpen["Chromosome Open Token"]
        GeneTokens["Gene Tokens (ordered by position)"]
        ChromClose["Chromosome Close Token"]
        PAD["Padding Tokens"]
    end
    
    TokenSeq --> CLS
    TokenSeq --> ChromOpen
    TokenSeq --> GeneTokens
    TokenSeq --> ChromClose
    TokenSeq --> PAD
```

The `sample_cell_sentences` function implements this algorithm through several key steps:

| Step | Function | Purpose |
|------|----------|---------|
| Weight Normalization | [preprocessing.py:49-54]() | Normalize expression values to probabilities |
| Gene Sampling | [preprocessing.py:58-61]() | Sample 1024 genes weighted by expression |
| Chromosomal Ordering | [preprocessing.py:63-66]() | Sort genes by chromosome and genomic position |
| Sequence Construction | [preprocessing.py:72-95]() | Build token sequence with chromosome structure |
| Mask Generation | [preprocessing.py:99-103]() | Create attention masks for variable length sequences |

Sources: [preprocessing.py:25-111]()

## ESM2 Embedding Generation

The `generate_esm2_emb` function processes control datasets to generate protein embeddings using the ESM2 model. This function handles gene name mapping, protein embedding lookup, and chromosomal position assignment.

```mermaid
flowchart LR
    ControlData["Control Dataset<br/>(parquet file)"]
    GeneMapping["Gene Name Mapping<br/>(gene_mapping dict)"]
    ProteinLookup["Protein Embedding Lookup<br/>(ESM2 embeddings)"]
    ChromMapping["Chromosomal Position Mapping<br/>(species_chrom.csv)"]
    CellSentences["process_data_to_df()<br/>Cell Sentence Generation"]
    OutputParquet["ESM2 Embedding File<br/>(parquet format)"]
    
    ControlData --> GeneMapping
    GeneMapping --> ProteinLookup
    ProteinLookup --> ChromMapping
    ChromMapping --> CellSentences
    CellSentences --> OutputParquet
    
    subgraph "Gene Mapping Examples"
        AARS["AARS → AARS1"]
        EPRS["EPRS → EPRS1"]
        HIST["HIST2H2BE → H2BC21"]
    end
    
    GeneMapping --> AARS
    GeneMapping --> EPRS
    GeneMapping --> HIST
```

The function supports multiple datasets through the `dataset_name` parameter and applies dataset-specific column indexing:

| Dataset | Column Start | Cell Column | Weighting Strategy |
|---------|--------------|-------------|-------------------|
| lincs | 4 | new_cid | Raw expression normalization |
| sciplex | 3 | cell | Log1p transformation |
| tahoe | 5 | cell_name | Raw expression normalization |

Sources: [preprocessing.py:181-250](), [preprocessing.py:252-273]()

## Dataset-Specific Preprocessing Functions

Each dataset requires specialized preprocessing to handle different experimental designs, file formats, and data structures.

### LINCS Dataset Processing

The LINCS preprocessing functions handle large-scale perturbation data with multiple cell types and drug treatments:

```mermaid
flowchart TD
    LincsData["LINCS Parquet Files"]
    DataGrouping["Data Grouping<br/>(new_cid, cmap_name, pert_idose)"]
    EmbeddingValidation["Embedding Validation<br/>(UCE + Unimol)"]
    DataSplitting["data_pairs_split()<br/>(train/val/test)"]
    DatasetCreation["CellDrugDataset Creation"]
    
    LincsData --> DataGrouping
    DataGrouping --> EmbeddingValidation
    EmbeddingValidation --> DataSplitting
    DataSplitting --> DatasetCreation
    
    subgraph "LINCS Functions"
        Step2["lincs_step2_preprocessing()"]
        Benchmark["lincs_benchmark_preprocessing()"]
        Test["lincs_test_preprocessing()"]
        TestBench["lincs_test_benchmark_preprocessing()"]
    end
    
    DatasetCreation --> Step2
    DatasetCreation --> Benchmark
    DatasetCreation --> Test
    DatasetCreation --> TestBench
```

Sources: [preprocessing.py:275-321](), [preprocessing.py:323-369](), [preprocessing.py:372-418](), [preprocessing.py:421-469]()

### SciPlex Dataset Processing

SciPlex datasets handle both single-drug (SciPlex3) and combination-drug (SciPlex4) perturbation experiments:

```mermaid
flowchart TD
    SciPlexData["SciPlex Parquet Files"]
    DrugReplacement["Drug Name Replacement<br/>(CTRL → control)"]
    EmbeddingCheck["Embedding Availability Check"]
    DatasetSplit["Dataset Splitting"]
    
    SciPlexData --> DrugReplacement
    DrugReplacement --> EmbeddingCheck
    EmbeddingCheck --> DatasetSplit
    
    subgraph "SciPlex3 (Single Drug)"
        SP3Proc["sciplex3_preprocessing()"]
        SP3Test["sciplex3_test_preprocessing()"]
        SP3Dataset["CellDrugDataset"]
    end
    
    subgraph "SciPlex4 (Combination)"
        SP4Proc["sciplex4_preprocessing()"]
        SP4Test["sciplex4_test_preprocessing()"]
        SP4Dataset["MultiDrugDataset"]
    end
    
    DatasetSplit --> SP3Proc
    DatasetSplit --> SP3Test
    SP3Proc --> SP3Dataset
    
    DatasetSplit --> SP4Proc
    DatasetSplit --> SP4Test
    SP4Proc --> SP4Dataset
```

Sources: [preprocessing.py:472-521](), [preprocessing.py:523-571](), [preprocessing.py:658-696](), [preprocessing.py:698-737]()

### Tahoe Dataset Processing

The Tahoe dataset requires specialized handling for large-scale H5AD files and memory-efficient loading:

```mermaid
flowchart TD
    TahoeFiles["H5AD Files<br/>(./data/tahoe-100/)"]
    MetaData["Metadata CSV<br/>(all_file_metadata.csv)"]
    GlobalStats["Global Statistics<br/>(global_stats.npz)"]
    PreLoading["File Preloading<br/>(Memory Optimization)"]
    DatasetCreation["TahoeCellDrugDataset"]
    
    TahoeFiles --> PreLoading
    MetaData --> DatasetCreation
    GlobalStats --> DatasetCreation
    PreLoading --> DatasetCreation
    
    subgraph "Memory Optimization"
        SparseMatrix["Sparse Matrix Handling"]
        Log1p["Log1p Transformation"]
        FileDict["file_data_dict Cache"]
    end
    
    PreLoading --> SparseMatrix
    PreLoading --> Log1p
    PreLoading --> FileDict
```

The `tahoe_preprocessing` function implements several optimizations for handling large datasets:

- **Sparse matrix preservation**: Avoids converting to dense arrays [preprocessing.py:625-626]()
- **Preloading strategy**: Loads all files into memory dictionary [preprocessing.py:622-630]()
- **Log transformation**: Applies `log1p` directly on sparse matrices [preprocessing.py:625]()

Sources: [preprocessing.py:580-656]()

## Data Validation and Quality Control

The preprocessing pipeline includes comprehensive data validation to ensure embedding availability and data quality:

```mermaid
flowchart TD
    DataInput["Input Dataset"]
    DrugCheck["Drug Embedding Check<br/>(unimol_emb availability)"]
    CellCheck["Cell Embedding Check<br/>(uce_emb availability)"]
    FilterMissing["Filter Missing Embeddings"]
    QualityCheck["Quality Validation"]
    
    DataInput --> DrugCheck
    DataInput --> CellCheck
    DrugCheck --> FilterMissing
    CellCheck --> FilterMissing
    FilterMissing --> QualityCheck
    
    subgraph "Validation Checks"
        NaNCheck["NaN Value Detection"]
        NegativeCheck["Negative Value Check"]
        ZeroSumCheck["Zero Sum Prevention"]
    end
    
    QualityCheck --> NaNCheck
    QualityCheck --> NegativeCheck
    QualityCheck --> ZeroSumCheck
```

The validation process removes data points without corresponding embeddings and performs quality checks on expression weights:

| Validation Type | Implementation | File Location |
|----------------|----------------|---------------|
| Drug Embedding Check | `missing_drugs` filtering | [preprocessing.py:291-296]() |
| Cell Embedding Check | `missing_cells` filtering | [preprocessing.py:299-304]() |
| NaN Detection | `np.isnan(weights)` check | [preprocessing.py:41-43]() |
| Negative Values | `weights < 0` check | [preprocessing.py:46-47]() |
| Zero Sum Prevention | `weights_sum == 0` check | [preprocessing.py:51-53]() |

Sources: [preprocessing.py:41-54](), [preprocessing.py:291-304]()

---