# Data Collation and Processing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/dataset/collate.py](get_model/dataset/collate.py)
- [get_model/dataset/zarr_dataset.py](get_model/dataset/zarr_dataset.py)
- [tutorials/preprocess_utils.py](tutorials/preprocess_utils.py)

</details>



This page explains how genomic data is collated, batched, and preprocessed for the GET (Genomic Expression Transformer) model. It covers the transformation of data from individual samples into batches suitable for model training and inference, including sequence handling, motif data organization, and specialized pooling operations.

For information about the dataset structures themselves, see [RegionMotifDataset](#3.1).

## Data Flow Overview

The GET model transforms raw genomic data into structured, batched tensors through preprocessing, dataset creation, and collation:

```mermaid
flowchart TD
    subgraph "Raw Data Sources"
        ATAC["ATAC-seq BED Files"]
        RNA["RNA-seq Expression"]
        MOTIF["Motif BED Files"]
        PEAKS["Peak BED Files"]
    end

    subgraph "Preprocessing Layer"
        DM["download_motif()"]
        JP["join_peaks()"]
        GM["get_motif()"]
        CPM["create_peak_motif()"]
        AA["add_atpm()"]
        AE["add_exp()"]
    end

    subgraph "Storage Layer"
        ZARR["Zarr Archives"]
    end

    subgraph "Dataset Layer"
        RMD["RegionMotifDataset"]
        RD["RegionDataset"]
        IRD["InferenceRegionDataset"]
    end

    subgraph "Collation Layer"
        BDL["batch_dict_list_to_dict()"]
        GRC["get_rev_collate_fn()"]
        RC["rev_comp()"]
        MASK["Masking & Padding"]
    end

    subgraph "Output"
        MB["Model-Ready Batch"]
    end

    ATAC --> DM
    MOTIF --> DM
    PEAKS --> JP
    JP --> GM
    GM --> CPM
    CPM --> ZARR
    ATAC --> AA
    RNA --> AE
    AA --> ZARR
    AE --> ZARR
    
    ZARR --> RMD
    ZARR --> RD
    ZARR --> IRD
    
    RMD --> BDL
    RD --> BDL
    IRD --> BDL
    BDL --> GRC
    GRC --> RC
    RC --> MASK
    
    MASK --> MB
```

Sources: [tutorials/preprocess_utils.py:18-390](), [get_model/dataset/collate.py:52-203](), [get_model/dataset/zarr_dataset.py:139-1327]()

## Collation Functions and Core Process

The collation process transforms individual data samples into structured batches using specialized functions:

```mermaid
sequenceDiagram
    participant DS as Dataset.__getitem__
    participant CL as Collate Functions
    participant Pool as ATACSplitPool
    participant Model as GET Model

    Note over DS: Return individual sample
    DS->>CL: batch_dict_list_to_dict
    Note over CL: Convert list of dicts to dict of lists
    CL->>CL: get_rev_collate_fn
    Note over CL: Process batch with optional rev_comp
    CL->>CL: Pad sequences
    CL->>CL: Structure chunk boundaries
    CL->>CL: Create masks
    CL->>Pool: Processed batch
    Note over Pool: Pool motifs by region
    Pool->>Model: model_input
```

Sources: [get_model/dataset/collate.py:52-58](), [get_model/dataset/collate.py:61-185]()

### Key Collation Functions

1. **`batch_dict_list_to_dict`**: Transforms a list of dictionaries (from dataset `__getitem__`) into a dictionary of lists, organizing samples by keys.

2. **`get_rev_collate_fn`**: The primary collation function that:
   - Converts batch format using `batch_dict_list_to_dict`
   - Optionally applies reverse complementation to sequences via `rev_comp`
   - Handles padding of variable-length sequences to `n_peak_max`
   - Creates masks for loss calculation and padding
   - Applies convolution smoothing to ATAC tracks
   - Calculates chunk sizes for proper sequence boundaries

3. **`get_perturb_collate_fn`**: Specialized function for perturbation analysis that processes both wild-type (WT) and mutant (MUT) samples separately through `get_rev_collate_fn`.

4. **`everything_collate`**: Combines data from multiple sources (zarr and region-based data) into a unified batch using `default_collate`.

5. **`sparse_coo_to_tensor`**: Converts scipy COO sparse matrices to PyTorch sparse tensors for efficient processing.

6. **`rev_comp`**: Applies reverse complementation to sequences and signals with specified probability for data augmentation.

Sources: [get_model/dataset/collate.py:52-58](), [get_model/dataset/collate.py:61-185](), [get_model/dataset/collate.py:188-194](), [get_model/dataset/collate.py:197-203](), [get_model/dataset/collate.py:22-34](), [get_model/dataset/collate.py:9-19]()

## Batch Structure and Processing

The collation process creates a structured batch dictionary containing the following key elements:

| Key | Description | Shape | Purpose |
|-----|-------------|-------|---------|
| `sample_track` | ATAC-seq signal | `(batch, length)` | Peak accessibility |
| `sample_peak_sequence` | DNA sequence one-hot | `(batch, length, 4)` | Genomic sequence |
| `metadata` | Sample information | List of dicts | Metadata for each sample |
| `celltype_peaks` | Peak coordinates | `(batch, max_peaks, 2)` | Genomic locations |
| `chunk_size` | Sequence divisions | List | Region boundaries |
| `mask` | Masking indicators | `(batch, max_peaks)` | For attention masking |
| `loss_mask` | Training mask | `(batch, max_peaks, 1)` | For loss calculation |
| `padding_mask` | Padding indicators | `(batch, max_peaks)` | For transformer padding |
| `n_peaks` | Peak counts | `(batch,)` | Number of peaks per sample |
| `max_n_peaks` | Maximum peaks | Integer | Largest number of peaks |
| `motif_mean_std` | Motif statistics | `(batch, 2, motif_dim)` | For normalization |
| `exp_label` | Expression values | `(batch, max_peaks, 2)` | Target expression |

Sources: [get_model/dataset/collate.py:168-183]()

### Key Processing Steps

1. **Padding and Alignment**:
   - Sequences and tracks are padded to ensure uniform batch dimensions
   - Celltype peak information is standardized to a maximum length

2. **Reverse Complementation**:
   - Optional sequence manipulation for data augmentation
   - Flips sequences and corresponding signals with 50% probability during training

3. **Signal Processing**:
   - ATAC-seq signals are smoothed using convolution
   - Log transformation is applied to normalize value ranges

4. **Mask Generation**:
   - Creates padding masks for transformer attention
   - Generates loss masks for training objectives
   - Handles variable-length sequences in batched processing

Sources: [get_model/dataset/collate.py:9-19](), [get_model/dataset/collate.py:82-100](), [get_model/dataset/collate.py:124-136]()

## Preprocessing Utilities

Before data reaches the collation stage, raw genomic data undergoes preprocessing through specialized utilities:

```mermaid
flowchart TD
    subgraph "Motif Processing"
        DM["download_motif()"]
        QM["query_motif()"]
        GM["get_motif()"]
    end
    
    subgraph "Peak Processing" 
        JP["join_peaks()"]
        CPM["create_peak_motif()"]
    end
    
    subgraph "Zarr Creation"
        AA["add_atpm()"]
        AE["add_exp()"]
        ZZ["zip_zarr()"]
    end
    
    subgraph "External Tools"
        BT["bedtools intersect"]
        TB["tabix"]
        WG["wget"]
    end
    
    DM --> WG
    QM --> TB
    GM --> BT
    JP --> BT
    CPM --> ZARR["Zarr Archive"]
    AA --> ZARR
    AE --> ZARR
    ZZ --> ZARR
```

Sources: [tutorials/preprocess_utils.py:18-390]()

### Motif Processing Functions

1. **`download_motif`**: Downloads motif files and indices using `wget` for specified genome assemblies.

2. **`query_motif`**: Uses `tabix` to efficiently query motif data from indexed BED files based on peak coordinates.

3. **`get_motif`**: Comprehensive motif extraction using `bedtools intersect`, grouping, and sorting operations to create peak-motif association matrices.

### Peak and Data Integration

1. **`join_peaks`**: Merges peak files with reference peaks using `bedtools intersect` to create unified peak sets.

2. **`create_peak_motif`**: Transforms peak-motif BED files into structured Zarr archives containing:
   - `data`: Peak-by-motif score matrix
   - `peak_names`: Genomic coordinate identifiers  
   - `motif_names`: Motif cluster identifiers

3. **`add_atpm`**: Integrates ATAC-seq accessibility data (aTPM values) into existing Zarr files.

4. **`add_exp`**: Adds RNA expression and TSS information using Gencode annotations and pyranges for genomic interval operations.

Sources: [tutorials/preprocess_utils.py:18-35](), [tutorials/preprocess_utils.py:76-96](), [tutorials/preprocess_utils.py:99-148](), [tutorials/preprocess_utils.py:37-73](), [tutorials/preprocess_utils.py:151-228](), [tutorials/preprocess_utils.py:236-279](), [tutorials/preprocess_utils.py:281-390]()

## Dataset Output Structure

Different dataset classes provide structured outputs for model consumption:

### RegionMotifDataset Output Structure

The modern Zarr-based dataset outputs:

| Key | Type | Shape | Description |
|-----|------|-------|-------------|
| `region_motif` | `np.float32` | `(num_regions, num_motifs+1)` | Normalized motif scores + ATAC |
| `mask` | `np.ndarray` | `(num_regions,)` | TSS positions or random mask |
| `atpm` | `np.float32` | `(num_regions, 1)` | ATAC-seq accessibility |
| `chromosome` | `str` | - | Chromosome identifier |
| `peak_coord` | `np.int64` | `(num_regions, 2)` | Genomic coordinates |
| `exp_label` | `np.float32` | `(num_regions, 2)` | Expression positive/negative |
| `celltype` | `str` | - | Cell type identifier |

### InferenceRegionMotifDataset Output Structure  

Gene-centric inference dataset adds:

| Key | Type | Shape | Description |
|-----|------|-------|-------------|
| `gene_name` | `str` | - | Gene identifier |
| `tss_peak` | `int` | - | Relative TSS position |
| `all_tss_peak` | `np.int64` | `(num_regions,)` | All TSS positions (padded) |
| `strand` | `int` | - | Gene strand (0=+, 1=-) |

### Legacy RegionDataset Output Structure

For backward compatibility with NPZ-based data:

| Key | Type | Shape | Description |
|-----|------|-------|-------------|
| `region_motif` | `np.float32` | `(num_regions, 283)` | Motif + ATAC features |
| `mask` | `np.ndarray` | `(num_regions,)` | TSS indices or random mask |
| `exp_label` | `np.float32` | `(num_regions, 2)` | Expression targets |

Sources: [get_model/dataset/zarr_dataset.py:1161-1171](), [get_model/dataset/zarr_dataset.py:1315-1326](), [get_model/dataset/zarr_dataset.py:247-251]()

## Data Processing Implementation Details

### Motif and Track Handling

The system processes both motif data and ATAC-seq tracks through specialized handling:

1. **Motif Data Processing**:
   - Motif scores are normalized using `motif_scaler` and max normalization
   - `RegionMotif.normalized_data` property applies scaling: `data / (max_values * motif_scaler)`
   - Values are clipped to maximum of 1.0 to prevent overflow
   - Optional motif filtering via `leave_out_motifs` parameter

2. **ATAC Track Processing**:
   - Applies smoothing via convolution with sliding window (conv=50 by default)
   - Uses `np.convolve` with uniform kernel for signal smoothing
   - Handles binary or quantitative ATAC data through `quantitative_atac` flag
   - For binary data, ATAC column is set to 1 (`region_motif_i[:, 282] = 1`)
   - For quantitative data, normalized aTPM values are concatenated

3. **Expression Filtering**:
   - Uses `EXPRESSION_ATAC_CUTOFF = 0.05` to filter low-accessibility regions
   - Sets expression to 0 where `atpm < EXPRESSION_ATAC_CUTOFF`
   - Applied in both `RegionMotif._load_celltype_data` and dataset classes

Sources: [get_model/dataset/collate.py:96-100](), [get_model/dataset/zarr_dataset.py:21-23](), [get_model/dataset/zarr_dataset.py:973-982](), [get_model/dataset/zarr_dataset.py:1138-1144](), [get_model/dataset/zarr_dataset.py:957-958]()

### Padding and Masking Strategy

The model employs a sophisticated padding and masking approach to handle variable-length sequences:

1. **Sequence Padding**:
   - Genomic sequences are padded to match batch dimensions
   - Padding is applied at the end of sequences

2. **Attention Masking**:
   - Creates a mask tensor where valid positions = 0, padding = -10000
   - Used in transformer self-attention to ignore padding

3. **Loss Masking**:
   - For pretraining, randomly masks positions for prediction
   - For finetuning, focuses loss on specific regions (e.g., TSS)

4. **Padding Position Extraction**:
   - `get_padding_pos`: Extracts padding positions from masks
   - `get_mask_pos`: Extracts masked positions for loss calculation

Sources: [get_model/dataset/zarr_dataset.py:57-67](), [get_model/dataset/collate.py:127-136](), [get_model/dataset/collate.py:175-176]()

## Conclusion

The GET model's data collation and processing pipeline transforms raw genomic data into structured, model-ready batches through a series of specialized operations. This process handles the complexities of variable-length sequences, combines motif and accessibility information, and prepares the data for different training regimes (pretraining, finetuning, inference).

The key components - collate functions, pooling operations, and embedding modules - work together to create a unified representation of genomic regions that captures both sequence features and accessibility patterns, enabling the model to learn meaningful representations for genomic expression prediction tasks.

---