# Data Preprocessing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [get_model/config/finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml)
- [get_model/dataset/utils.py](get_model/dataset/utils.py)
- [tutorials/finetune_pbmc.ipynb](tutorials/finetune_pbmc.ipynb)
- [tutorials/finetune_pbmc_batac_eval.ipynb](tutorials/finetune_pbmc_batac_eval.ipynb)
- [tutorials/finetune_pbmc_lo.ipynb](tutorials/finetune_pbmc_lo.ipynb)
- [tutorials/infer_astrocyte.ipynb](tutorials/infer_astrocyte.ipynb)
- [tutorials/predict_atac.ipynb](tutorials/predict_atac.ipynb)
- [tutorials/prepare_pbmc.ipynb](tutorials/prepare_pbmc.ipynb)
- [tutorials/preprocess_utils.py](tutorials/preprocess_utils.py)
- [tutorials/pretrain_pbmc.ipynb](tutorials/pretrain_pbmc.ipynb)

</details>



This document covers the data preparation workflows, preprocessing utilities, and Zarr conversion processes used in the GET foundation model. The preprocessing system transforms raw genomic data from various sources into structured formats suitable for model training and inference.

For information about the dataset loading and management after preprocessing, see [Dataset System](#3). For configuration of preprocessing parameters, see [Dataset Configuration](#3.3).

## Overview

The GET model requires genomic data in a specific structured format combining ATAC-seq accessibility data, RNA-seq expression data, and transcription factor motif information. The preprocessing pipeline handles the conversion from standard genomic file formats to the optimized Zarr storage format used by the training system.

```mermaid
graph TD
    subgraph "Raw Data Sources"
        A["10x Genomics H5"]
        B["ATAC Fragments TSV"]
        C["Peak BED Files"]
        D["Motif Databases"]
        E["Reference Genomes"]
    end
    
    subgraph "Preprocessing Tools"
        F["preprocess_utils.py"]
        G["bedtools"]
        H["tabix"]
        I["snapatac2"]
        J["scanpy"]
    end
    
    subgraph "Intermediate Processing"
        K["Peak Annotation"]
        L["Motif Scanning"]
        M["Expression Quantification"]
        N["ATAC Processing"]
    end
    
    subgraph "Output Formats"
        O["Zarr Archives"]
        P["NPZ Files (Legacy)"]
    end
    
    A --> F
    B --> F
    C --> F
    D --> F
    E --> F
    
    F --> G
    F --> H
    F --> I
    F --> J
    
    G --> K
    H --> L
    I --> N
    J --> M
    
    K --> O
    L --> O
    M --> O
    N --> O
    
    O --> P
```

**Preprocessing Workflow Overview**

Sources: [tutorials/preprocess_utils.py:1-390](), [tutorials/prepare_pbmc.ipynb:1-100]()

## Core Preprocessing Functions

The main preprocessing utilities are implemented in `preprocess_utils.py`, which provides functions for each stage of the data preparation pipeline.

### Motif Data Processing

```mermaid
graph LR
    A["download_motif()"] --> B["motif_bed_file"]
    B --> C["query_motif()"] 
    C --> D["get_motif()"]
    D --> E["create_peak_motif()"]
    E --> F["peak_motif.zarr"]
    
    G["peak_bed_file"] --> C
    H["tabix"] --> C
    I["bedtools"] --> D
    J["human_motif_cluster_id"] --> E
```

**Motif Processing Pipeline**

The motif processing workflow involves several key functions:

- `download_motif(motif_url, index_url, motif_dir, assembly)` - Downloads motif databases using wget
- `query_motif(peak_bed, motif_bed)` - Intersects peaks with motifs using tabix
- `get_motif(peak_file, motif_file, assembly)` - Processes motif overlaps with bedtools operations
- `create_peak_motif(peak_motif_bed, output_zarr, peak_bed, assembly)` - Creates final Zarr archives

Sources: [tutorials/preprocess_utils.py:18-148](), [tutorials/preprocess_utils.py:151-228]()

### Peak Processing

```mermaid
graph TD
    A["Raw Peak Files"] --> B["join_peaks()"]
    C["Reference Peaks"] --> B
    B --> D["Joint Peak Set"]
    D --> E["bedtools intersect"]
    E --> F["Filtered Peaks"]
    F --> G["create_peak_motif()"]
```

**Peak Joining and Filtering Process**

The `join_peaks()` function handles peak set merging and filtering:

- Intersects sample peaks with reference peak sets
- Uses bedtools for efficient genomic interval operations
- Outputs unified peak sets for downstream processing

Sources: [tutorials/preprocess_utils.py:37-73]()

### Expression Data Integration

The system integrates multiple data modalities through specialized functions:

| Function | Purpose | Input Formats | Output |
|----------|---------|---------------|---------|
| `add_exp()` | Gene expression data | CSV, BED | Zarr groups |
| `add_atpm()` | ATAC accessibility | BED | Zarr datasets |
| `zip_zarr()` | Archive compression | Zarr | ZIP archive |

```mermaid
graph LR
    subgraph "Expression Processing"
        A["RNA CSV File"] --> B["add_exp()"]
        C["ATAC BED File"] --> B
        D["Gencode GTF"] --> B
        B --> E["expression_positive"]
        B --> F["expression_negative"] 
        B --> G["tss"]
    end
    
    subgraph "ATAC Processing"  
        H["aTPM BED File"] --> I["add_atpm()"]
        I --> J["atpm/{celltype}"]
    end
    
    subgraph "Zarr Storage"
        E --> K["final.zarr"]
        F --> K
        G --> K
        J --> K
    end
```

**Multi-modal Data Integration**

Sources: [tutorials/preprocess_utils.py:281-390](), [tutorials/preprocess_utils.py:236-279]()

## Data Preparation Workflows

### Single-Cell Multiome Processing

The PBMC10k dataset processing demonstrates the complete preprocessing workflow:

```mermaid
graph TD
    A["10x H5 Matrix"] --> B["scanpy.read_10x_h5()"]
    B --> C["Extract Peaks"] 
    B --> D["Extract RNA"]
    
    E["Fragment Files"] --> F["snapatac2"]
    F --> G["ATAC Processing"]
    
    C --> H["Peak BED"]
    D --> I["Expression CSV"]
    G --> J["Accessibility BED"]
    
    H --> K["create_peak_motif()"]
    I --> L["add_exp()"]
    J --> M["add_atpm()"]
    
    K --> N["final.zarr"]
    L --> N
    M --> N
```

**PBMC10k Multiome Processing Pipeline**

Key processing steps include:
1. Loading 10x Genomics cellranger-arc output using scanpy
2. Extracting peak and gene expression matrices
3. Processing ATAC fragments with snapatac2
4. Converting to Zarr format with integrated motif information

Sources: [tutorials/prepare_pbmc.ipynb:104-143](), [tutorials/prepare_pbmc.ipynb:174-184]()

### External Tool Integration

The preprocessing system integrates with several bioinformatics tools:

| Tool | Purpose | Usage in Pipeline |
|------|---------|------------------|
| `bedtools` | Genomic interval operations | Peak intersection, motif overlap |
| `tabix` | Indexed queries | Motif database queries |
| `snapatac2` | scATAC-seq analysis | Fragment processing, peak calling |
| `scanpy` | scRNA-seq analysis | Expression quantification, normalization |
| `pyranges` | Genomic ranges | Coordinate manipulation, overlaps |

Sources: [tutorials/preprocess_utils.py:13-16](), [tutorials/prepare_pbmc.ipynb:21-26]()

## Storage Format Conversion

### Zarr Archive Creation

The preprocessing pipeline outputs data in Zarr format for efficient storage and access:

```mermaid
graph LR
    subgraph "Zarr Structure"
        A["data"] 
        B["peak_names"]
        C["motif_names"]
        D["atpm/{celltype}"]
        E["expression_positive/{celltype}"]
        F["expression_negative/{celltype}"]
        G["tss/{celltype}"]
        H["gene_idx_info_*"]
    end
    
    I["create_peak_motif()"] --> A
    I --> B
    I --> C
    
    J["add_atpm()"] --> D
    K["add_exp()"] --> E
    K --> F
    K --> G
    K --> H
```

**Zarr Archive Structure**

The Zarr format provides:
- Compressed storage with configurable chunk sizes
- Hierarchical organization by data type and cell type
- Efficient random access for training data loading
- Cross-platform compatibility

Sources: [tutorials/preprocess_utils.py:215-227](), [tutorials/preprocess_utils.py:365-389]()

### Legacy NPZ Support

The system maintains backward compatibility with NPZ format through `generate_paths()`:

```python
# From get_model/dataset/utils.py
if quantitative_atac:
    peak_npz_path = os.path.join(data_path, data_type, str(file_id) + ".watac.npz")
else:
    peak_npz_path = os.path.join(data_path, data_type, str(file_id) + ".natac.npz")
```

Sources: [get_model/dataset/utils.py:29-32]()

## Configuration and Customization

### Assembly and Genome Versions

The preprocessing system supports multiple genome assemblies and annotation versions:

- `assembly`: "hg38", "mm10" for human and mouse respectively
- `version`: "40", "44" for human; "M36" for mouse Gencode versions
- `extend_bp`: Base pair extension for promoter regions (default: 300)

Sources: [tutorials/preprocess_utils.py:282-296]()

### Data Type Configuration

Processing behavior can be customized through parameters:

| Parameter | Options | Effect |
|-----------|---------|---------|
| `quantitative_atac` | True/False | Use quantitative vs binary ATAC signals |
| `id_or_name` | "gene_id"/"gene_name" | Gene identifier type for expression data |
| `extend_bp` | Integer | Promoter region extension size |

Sources: [tutorials/preprocess_utils.py:281-296](), [get_model/dataset/utils.py:9-11]()

---