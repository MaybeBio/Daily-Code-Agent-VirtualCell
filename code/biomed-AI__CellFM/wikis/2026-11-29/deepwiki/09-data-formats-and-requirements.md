# Data Formats and Requirements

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



This page documents the input data formats and preprocessing requirements for the CellFM single-cell foundation model. It explains the accepted file formats, data structure requirements, and preprocessing standards that must be met before using CellFM. For information about the preprocessing pipeline implementation details, see [Preprocessing Pipeline](#3.2).

## Supported Input Formats

CellFM accepts single-cell RNA sequencing (scRNA-seq) data in two standard file formats:

1. **H5AD format** (`.h5ad`): The standard AnnData format used by the Scanpy ecosystem
2. **10X Genomics HDF5 format** (`.h5`): The format produced by 10X Genomics Cell Ranger pipeline

```mermaid
flowchart LR
    H5["H5 Files
    (10X Genomics)"] --> SCrna["SCrna Class"]
    H5AD["H5AD Files
    (AnnData)"] --> SCrna
    GeneInfo["gene_info.csv
    (Reference Gene Set)"] --> SCrna
    SCrna --> DataProcessing["CellFM Data
    Processing Pipeline"]
```

Sources: [data_process.py:105-140]()

## Data Structure Requirements

The input data must meet the following structural requirements:

| Requirement | Default Value | Description |
|-------------|---------------|-------------|
| Minimum genes per cell | 200 | Cells with fewer expressed genes are filtered out |
| Maximum genes per cell | 2048 | Cells with more expressed genes are filtered out |
| Mappable genes | - | Gene names must be mappable to the reference set in gene_info.csv |

The `SCrna` class applies these filters when initialized with `prep=True`:

```mermaid
flowchart TB
    Input["Input scRNA-seq Data"] --> Load["Load Data
    sc.read_h5ad() or sc.read_10x_h5()"]
    Load --> GeneMap["Map Genes to Reference
    Using gene_info.csv"]
    GeneMap --> Filter["Filter Cells
    min_genes=200, max_genes=2048"]
    Filter --> Output["Processed Data
    Ready for Model Input"]
```

Sources: [data_process.py:105-134]()

## Gene Mapping Requirements

CellFM uses a standardized gene naming system stored in `gene_info.csv`. All genes in the input dataset must be mappable to this reference set:

1. The system creates a mapping of genes in the reference set: `self.geneset={j:i+1 for i,j in enumerate(self.gene_info.index)}`
2. Only genes that intersect with this reference set are retained: `gene=np.intersect1d(adata.var_names,self.gene_info.index)`
3. If fewer than `min_genes` common genes are found, an exception is raised

This mapping ensures consistent gene representation across different datasets and experiments.

Sources: [data_process.py:113-117]()

## Data Normalization

Prior to model input, data undergoes a series of normalization steps:

1. **Library size normalization**: Gene counts are normalized to counts per 10,000 (CP10K)
2. **Log transformation**: The normalized counts are log-transformed (log1p)

```python
data = np.log1p(data/read*1e4).astype(np.float32)
```

This normalization makes the data comparable across cells with different sequencing depths.

Sources: [data_process.py:35-37]()

## Data Processing Pipeline

The complete data processing pipeline involves several steps that transform raw data into the format required by CellFM:

```mermaid
flowchart TB
    subgraph "Data Preprocessing Pipeline"
        Raw["Raw scRNA-seq Data
        (.h5 or .h5ad format)"] --> SCrna["SCrna Class
        Initial Loading & Filtering"]
        SCrna --> Separate["1. Separate
        Non-zero Elements"]
        Separate --> Sample["2. Sample Data
        if non-zero > cutoff"]
        Sample --> Compress["3. Compress Data
        Remove Zero Values"]
        Compress --> Normalize["4. Normalize Data
        log1p(CP10K)"]
        Normalize --> Mask["5. Create Attention Masks"]
        Mask --> Pad["6. Pad with Zeros
        to fixed length (pad_len)"]
        Pad --> Dataset["MindSpore Dataset
        Ready for Model Training"]
    end
```

Sources: [data_process.py:142-203]()

## Prepare Class Configuration Parameters

The `Prepare` class controls the data transformation process with the following configuration parameters:

| Parameter | Description |
|-----------|-------------|
| `pad_len` | Maximum sequence length after padding |
| `pad` | Number of padding tokens (default: 1) |
| `zero_len` | Number of zero-value genes to include (default: `pad_len` - non-zero genes) |
| `mask_ratio` | Proportion of values to mask for training (default: 0.2) |
| `random` | Whether to apply random masking (default: False) |
| `cut` | Maximum number of non-zero genes to keep (default: `pad_len`) |

These parameters determine how the data is processed, padded, and masked before being fed to the model.

Sources: [data_process.py:19-34]()

## Dataset Building Parameters

When building the final dataset using the `build_dataset` function, the following parameters can be configured:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `data` | - | The data source (SCrna instance) |
| `prep` | - | The Prepare instance for data processing |
| `batch` | - | Batch size for the dataset |
| `pad_zero` | True | Whether to pad with zeros |
| `drop` | True | Whether to drop remainder when batching |
| `label` | False | Whether the dataset includes labels |
| `shuffle` | False | Whether to shuffle the dataset |
| `rank_size` | None | Number of shards for distributed training |
| `rank_id` | None | Shard ID for distributed training |

Sources: [data_process.py:142-203]()

## Data Transformation Flow

The diagram below illustrates how data is transformed from raw input to model-ready format:

```mermaid
flowchart LR
    subgraph "Input Formats"
        H5["H5 File"]
        H5AD["H5AD File"]
    end

    subgraph "SCrna Class"
        Raw["Raw Gene Expression Matrix"]
        GeneMapped["Gene-Mapped Data"]
        Filtered["Filtered Data"]
    end

    subgraph "Prepare Class"
        Separated["Non-zero Elements Separated"]
        Sampled["Sampled Data"]
        Normalized["Normalized Data"]
        Masked["Masked Data"]
        Padded["Padded Data"]
    end

    subgraph "Final Format"
        Dataset["MindSpore Dataset:
        - raw_nzdata
        - masked_nzdata
        - nonz_gene
        - mask_gene
        - zero_idx"]
    end

    H5 --> Raw
    H5AD --> Raw
    Raw --> GeneMapped
    GeneMapped --> Filtered
    Filtered --> Separated
    Separated --> Sampled
    Sampled --> Normalized
    Normalized --> Masked
    Masked --> Padded
    Padded --> Dataset
```

Sources: [data_process.py:142-203](), [data_process.py:105-140]()

## Example of Using Data Processing 

To use CellFM, your data should be processed following this workflow:

1. Prepare your data in h5 or h5ad format
2. Initialize SCrna class with your data
3. Configure the Prepare class with appropriate parameters
4. Use build_dataset to create the MindSpore dataset

As mentioned in the readme, you can refer to the preprocessing examples in [process.ipynb](https://github.com/biomed-AI/CellFM/blob/main/tutorials/process.ipynb) for detailed examples.

Sources: [readme.md:44-45]()

---