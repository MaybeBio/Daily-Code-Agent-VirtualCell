

The Data Preprocessing Pipeline in CellFM is a comprehensive system designed to transform raw single-cell RNA sequencing data into the format required for training the foundation model. This pipeline handles data loading, filtering, normalization, gene mapping, and sequence preparation with built-in masking strategies for self-supervised learning.

## Architecture Overview

```mermaid
flowchart TD
    A[Raw scRNA-seq Data] --> B[SCrna Class]
    B --> C[Data Loading & Filtering]
    C --> D[Gene Mapping]
    D --> E[Normalization]
    E --> F[Prepare Class]
    F --> G[Sequence Processing]
    G --> H[Masking Strategy]
    H --> I[Padding & Batching]
    I --> J[Training Ready Dataset]
    
    K[Gene Info CSV] --> D
    L[HGNC Database] --> D
```

The pipeline consists of two main components working in sequence:

1. **SCrna Class** ([data_process.py#L105-L140](data_process.py#L105-L140)): Handles raw data loading, filtering, and initial processing
2. **Prepare Class** ([data_process.py#L19-L103](data_process.py#L19-L103)): Manages sequence preparation, masking, and formatting for model input

## Data Loading and Initial Processing

The `SCrna` class serves as the primary interface for loading and preprocessing single-cell RNA sequencing data:

```python
class SCrna():
    def __init__(self, path, data, filt_len=(200,2048), prep=False):
```

### Key Features

- **Multi-format Support**: Handles both `.h5ad` and 10x Genomics `.h5` formats [data_process.py#L109-L112](data_process.py#L109-L112)
- **Gene Filtering**: Applies configurable gene count filters (default: 200-2048 genes per cell) [data_process.py#L107-L108](data_process.py#L107-L108)
- **Quality Control**: Optional preprocessing with cell and gene filtering [data_process.py#L125-L128](data_process.py#L125-L128)

### Gene Mapping System

The pipeline uses a comprehensive gene mapping system that references multiple databases:

- **Primary Reference**: `gene_info.csv` containing 24,078 genes with metadata [csv/gene_info.csv#L1](csv/gene_info.csv#L1)
- **HGNC Integration**: Human Gene Nomenclature Committee database for gene name standardization [tutorials/process.ipynb#L60-L77](tutorials/process.ipynb#L60-L77)
- **Alias Resolution**: Maps gene aliases and previous symbols to current HGNC-approved names

## Data Normalization and Transformation

### Normalization Strategy

The pipeline implements a two-stage normalization approach:

1. **Library Size Normalization**: Scales expression to 10,000 reads per cell [data_process.py#L120](data_process.py#L120)
2. **Log Transformation**: Applies `log1p` transformation for variance stabilization [data_process.py#L36](data_process.py#L36)

```python
def normalize(self, data, read):
    data = np.log1p(data/read*1e4).astype(np.float32)
    return data, read
```

### Data Compression

Raw expression data is converted to sparse integer format to reduce memory usage while preserving biological information [data_process.py#L120-L121](data_process.py#L120-L121).

## Sequence Preparation and Masking

The `Prepare` class transforms normalized data into sequences suitable for transformer-based models:

### Core Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `pad_len` | - | Maximum sequence length |
| `mask_ratio` | 0.2 | Proportion of genes to mask for self-supervised learning |
| `random` | False | Masking strategy (deterministic vs random) |
| `zero_len` | None | Number of zero-expression genes to include |

### Masking Strategies

The pipeline implements sophisticated masking strategies for pretraining:

1. **Gene Expression Masking**: Masks 20% of expressed genes [data_process.py#L58-L72](data_process.py#L58-L72)
2. **Zero Padding**: Includes zero-expression genes with selective masking [data_process.py#L44-L57](data_process.py#L44-L57)
3. **Attention Masking**: Creates attention masks to handle variable sequence lengths [data_process.py#L100-L103](data_process.py#L100-L103)

```python
def mask(self, nzdata):
    seq_len = len(nzdata)
    l = int(self.mask_ratio * seq_len)
    # Implementation details...
```

## Dataset Construction Pipeline

The `build_dataset` function orchestrates the entire preprocessing pipeline through a series of map operations:

```mermaid
flowchart LR
    A[Raw Data] --> B[Separate Non-zero/Zero]
    B --> C[Sample Genes]
    C --> D[Compress Data]
    D --> E[Normalize]
    E --> F[Apply Masks]
    F --> G[Pad Sequences]
    G --> H[Batch Data]
```

### Processing Steps

1. **Data Separation**: Identifies non-zero and zero expression genes [data_process.py#L159-L161](data_process.py#L159-L161)
2. **Gene Sampling**: Samples genes based on expression weights [data_process.py#L162-L165](data_process.py#L162-L165)
3. **Compression**: Creates compressed representations for efficient processing [data_process.py#L166-L173](data_process.py#L166-L173)
4. **Masking Application**: Applies masking strategies for self-supervised learning [data_process.py#L185-L188](data_process.py#L185-L188)
5. **Padding**: Ensures uniform sequence length [data_process.py#L189-L192](data_process.py#L189-L192)

## Tutorial Integration

The pipeline includes comprehensive tutorials demonstrating real-world usage:

- **Basic Processing**: Complete workflow from raw data to processed dataset [tutorials/process.ipynb#L1-L345](tutorials/process.ipynb#L1-L345)
- **Gene Function Prediction**: Specialized preprocessing for gene function tasks [tutorials/process.ipynb#L353-L398](tutorials/process.ipynb#L353-L398)
- **Train/Validation Split**: Strategic data splitting for model evaluation [tutorials/process.ipynb#L324-L327](tutorials/process.ipynb#L324-L327)

## Key Implementation Insights

> [!TIP]
> The pipeline uses weighted sampling for gene selection, where highly expressed genes have higher probability of being included in the sequence. This preserves biological signal while managing computational complexity [data_process.py#L88-L94](data_process.py#L88-L94).

> [!TIP]
> The masking strategy distinguishes between training (80% deterministic masking) and inference (random masking) modes, enabling flexible deployment scenarios [data_process.py#L52-L69](data_process.py#L52-L69).

## Next Steps

After completing data preprocessing, you can proceed to:

- **[CellFM Core Model Design](5-cellfm-core-model-design)**: Understanding how the preprocessed data feeds into the model architecture
- **[Training Configuration and Hyperparameters](8-training-configuration-and-hyperparameters)**: Configuring training parameters for your preprocessed dataset
- **[Cell Type Annotation](11-cell-type-annotation)**: Applying the model to specific downstream tasks

The preprocessing pipeline ensures that your single-cell data is optimally formatted for training CellFM's foundation model, maintaining biological fidelity while enabling efficient machine learning workflows.