# Batch Effect Correction

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/model.png](figures/model.png)
- [readme.md](readme.md)

</details>



This document covers the use of CellFM for correcting batch effects in single-cell RNA sequencing data. Batch effects are technical artifacts that arise when cells are processed or sequenced in different experimental batches, potentially confounding biological signals with technical variation.

For information about cell type annotation, see [Cell Type Annotation](#6.1). For gene perturbation analysis, see [Gene Perturbation Analysis](#6.4).

## Overview

Batch effect correction is a critical preprocessing step in single-cell analysis that aims to remove unwanted technical variation while preserving biological differences. CellFM addresses this challenge by learning batch-invariant representations that can integrate cells from different experimental conditions into a unified embedding space.

The batch correction workflow in CellFM leverages the pre-trained foundation model's ability to encode cellular states into meaningful representations, then applies integration techniques to minimize batch-specific artifacts while maintaining cell type and biological state distinctions.

## Batch Effect Correction Workflow

The following diagram illustrates the complete batch effect correction pipeline using CellFM:

**CellFM Batch Integration Pipeline**
```mermaid
flowchart TD
    A["Raw Data"] --> B["Multiple Batches<br/>batch1.h5ad, batch2.h5ad"]
    B --> C["Data Preprocessing<br/>SCrna.process()"]
    C --> D["CellFM Encoding<br/>Pre-trained model"]
    D --> E["Batch Integration<br/>Shared embedding space"]
    E --> F["Integration Evaluation<br/>SCIB metrics"]
    
    G["Pre-trained CellFM<br/>Foundation model"] --> D
    H["Integration Methods<br/>Harmony, Scanorama"] --> E
    I["Evaluation Metrics<br/>ARI, NMI, Silhouette"] --> F
    
    F --> J{"Integration Quality"}
    J -->|Good| K["Integrated Dataset<br/>Batch-corrected"]
    J -->|Poor| L["Parameter Tuning"]
    L --> E
```

Sources: [readme.md:85-87]()

## Implementation Components

The batch correction implementation involves several key components that work together to achieve effective integration:

**Batch Correction System Architecture**
```mermaid
graph TB
    subgraph "Input Processing"
        A["BatchDataset"] --> B["data_process.py<br/>Prepare class"]
        C["Multiple h5ad files"] --> A
        D["Batch metadata"] --> A
    end
    
    subgraph "CellFM Integration"
        E["CellFM Model<br/>Pre-trained encoder"]
        F["Gene Embeddings<br/>Shared vocabulary"]
        G["Value Encoder<br/>Expression encoding"]
        
        B --> E
        E --> F
        E --> G
    end
    
    subgraph "Integration Methods"
        H["Embedding Extraction<br/>Cell representations"]
        I["Batch Correction<br/>Integration algorithms"]
        J["Unified Embedding<br/>Batch-invariant space"]
        
        F --> H
        G --> H
        H --> I
        I --> J
    end
    
    subgraph "Evaluation Pipeline"
        K["SCIB Integration<br/>scib package"]
        L["Clustering Metrics<br/>ARI, NMI, ASW"]
        M["Batch Mixing<br/>kBET, Graph connectivity"]
        
        J --> K
        K --> L
        K --> M
    end
```

Sources: [readme.md:85-87]()

## Integration Evaluation Metrics

Batch effect correction quality is assessed using standardized integration benchmarks that measure both biological conservation and batch mixing:

| Metric Category | Specific Metrics | Purpose |
|-----------------|------------------|---------|
| **Batch Mixing** | kBET, Graph Connectivity | Measure removal of batch effects |
| **Biological Conservation** | ARI, NMI, ASW | Preserve cell type structure |
| **Overall Integration** | SCIB Score | Composite integration quality |
| **Clustering Quality** | Silhouette Score | Cell type separation |

The evaluation process uses the `scib` package integration, which provides comprehensive metrics for assessing integration quality across multiple dimensions.

## Data Requirements

For effective batch correction with CellFM, input data should meet the following requirements:

### Input Format
- **File Format**: `.h5ad` files with consistent gene naming
- **Batch Information**: Stored in `obs['batch']` column
- **Cell Type Labels**: Optional, stored in `obs['cell_type']` for evaluation

### Data Structure
```
datasets/
├── batch1.h5ad          # First batch data
├── batch2.h5ad          # Second batch data  
└── batch_metadata.csv   # Optional batch information
```

The preprocessing pipeline uses the `SCrna` and `Prepare` classes to standardize gene names and normalize expression values across batches before integration.

Sources: [readme.md:44-45]()

## Tutorial Implementation

The complete batch correction workflow is demonstrated in the tutorial notebook:

### Notebook Structure
- **Data Loading**: Multiple batch datasets
- **Preprocessing**: Gene standardization and normalization  
- **CellFM Encoding**: Extract cellular representations
- **Integration**: Apply batch correction methods
- **Evaluation**: Assess integration quality using SCIB metrics

### Key Steps
1. Load pre-trained CellFM model
2. Encode cells from different batches
3. Apply integration algorithms on CellFM embeddings
4. Evaluate batch mixing and biological conservation
5. Generate integrated dataset for downstream analysis

The tutorial provides practical examples using real single-cell datasets with known batch effects, demonstrating how CellFM's learned representations facilitate effective batch integration.

Sources: [readme.md:85-87]()

## Integration with CellFM Architecture

Batch effect correction leverages CellFM's core architectural components:

**CellFM Components for Batch Integration**
```mermaid
graph LR
    subgraph "CellFM Core"
        A["GeneEmbedding<br/>Shared gene space"] --> B["ValueEncoder<br/>Expression encoding"]
        B --> C["RetentionLayers<br/>Contextual modeling"]
        C --> D["Cell Embeddings<br/>Batch-invariant features"]
    end
    
    subgraph "Integration Process"
        E["Batch1 Cells"] --> A
        F["Batch2 Cells"] --> A
        G["BatchN Cells"] --> A
        
        D --> H["Integration Algorithm<br/>Harmony/Scanorama"]
        H --> I["Unified Space<br/>Corrected embeddings"]
    end
    
    subgraph "Downstream Analysis"
        I --> J["Clustering<br/>Cell type discovery"]
        I --> K["Trajectory Analysis<br/>Developmental paths"]
        I --> L["Differential Expression<br/>Cross-batch comparison"]
    end
```

The foundation model's pre-training on diverse cell types and conditions provides robust representations that generalize across experimental batches, making it particularly effective for integration tasks.

Sources: [readme.md:85-87]()

---