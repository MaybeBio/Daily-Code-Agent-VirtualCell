

CellFM is a **large-scale foundation model** pre-trained on transcriptomics data from 100 million human cells, designed to revolutionize single-cell analysis through advanced deep learning techniques. This comprehensive overview introduces the core architecture, capabilities, and applications of CellFM for developers beginning their journey with this powerful biological AI system.

## Architecture Overview

CellFM employs a sophisticated transformer-based architecture specifically optimized for single-cell RNA sequencing data analysis. The model combines **retention mechanisms** with **LoRA parameter efficiency** to handle the massive scale and complexity of cellular transcriptomics data.

```mermaid
graph TB
    A[Input Data] --> B[Gene Expression + Gene IDs]
    B --> C[Value Encoder]
    C --> D[Gene Embeddings]
    D --> E[Retention Layers]
    E --> F[Cell Representation]
    F --> G[Value Decoder]
    F --> H[Cellwise Decoder]
    G --> I[Expression Reconstruction]
    H --> J[Cell-wise Predictions]
    
    subgraph "Model Components"
        C
        E
        G
        H
    end
    
    subgraph "Core Architecture"
        D
        F
    end
```

The core model architecture consists of:

- **ValueEncoder**: Processes raw expression values into embeddings [model.py#L171-L183](model.py#L171-L183)
- **RetentionLayer**: Advanced attention mechanism for capturing long-range dependencies [retention.py#L224-L239](retention.py#L224-L239)  
- **ValueDecoder**: Reconstructs expression patterns [model.py#L217-L235](model.py#L217-L235)
- **CellwiseDecoder**: Generates cell-specific predictions [model.py#L244-L260](model.py#L244-L260)

## Key Features and Capabilities

CellFM offers a comprehensive suite of functionalities for single-cell analysis:

| Feature | Description | Implementation |
|---------|-------------|----------------|
| **Pre-training Scale** | 100M+ human cells | Large-scale transformer architecture |
| **Parameter Efficiency** | LoRA integration for fine-tuning | [lora.py](lora.py) with configurable rank |
| **Multi-task Learning** | Cell annotation, gene function prediction, batch correction | Unified model with task-specific heads |
| **Distributed Training** | Multi-node NPU support | [train.py](train.py) with parallel processing |
| **Zero-shot Learning** | Apply to new cell types without training | Foundation model capabilities |

### Model Configuration

CellFM supports flexible configuration through the Config class [config.py#L1-L24](config.py#L1-L24):

- **Architecture**: 1536 embedding dimensions, 40 encoder layers, 48 attention heads
- **Training**: Learning rate scheduling with warm-up and decay
- **Optimization**: Adam optimizer with mixed precision training
- **Regularization**: Dropout (0.1) and gradient clipping for stability

## Project Structure

The CellFM repository is organized into logical components for ease of navigation and development:

```
CellFM/
├── Core Model Components
│   ├── model.py              # Main CellFM architecture
│   ├── attention.py          # Attention mechanisms
│   ├── retention.py          # Retention layer implementation
│   └── lora.py               # LoRA parameter efficiency
├── Training Infrastructure  
│   ├── train.py              # Training script
│   ├── config.py             # Model configurations
│   ├── loss_function.py      # Loss functions
│   └── metrics.py            # Evaluation metrics
├── Data Processing
│   ├── data_process.py       # Data preprocessing
│   ├── utils.py              # Utility functions
│   └── csv/                  # Gene metadata files
├── Tutorials & Applications
│   ├── CellAnnotation/       # Cell type annotation
│   ├── BatchIntegration/     # Batch effect correction
│   ├── Perturbation/         # Gene perturbation analysis
│   └── ChemicalPerturbation/ # Chemical response modeling
└── Deployment Scripts
    ├── 1node_train.sh        # Single-node training
    ├── scheduler_sc100m.sh   # Training scheduler
    └── worker_sc100m.sh      # Worker node setup
```

## Supported Applications

CellFM provides comprehensive tutorials covering major single-cell analysis tasks:

1. **Cell Type Annotation**: Automated cell type identification using pre-trained knowledge
2. **Gene Function Prediction**: Binary and multi-class gene functional annotation
3. **Batch Effect Correction**: Integration of datasets from different platforms
4. **Perturbation Response Analysis**: Understanding gene and chemical perturbations
5. **Cell-type-specific lncRNA Identification**: Novel non-coding RNA discovery

Each application includes detailed Jupyter notebooks with step-by-step guidance and example datasets.

## Getting Started

To begin using CellFM, follow this logical progression through the documentation:

1. **[Quick Start](2-quick-start)**: Basic installation and first model usage
2. **[Installation and Setup](3-installation-and-setup)**: Detailed environment configuration
3. **[Data Preprocessing Pipeline](4-data-preprocessing-pipeline)**: Prepare your single-cell data

For developers ready to dive deeper into the technical implementation:

- **[CellFM Core Model Design](5-cellfm-core-model-design)**: Detailed architecture analysis
- **[ERetNet Framework Implementation](6-eretnet-framework-implementation)**: Advanced retention mechanisms
- **[Training Configuration and Hyperparameters](8-training-configuration-and-hyperparameters)**: Optimization strategies

CellFM represents a significant advancement in single-cell analysis, bringing foundation model capabilities to the field of computational biology. Its scalable architecture and comprehensive application support make it an ideal platform for both research and production environments.