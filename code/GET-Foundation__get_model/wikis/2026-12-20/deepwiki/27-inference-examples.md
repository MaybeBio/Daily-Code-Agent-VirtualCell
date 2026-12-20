# Inference Examples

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
- [tutorials/pretrain_pbmc.ipynb](tutorials/pretrain_pbmc.ipynb)

</details>



This document provides comprehensive examples of running inference with trained GET models. It covers the end-to-end workflow from configuration setup to result analysis, including gene expression prediction, chromatin accessibility modeling, and regulatory interpretation.

For information about training models, see [Model Training Examples](#7.3). For data preprocessing workflows, see [Data Preprocessing](#7.2).

## Inference Workflow Overview

The GET inference system supports multiple prediction tasks including gene expression forecasting, ATAC-seq peak prediction, and regulatory interpretation analysis. The workflow follows a consistent pattern across all inference types.

```mermaid
flowchart TD
    A["Load Configuration"] --> B["Set stage='predict'"]
    B --> C["Configure Model & Dataset Paths"]
    C --> D["Load Pretrained Checkpoint"]
    D --> E["run_zarr()"]
    E --> F["Zarr Results Saved"]
    F --> G["GETHydraCellType.from_config()"]
    G --> H["Analysis & Visualization"]
    
    style E fill:#e1f5fe
    style G fill:#fff3e0
```

Sources: [tutorials/finetune_pbmc.ipynb:280-290](), [tutorials/predict_atac.ipynb:280-290](), [get_model/run_region.py]()

## Configuration Setup

Inference configuration involves switching the training configuration to prediction mode and specifying target parameters.

### Basic Configuration Pattern

```mermaid
flowchart LR
    A["Base Config"] --> B["Stage Switch"]
    B --> C["Model Configuration"]  
    C --> D["Dataset Configuration"]
    D --> E["Checkpoint Configuration"]
    
    B --> B1["cfg.stage = 'predict'"]
    C --> C1["cfg.model = model_config"]
    D --> D1["cfg.dataset.leave_out_celltypes"]
    D --> D2["cfg.dataset.zarr_path"]
    E --> E1["cfg.finetune.resume_ckpt"]
    E --> E2["cfg.finetune.checkpoint"]
```

Sources: [tutorials/finetune_pbmc.ipynb:280-285](), [tutorials/predict_atac.ipynb:280-285]()

### Configuration Parameters

| Parameter | Purpose | Example |
|-----------|---------|---------|
| `cfg.stage` | Execution mode | `'predict'` |
| `cfg.dataset.leave_out_celltypes` | Target cell type for prediction | `'cd4_tcm'` |
| `cfg.finetune.resume_ckpt` | Path to trained checkpoint | `'./checkpoints/best.ckpt'` |
| `cfg.task.gene_list` | Target genes (optional) | `'MYC,SOX10,SOX2,RET'` or `None` |
| `cfg.task.layer_names` | Intermediate layers for interpretation | `['region_embed']` |

Sources: [tutorials/finetune_pbmc.ipynb:171-177](), [get_model/config/finetune_tutorial.yaml:42-44]()

## Running Inference

The inference execution uses the `run_zarr` function from `get_model.run_region`, which handles the complete prediction pipeline.

```mermaid
flowchart TD
    A["run_zarr(cfg)"] --> B["Load Model & Checkpoint"]
    B --> C["Initialize DataModule"]
    C --> D["RegionMotifDataset"]
    D --> E["Lightning Trainer.predict()"]
    E --> F["Save Results to Zarr"]
    
    B --> B1["BaseGETModel.load_from_checkpoint()"]
    D --> D1["ZarrDataset Loading"]
    F --> F1["{celltype}.zarr"]
    
    style A fill:#e1f5fe
    style F1 fill:#ffecb3
```

Sources: [get_model/run_region.py](), [tutorials/finetune_pbmc.ipynb:177](), [tutorials/predict_atac.ipynb:463-472]()

### Inference Execution Code Pattern

The standard pattern for running inference across tutorials:

```python
# Configure for prediction
cfg.stage = 'predict'
cfg.finetune.resume_ckpt = checkpoint_path
cfg.dataset.leave_out_celltypes = target_celltype

# Run inference  
trainer = run(cfg)
```

Sources: [tutorials/finetune_pbmc.ipynb:280-285](), [tutorials/predict_atac.ipynb:280-285]()

## Result Loading and Analysis

Results are saved as Zarr archives and loaded using the `GETHydraCellType` class from the `gcell` package.

```mermaid
flowchart LR
    A["{celltype}.zarr"] --> B["GETHydraCellType.from_config()"]
    B --> C["Analysis Methods"]
    
    C --> C1["celltype.expression_prediction"]
    C --> C2["celltype.jacobian_matrix"]  
    C --> C3["celltype.plot_correlation()"]
    C --> C4["celltype.causal_analysis()"]
    
    style A fill:#ffecb3
    style B fill:#fff3e0
```

Sources: [tutorials/finetune_pbmc.ipynb:194-230](), [tutorials/predict_atac.ipynb:506-508]()

### GETHydraCellType Loading

```python
# Load inference results
hydra_celltype = GETHydraCellType.from_config(
    cfg, 
    celltype='cd4_tcm',
    prediction_target='expression'  # or 'atpm' for ATAC
)
```

Sources: [tutorials/finetune_pbmc.ipynb:203](), [tutorials/predict_atac.ipynb:506]()

## Gene Expression Prediction Example

This example demonstrates predicting gene expression levels using motif and chromatin accessibility information.

### Configuration for Expression Prediction

```python
# Load base configuration
cfg = load_config('finetune_tutorial_pbmc')
cfg.stage = 'predict'
cfg.dataset.leave_out_celltypes = 'cd4_tcm'
cfg.finetune.resume_ckpt = checkpoint_path
cfg.task.gene_list = None  # Predict all genes
```

Sources: [tutorials/finetune_pbmc.ipynb:200-203]()

### Expression Analysis Workflow

```mermaid
flowchart TD
    A["Expression Inference"] --> B["Zarr Results"]
    B --> C["GETHydraCellType Loading"]
    C --> D["Correlation Analysis"]
    C --> E["Jacobian Matrix Generation"]
    C --> F["Motif Interpretation"]
    
    D --> D1["Predicted vs Observed"]
    E --> E1["Peak x Motif Derivatives"]  
    F --> F1["TF Regulatory Networks"]
    
    style A fill:#e1f5fe
    style E1 fill:#fff3e0
    style F1 fill:#f3e5f5
```

Sources: [tutorials/finetune_pbmc.ipynb:236-250](), [tutorials/finetune_pbmc_batac_eval.ipynb:240-250]()

## ATAC-seq Prediction Example

This example shows predicting chromatin accessibility from motif information alone.

### ATAC Model Configuration

```python
# Switch to ATAC prediction model
cfg.model = load_config('model/GETRegionFinetuneATAC').model.model
cfg.dataset.quantitative_atac = False  # Binary ATAC for interpretation
```

Sources: [tutorials/predict_atac.ipynb:130](), [get_model/config/model/]()

### ATAC Prediction Workflow

```mermaid
flowchart TD
    A["Motif Scanner Input"] --> B["GETTransformer"]
    B --> C["ATACHead Output"]
    C --> D["Peak Accessibility Prediction"]
    
    D --> E["Performance Metrics"]
    D --> F["Motif Attribution Analysis"]
    
    E --> E1["Pearson Correlation"]
    E --> E2["Spearman Correlation"] 
    E --> E3["R² Score"]
    
    F --> F1["TF Binding Site Analysis"]
    F --> F2["Regulatory Element Mapping"]
    
    style A fill:#e1f5fe
    style C fill:#fff3e0
    style F1 fill:#f3e5f5
```

Sources: [tutorials/predict_atac.ipynb:150-225](), [get_model/model/]()

## Regulatory Interpretation Analysis

The interpretation workflow generates mechanistic insights into transcriptional regulation by computing gradients and building causal networks.

### Interpretation Configuration

```python
cfg.task.layer_names = ['region_embed']  # Intermediate layer analysis
cfg.task.gene_list = 'MYC,SOX10,SOX2,RET'  # Target genes
cfg.machine.batch_size = 1  # Required for interpretation
```

Sources: [tutorials/predict_atac.ipynb:280-285](), [get_model/config/finetune_tutorial.yaml:42-44]()

### Causal Analysis Pipeline

```mermaid
flowchart TD
    A["Jacobian Matrix Computation"] --> B["Motif-Peak Gradients"]
    B --> C["Network Construction"]
    C --> D["Causal Discovery"]
    
    D --> E["TF-TF Interactions"]
    D --> F["Enhancer-Gene Links"]
    D --> G["Regulatory Pathways"]
    
    C --> C1["preprocess_net()"]
    D --> D1["get_subnet()"]
    E --> E1["plot_comm()"]
    
    style A fill:#e1f5fe
    style D fill:#fff3e0
    style E1 fill:#f3e5f5
```

Sources: [tutorials/finetune_pbmc.ipynb:48-49](), [gcell/utils/causal_lib.py]()

### Visualization and Analysis

```python
# Load causal analysis utilities
from gcell.utils.causal_lib import get_subnet, plot_comm, preprocess_net

# Generate regulatory network
network = preprocess_net(hydra_celltype.jacobian_matrix)
subnet = get_subnet(network, target_genes=['MYC', 'SOX2'])
plot_comm(subnet)
```

Sources: [tutorials/finetune_pbmc.ipynb:48-49]()

## File Output Structure

Inference results follow a standardized Zarr-based format for efficient storage and retrieval.

```mermaid
flowchart LR
    A["Output Directory"] --> B["{project_name}"]
    B --> C["{run_name}"]
    C --> D["{celltype}.zarr"]
    
    D --> E["Expression Predictions"]
    D --> F["Jacobian Matrices"]
    D --> G["Peak Annotations"]
    D --> H["Gene Metadata"]
    
    style D fill:#ffecb3
    style E fill:#e8f5e8
    style F fill:#fff3e0
```

Sources: [get_model/config/config.py](), [tutorials/finetune_pbmc.ipynb:414]()

### Result Data Structure

| Component | Description | Shape |
|-----------|-------------|-------|
| Expression Predictions | Predicted gene expression values | `(n_genes,)` |
| Jacobian Matrix | Peak-motif sensitivity gradients | `(n_peaks, n_motifs)` |
| Gene Metadata | Gene names and chromosomal positions | `(n_genes, metadata_cols)` |
| Peak Annotations | Peak coordinates and accessibility | `(n_peaks, annotation_cols)` |

Sources: [tutorials/finetune_pbmc.ipynb:212-230](), [tutorials/predict_atac.ipynb:484-508]()

---