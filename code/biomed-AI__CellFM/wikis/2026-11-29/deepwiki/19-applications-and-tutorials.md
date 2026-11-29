# Applications and Tutorials

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/model.png](figures/model.png)
- [readme.md](readme.md)
- [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb](tutorials/CellAnnotation/CellAnnotation_finetune.ipynb)
- [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb](tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb)
- [tutorials/IdentifyingCelltypelncRNAs.ipynb](tutorials/IdentifyingCelltypelncRNAs.ipynb)
- [tutorials/MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb)

</details>



This document provides comprehensive guidance on using CellFM for various downstream single-cell analysis tasks. The tutorials demonstrate practical applications including cell type annotation, gene function prediction, batch effect correction, perturbation analysis, and long non-coding RNA identification. Each application leverages CellFM's pre-trained foundation model capabilities through different fine-tuning strategies or zero-shot inference approaches.

For information about the core CellFM architecture and model components, see [Core Architecture](#2). For details on training CellFM from scratch, see [Training CellFM](#4). For gene embedding extraction procedures, see [Gene Embeddings](#5).

## Application Architecture Overview

The following diagram illustrates the overall architecture for CellFM applications:

```mermaid
graph TB
    subgraph "Data Input"
        H5AD["H5AD Files<br/>train.h5ad, test.h5ad"]
        CSV["Gene Reference<br/>expand_gene_info.csv"]
        EMB["Pre-computed Embeddings<br/>cellFM_embedding.pt"]
    end
    
    subgraph "Data Processing"
        SCrna["SCrna Class<br/>Data preprocessing"]
        Prepare["Prepare Class<br/>Sequence preparation"]
        Dataset["build_dataset()<br/>MindSpore dataset creation"]
    end
    
    subgraph "Model Selection"
        Backbone["Backbone Class<br/>CellFM encoder"]
        Net["Net Class<br/>Classification head"]
        MLP["MLP_GO Class<br/>Gene function predictor"]
    end
    
    subgraph "Training Strategies"
        Finetune["Full Fine-tuning<br/>All parameters trainable"]
        LoRA["LoRA Fine-tuning<br/>Low-rank adaptation"]
        Zeroshot["Zero-shot<br/>Frozen backbone"]
    end
    
    subgraph "Applications"
        CellAnnot["Cell Type Annotation"]
        GeneFun["Gene Function Prediction"]
        BatchInt["Batch Integration"]
        Perturb["Perturbation Analysis"]
        lncRNA["lncRNA Identification"]
    end
    
    H5AD --> SCrna
    CSV --> SCrna
    EMB --> MLP
    SCrna --> Prepare
    Prepare --> Dataset
    
    Dataset --> Backbone
    Backbone --> Net
    Backbone --> MLP
    
    Net --> Finetune
    Net --> LoRA
    Net --> Zeroshot
    
    Finetune --> CellAnnot
    LoRA --> CellAnnot
    Zeroshot --> CellAnnot
    MLP --> GeneFun
    Net --> BatchInt
    Net --> Perturb
    Backbone --> lncRNA
```

Sources: [readme.md:71-95](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:98-104](), [tutorials/MulticlassGeneFunction.ipynb:73-121]()

## Common Data Processing Pipeline

All CellFM applications share a common data preprocessing workflow implemented through key classes:

### Data Loading and Preprocessing

The `SCrna` class handles the core data preprocessing pipeline:

```mermaid
graph LR
    subgraph "SCrna Class Pipeline"
        Load["read_h5ad()<br/>Load train/test splits"]
        Gene["Gene Intersection<br/>expand_gene_info.csv mapping"]
        Norm["Normalization<br/>CPM + log1p transformation"]
        Label["Label Encoding<br/>Category codes assignment"]
    end
    
    subgraph "Prepare Class Pipeline"
        Sep["seperate()<br/>Non-zero separation"]
        Sample["sample()<br/>Sequence sampling"]
        Compress["compress()<br/>Data compression"]
        Mask["attn_mask()<br/>Attention mask creation"]
        Pad["pad_zero()<br/>Zero padding"]
    end
    
    Load --> Gene
    Gene --> Norm
    Norm --> Label
    Label --> Sep
    Sep --> Sample
    Sample --> Compress
    Compress --> Mask
    Mask --> Pad
```

The preprocessing follows this pattern across all tutorials:
- Gene mapping using [csv/expand_gene_info.csv]() reference data
- CPM normalization to 10,000 counts per cell
- Log1p transformation for variance stabilization
- Sequence preparation with configurable length limits

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:193-229](), [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:193-229](), [data_process.py]()

## Cell Type Annotation

Cell type annotation represents the primary application of CellFM, supporting both fine-tuning and zero-shot approaches through the `annotation_model` module.

### Fine-tuning Approach

The fine-tuning strategy updates all model parameters:

```mermaid
graph TB
    subgraph "Model Architecture"
        PreTrained["Pre-trained Weights<br/>CellFM_80M_weight.ckpt"]
        BackboneModel["Backbone Class<br/>CellFM encoder layers"]
        NetModel["Net Class<br/>Classification head"]
    end
    
    subgraph "Training Configuration"
        FullTrain["All Parameters Trainable<br/>No freezing applied"]
        Optimizer["Adam Optimizer<br/>lr=1e-4, weight_decay=1e-5"]
        LossFunc["NLL Loss<br/>Cross-entropy classification"]
    end
    
    subgraph "Data Flow"
        TrainLoader["Training DataLoader<br/>batch_size=16"]
        TestLoader["Test DataLoader<br/>batch_size=1"]
        Metrics["annote_metric<br/>Accuracy computation"]
    end
    
    PreTrained --> BackboneModel
    BackboneModel --> NetModel
    NetModel --> FullTrain
    FullTrain --> Optimizer
    TrainLoader --> NetModel
    TestLoader --> Metrics
```

Key implementation details:
- Uses `Model` wrapper from MindSpore training framework
- Checkpoint saving with `ModelCheckpoint` callback
- Configurable LoRA fine-tuning via `cfg.lora` parameter

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:441-506](), [annotation_model.py]()

### Zero-shot Approach

The zero-shot strategy freezes the backbone and only trains the classification head:

```mermaid
graph TB
    subgraph "Model Freezing Strategy"
        BackboneFrozen["Backbone Parameters<br/>requires_grad = False"]
        HeadTrainable["Classification Head<br/>Trainable parameters only"]
        FreezeFn["freeze_module()<br/>Parameter freezing utility"]
    end
    
    subgraph "Training Efficiency"
        ReducedParams["Reduced Parameter Count<br/>Only head weights updated"]
        FasterTrain["Faster Training<br/>Fewer gradient computations"]
        LessMemory["Lower Memory Usage<br/>No backbone gradients"]
    end
    
    FreezeFn --> BackboneFrozen
    BackboneFrozen --> ReducedParams
    ReducedParams --> FasterTrain
    FasterTrain --> LessMemory
```

The `freeze_module` function implements selective parameter freezing:

Sources: [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:131-138](), [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:471-472]()

## Gene Function Prediction

Gene function prediction uses a multi-layer perceptron architecture with pre-computed gene embeddings from CellFM.

### Binary and Multi-class Classification

The `MLP_GO` model architecture supports both binary and multi-class gene function prediction:

```mermaid
graph TB
    subgraph "Input Processing"
        GeneEmb["Gene Embeddings<br/>cellFM_embedding.pt"]
        GeneIdx["Gene Indices<br/>HGNC standardized"]
        LabelMap["Function Labels<br/>GO term mappings"]
    end
    
    subgraph "MLP_GO Architecture"
        InputBlock["Input Block<br/>LayerNorm + Linear + SiLU"]
        HiddenBlock["Hidden Blocks<br/>Configurable depth"]
        OutputBlock["Output Block<br/>Multi-layer classifier"]
    end
    
    subgraph "Training Process"
        BCELoss["BCEWithLogitsLoss<br/>Multi-label classification"]
        Optimizer["Adam Optimizer<br/>lr=1e-4"]
        Metrics["AUPR + F1 Score<br/>Performance evaluation"]
    end
    
    GeneEmb --> InputBlock
    GeneIdx --> InputBlock
    InputBlock --> HiddenBlock
    HiddenBlock --> OutputBlock
    OutputBlock --> BCELoss
    BCELoss --> Optimizer
    OutputBlock --> Metrics
```

The `GOrna` dataset class handles gene-function mapping:
- Loads preprocessed gene-GO term associations
- Supports both protein-coding and non-coding genes
- Implements multi-hot encoding for multi-label classification

Sources: [tutorials/MulticlassGeneFunction.ipynb:52-121](), [tutorials/MulticlassGeneFunction.ipynb:184-208]()

## Batch Effect Correction

Batch integration leverages CellFM's learned representations to correct for technical batch effects while preserving biological variation.

Implementation follows the same `Net` architecture used for cell annotation but with modified loss functions optimized for batch correction objectives.

Sources: [readme.md:85-87]()

## Gene Perturbation Analysis

CellFM supports analysis of gene perturbation effects through specialized model architectures that incorporate perturbation tokens and predict expression changes.

The perturbation analysis workflow uses:
- Perturbation-aware attention mechanisms
- Expression change prediction heads
- Correlation-based evaluation metrics (PCC, R², MSE)

Sources: [readme.md:89-91]()

## Cell-type Specific lncRNA Identification

This application demonstrates CellFM's interpretability through attention weight analysis to identify cell-type-specific long non-coding RNAs.

### Attention Extraction Workflow

```mermaid
graph TB
    subgraph "Model Components"
        TrainedModel["Trained CellFM Model<br/>PBMC checkpoint"]
        QueryLayer["Cross-Retention Layers<br/>Attention computation"]
        Extractor["Model Extractor<br/>Backbone encoder"]
    end
    
    subgraph "Attention Analysis"
        AttnWeights["Attention Weights<br/>Gene importance scores"]
        GeneMask["Gene Masking<br/>Non-zero expression filter"]
        Ranking["Attention Ranking<br/>Per cell-type analysis"]
    end
    
    subgraph "Gene Classification"
        GeneInfo["Gene Metadata<br/>expand_gene_info.csv"]
        CodingFilter["Protein Coding Filter<br/>feature column analysis"]
        lncRNAIdent["lncRNA Identification<br/>High-attention non-coding"]
    end
    
    TrainedModel --> QueryLayer
    QueryLayer --> AttnWeights
    AttnWeights --> GeneMask
    GeneMask --> Ranking
    Ranking --> GeneInfo
    GeneInfo --> CodingFilter
    CodingFilter --> lncRNAIdent
```

The analysis extracts attention weights from the final cross-retention layer and identifies genes with high attention scores that are annotated as non-coding in the gene reference data.

Key findings from the tutorial show cell-type-specific enrichment of certain lncRNAs:
- MIR29A appears consistently across multiple cell types
- Cell-type-specific lncRNAs like HOTAIRM1 in immune cells
- Attention scores provide interpretable gene importance rankings

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:535-707](), [tutorials/IdentifyingCelltypelncRNAs.ipynb:641-647]()

## Tutorial Execution Patterns

All tutorials follow consistent execution patterns:

### Environment Setup
- MindSpore framework configuration with GPU/CPU device selection
- Random seed setting for reproducibility
- Import of core modules: `config`, `annotation_model`, `metrics`, `utils`, `data_process`

### Model Loading
- Pre-trained weight loading from checkpoint files
- Configuration object initialization with task-specific parameters
- Model instantiation with appropriate architecture classes

### Training Loop
- Dataset creation with `build_dataset()` function
- Training wrapper setup with `Wrapper` class
- Callback configuration for loss monitoring and checkpointing
- Model evaluation with task-specific metrics

This standardized approach ensures consistent results across different applications while allowing for task-specific customizations.

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:36-62](), [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:36-62](), [tutorials/MulticlassGeneFunction.ipynb:8-27]()

---