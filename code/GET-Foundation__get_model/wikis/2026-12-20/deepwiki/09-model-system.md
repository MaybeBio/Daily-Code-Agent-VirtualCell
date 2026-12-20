# Model System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/model/model.py](get_model/model/model.py)
- [get_model/model/modules.py](get_model/model/modules.py)
- [get_model/model/pooling.py](get_model/model/pooling.py)
- [get_model/model/transformer.py](get_model/model/transformer.py)

</details>



This document describes the GET model architecture including the core neural network components, transformer modules, task-specific heads, and model variants. The model system provides a flexible framework for multi-modal genomic prediction tasks including gene expression, chromatin accessibility, and Hi-C contact maps.

For information about training and inference workflows, see [Training and Inference](#5). For configuration management, see [Configuration System](#6).

## Architecture Overview

The GET model system is built around a modular architecture with interchangeable components that can be combined for different genomic prediction tasks.

### Core Model Architecture

```mermaid
graph TB
    subgraph "BaseGETModel Framework"
        BaseGETModel["BaseGETModel<br/>Abstract Base Class"]
        
        BaseGETModel --> GETPretrain["GETPretrain<br/>Self-supervised pretraining"]
        BaseGETModel --> GETFinetune["GETFinetune<br/>Expression prediction"]
        BaseGETModel --> GETRegionFinetune["GETRegionFinetune<br/>Region-level models"]
        BaseGETModel --> GETChrombpNet["GETChrombpNet<br/>ATAC-seq prediction"]
    end
    
    subgraph "Core Components"
        MotifScanner["MotifScanner<br/>Conv1D motif detection"]
        RegionEmbed["RegionEmbed<br/>Feature embedding"]
        GETTransformer["GETTransformer<br/>Attention mechanism"]
    end
    
    subgraph "Pooling Modules"
        SplitPool["SplitPool<br/>Basic region pooling"]
        ATACSplitPool["ATACSplitPool<br/>ATAC integration"]
        ConvPool["ConvPool<br/>Dilated convolutions"]
    end
    
    subgraph "Task Heads"
        ExpressionHead["ExpressionHead<br/>Gene expression"]
        ATACHead["ATACHead<br/>Chromatin accessibility"]
        HiCHead["HiCHead<br/>Contact maps"]
        ContactMapHead["ContactMapHead<br/>2D contact prediction"]
    end
    
    GETPretrain --> MotifScanner
    GETPretrain --> ATACSplitPool
    GETPretrain --> RegionEmbed
    GETPretrain --> GETTransformer
    
    GETFinetune --> MotifScanner
    GETFinetune --> ATACSplitPool
    GETFinetune --> RegionEmbed
    GETFinetune --> GETTransformer
    GETFinetune --> ExpressionHead
    
    GETRegionFinetune --> RegionEmbed
    GETRegionFinetune --> GETTransformer
    GETRegionFinetune --> ExpressionHead
    
    GETChrombpNet --> MotifScanner
    GETChrombpNet --> ConvPool
```

**Sources:** [get_model/model/model.py:207-292](), [get_model/model/modules.py:41-80]()

### Model Data Flow

```mermaid
flowchart TD
    Input["Raw Genomic Data<br/>sequence, ATAC, motifs"] --> MotifScanner
    Input --> RegionEmbed
    
    MotifScanner --> ATACSplitPool
    ATACSplitPool --> RegionEmbed
    RegionEmbed --> GETTransformer
    
    GETTransformer --> ExpressionHead
    GETTransformer --> ATACHead
    GETTransformer --> HiCHead
    
    ExpressionHead --> Loss["GETLoss<br/>Multi-task loss"]
    ATACHead --> Loss
    HiCHead --> Loss
    
    Loss --> Metrics["RegressionMetrics<br/>pearson, spearman, r2"]
```

**Sources:** [get_model/model/model.py:340-430](), [get_model/model/model.py:125-198]()

## BaseGETModel Framework

The `BaseGETModel` class serves as the abstract foundation for all GET model variants, providing common functionality for loss computation, metrics calculation, and parameter management.

### Key Methods

| Method | Purpose | Location |
|--------|---------|----------|
| `get_input()` | Prepare input data from batch | Abstract method |
| `forward()` | Model forward pass | Abstract method |
| `before_loss()` | Format outputs for loss computation | Abstract method |
| `after_loss()` | Process loss for optimization | [get_model/model/model.py:238-244]() |
| `freeze_layers()` | Selective parameter freezing | [get_model/model/model.py:246-274]() |

### Configuration System

```mermaid
graph LR
    BaseGETModelConfig --> LossConfig
    BaseGETModelConfig --> MetricsConfig
    
    LossConfig --> GETLoss
    MetricsConfig --> RegressionMetrics
    
    GETLoss --> MNLLLoss
    GETLoss --> log1pMSELoss
    
    RegressionMetrics --> PearsonCorrCoef
    RegressionMetrics --> SpearmanCorrCoef
    RegressionMetrics --> MeanSquaredError
    RegressionMetrics --> R2Score
```

**Sources:** [get_model/model/model.py:200-212](), [get_model/model/model.py:102-111]()

## Core Neural Network Components

### MotifScanner

The `MotifScanner` module performs 1D convolution-based motif detection on genomic sequences using position weight matrices (PWMs) as initialization.

```python
# From get_model/model/modules.py:129-226
class MotifScanner(BaseModule):
    def __init__(self, cfg: MotifScannerConfig):
        self.motif = nn.Sequential(
            nn.Conv1d(4, self.num_kernel, 29, padding="same", bias=self.has_bias),
            nn.ReLU(),
        )
```

**Key Features:**
- **PWM Initialization**: Loads consensus motifs from MEME format files
- **Reverse Complement Support**: Optionally includes reverse complement motifs  
- **Learnable/Fixed**: Can be frozen for transfer learning or made trainable
- **Normalization**: Supports motif-specific mean/std normalization

**Sources:** [get_model/model/modules.py:129-226]()

### RegionEmbed

The `RegionEmbed` module transforms motif features into region-level embeddings for the transformer.

```python
# From get_model/model/modules.py:93-107
class RegionEmbed(BaseModule):
    def __init__(self, cfg: RegionEmbedConfig):
        self.embed = nn.Linear(cfg.num_features, cfg.embed_dim)
```

**Sources:** [get_model/model/modules.py:93-107]()

### GETTransformer

The core attention mechanism based on Vision Transformer architecture with genomics-specific modifications.

```mermaid
graph TD
    Input["Input Embeddings"] --> Block1["Block 1<br/>LayerNorm + Attention + MLP"]
    Block1 --> Block2["Block 2<br/>LayerNorm + Attention + MLP"]
    Block2 --> BlockN["Block N<br/>LayerNorm + Attention + MLP"]
    BlockN --> Norm["Final LayerNorm"]
    
    subgraph "Block Components"
        Attention["Multi-Head Attention<br/>with optional Flash Attention"]
        MLP["Feed-Forward Network<br/>GELU activation"]
        DropPath["Stochastic Depth<br/>Drop Path regularization"]
    end
```

**Variants:**
- `GETTransformer`: Standard transformer
- `GETTransformerWithContactMap`: Integrates Hi-C contact maps
- `GETTransformerWithContactMapOE`: Contact map with outer product
- `GETTransformerWithContactMapAxial`: Uses axial attention for 2D data

**Sources:** [get_model/model/transformer.py:301-368](), [get_model/model/transformer.py:370-427]()

## Pooling and Integration Modules

### ATACSplitPool

Integrates ATAC-seq signal with motif features through joint convolution and pooling operations.

```mermaid
graph TD
    MotifFeatures["Motif Features<br/>(B, L, 639)"] --> MotifPool["Region Pooling<br/>Mean pooling by peaks"]
    ATACSignal["ATAC Signal<br/>(B, L, 1)"] --> ATACConv["1D Convolution<br/>+ BatchNorm + ReLU"]
    
    MotifFeatures --> PatchPool1["Patch Pooling<br/>25bp windows"]
    ATACSignal --> PatchPool2["Patch Pooling<br/>25bp windows"]
    
    PatchPool1 --> Concat["Concatenate"]
    ATACConv --> Concat
    Concat --> JointConv["Joint Convolution<br/>+ BatchNorm + ReLU"]
    JointConv --> JointPool["Region Pooling<br/>Mean pooling by peaks"]
    
    MotifPool --> FinalConcat["Final Concatenation"]
    JointPool --> FinalConcat
    FinalConcat --> Output["Integrated Features<br/>(B, R, 639+joint_dim)"]
```

**Sources:** [get_model/model/modules.py:839-975](), [get_model/model/pooling.py:274-394]()

### ConvPool

Dilated convolution-based pooling for ChromBPNet-style models.

**Architecture:**
1. **Motif Projection**: Linear transformation to hidden dimensions
2. **Dilated Convolution Tower**: Series of dilated 1D convolutions with exponentially increasing dilation
3. **Profile Header**: Generates position-wise accessibility profiles  
4. **aTPM Header**: Predicts accessibility per million reads

**Sources:** [get_model/model/modules.py:722-812](), [get_model/model/pooling.py:176-272]()

## Model Variants

### Pre-training Models

```mermaid
graph TB
    subgraph "GETPretrain"
        PretrainInput["Masked Input<br/>sample_peak_sequence<br/>sample_track<br/>loss_mask"] --> MotifScan1["MotifScanner"]
        MotifScan1 --> ATACSplit1["ATACSplitPool"]
        ATACSplit1 --> RegionEmb1["RegionEmbed"]
        RegionEmb1 --> MaskToken["Mask Token<br/>Replacement"]
        MaskToken --> Transformer1["GETTransformer"]
        Transformer1 --> MaskHead["MaskHead<br/>Reconstruct masked regions"]
    end
    
    subgraph "GETRegionPretrain"
        RegionInput["Region Motifs<br/>region_motif<br/>mask"] --> RegionEmb2["RegionEmbed"]
        RegionEmb2 --> ClsToken["CLS Token<br/>Addition"]
        ClsToken --> MaskToken2["Mask Token<br/>Replacement"]
        MaskToken2 --> Transformer2["GETTransformer"]
        Transformer2 --> MaskHead2["MaskHead<br/>Reconstruct masked regions"]
    end
```

**Sources:** [get_model/model/model.py:316-372](), [get_model/model/model.py:499-543]()

### Fine-tuning Models

```mermaid
graph TB
    subgraph "Expression Prediction Models"
        GETFinetune["GETFinetune<br/>Sequence-level expression"]
        GETRegionFinetune["GETRegionFinetune<br/>Region-level expression"]
        GETFinetuneGBM["GETFinetuneGBM<br/>Expression + ATAC"]
    end
    
    subgraph "Contact Map Models"
        GETRegionFinetuneHiC["GETRegionFinetuneHiC<br/>Hi-C prediction"]
        GETRegionFinetuneExpHiCABC["GETRegionFinetuneExpHiCABC<br/>Expression + Hi-C + ABC"]
        DistanceContactMap["DistanceContactMap<br/>Distance-based baseline"]
    end
    
    subgraph "ATAC Models"
        GETChrombpNet["GETChrombpNet<br/>ChromBPNet-style"]
        GETRegionFinetuneATAC["GETRegionFinetuneATAC<br/>Region ATAC prediction"]
    end
```

**Sources:** [get_model/model/model.py:400-448](), [get_model/model/model.py:709-742](), [get_model/model/model.py:1129-1195]()

## Task-Specific Heads

### Expression Heads

The `ExpressionHead` predicts gene expression levels with optional ATAC integration.

```python
# Key implementation details
class ExpressionHead(BaseModule):
    def __init__(self, cfg: ExpressionHeadConfig):
        if self.use_atac:
            self.head = nn.Linear(cfg.embed_dim + 1, cfg.output_dim)
        else:
            self.head = nn.Linear(cfg.embed_dim, cfg.output_dim)
```

**Sources:** [get_model/model/modules.py:239-259]()

### Contact Map Heads

Multiple head types for predicting chromatin contact maps:

| Head Type | Purpose | Method |
|-----------|---------|--------|
| `HiCHead` | Hi-C contact prediction | OuterProductMean operation |
| `ContactMapHead` | 2D contact maps | Residual CNN layers |
| `DistanceContactHead` | Distance-based contacts | Simple CNN baseline |

**Sources:** [get_model/model/modules.py:364-374](), [get_model/model/modules.py:390-432](), [get_model/model/modules.py:441-465]()

### ATAC Heads

The `ATACHead` predicts chromatin accessibility with multi-layer perceptron architecture.

```python
class ATACHead(BaseModule):
    def __init__(self, cfg: ATACHeadConfig):
        self.fc1 = nn.Linear(cfg.embed_dim, cfg.hidden_dim)
        self.fc2 = nn.Linear(cfg.hidden_dim, cfg.output_dim)
        self.act = nn.GELU()
        self.drop1 = nn.Dropout(cfg.drop)
        self.drop2 = nn.Dropout(cfg.drop)
```

**Sources:** [get_model/model/modules.py:277-295]()

## Loss Functions and Metrics

### GETLoss System

The `GETLoss` class provides flexible multi-task loss computation with configurable components and weights.

```mermaid
graph LR
    GETLoss --> MNLLLoss["MNLLLoss<br/>Multinomial NLL"]
    GETLoss --> log1pMSELoss["log1pMSELoss<br/>Log-transformed MSE"]
    GETLoss --> CustomLoss["Custom Loss<br/>Instantiated from config"]
    
    subgraph "Loss Weighting"
        ComponentWeights["Component Weights<br/>loss.weights.exp<br/>loss.weights.atac"]
    end
    
    ComponentWeights --> GETLoss
```

**Key Methods:**
- `forward()`: Computes weighted loss components
- `freeze_component()`: Dynamically disable loss components

**Sources:** [get_model/model/model.py:125-158](), [get_model/model/model.py:25-100]()

### RegressionMetrics

Comprehensive metrics collection for model evaluation:

```python
class RegressionMetrics(nn.Module):
    def _get_metric(self, metric_name):
        if metric_name == 'pearson':
            return torchmetrics.PearsonCorrCoef()
        elif metric_name == 'spearman':
            return torchmetrics.SpearmanCorrCoef()
        elif metric_name == 'mse':
            return torchmetrics.MeanSquaredError()
        elif metric_name == 'r2':
            return torchmetrics.R2Score()
```

**Sources:** [get_model/model/model.py:160-198]()

---