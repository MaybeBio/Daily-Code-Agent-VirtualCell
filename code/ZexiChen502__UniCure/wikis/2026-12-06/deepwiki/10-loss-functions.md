# Loss Functions

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [loss.py](loss.py)

</details>



This document covers the custom loss function implementations used in the UniCure training system. The loss functions are specifically designed for biological data characteristics and multimodal perturbation modeling.

For information about the broader training framework that uses these loss functions, see [Training Framework](#4.3.1). For details on LoRA parameter-efficient fine-tuning, see [LoRA Implementation](#4.3.3).

## Overview

The UniCure system implements two specialized loss functions in [loss.py]() to handle the unique challenges of transcriptomic drug response prediction:

| Loss Function | Purpose | Key Features |
|---------------|---------|--------------|
| `MMDLoss` | Distribution matching for unpaired perturbation data | Linear and RBF kernel support, handles domain adaptation |
| `WeightedMSELoss` | Gene expression prediction with biological weighting | Gene-specific weights, correlation penalty terms |

## Loss Function Architecture

```mermaid
graph TB
    subgraph "Loss Function Classes"
        MMDLoss["MMDLoss<br/>Distribution Matching"]
        WeightedMSELoss["WeightedMSELoss<br/>Gene Expression Prediction"]
    end
    
    subgraph "MMDLoss Components"
        LinearMMD["linear_mmd2()<br/>Linear kernel computation"]
        GaussianKernel["guassian_kernel()<br/>RBF kernel computation"]
        KernelParams["kernel_type, kernel_mul<br/>kernel_num, fix_sigma"]
    end
    
    subgraph "WeightedMSELoss Components"
        GeneWeights["Gene-specific weights<br/>Based on control difference"]
        CorrPenalty["Correlation penalty<br/>Gene relationship preservation"]
        LossParams["epsilon, penalty_alpha<br/>Regularization parameters"]
    end
    
    subgraph "Training Integration"
        Stage2["Stage 2: Perturbation Training<br/>Uses MMDLoss"]
        FineTuning["Fine-tuning Tasks<br/>Uses WeightedMSELoss"]
    end
    
    MMDLoss --> LinearMMD
    MMDLoss --> GaussianKernel
    MMDLoss --> KernelParams
    
    WeightedMSELoss --> GeneWeights
    WeightedMSELoss --> CorrPenalty
    WeightedMSELoss --> LossParams
    
    MMDLoss --> Stage2
    WeightedMSELoss --> FineTuning
```

**Sources**: [loss.py:1-76]()

## MMDLoss Implementation

The `MMDLoss` class implements Maximum Mean Discrepancy for distribution matching, crucial for handling unpaired perturbation data in the UniCure training pipeline.

### Core Architecture

```mermaid
graph LR
    subgraph "Input Data"
        Source["source<br/>Source distribution"]
        Target["target<br/>Target distribution"] 
    end
    
    subgraph "Kernel Selection"
        Linear["Linear Kernel<br/>linear_mmd2()"]
        RBF["RBF Kernel<br/>guassian_kernel()"]
    end
    
    subgraph "MMD Computation"
        LinearCompute["Delta mean computation<br/>torch.matmul(delta, delta.T)"]
        RBFCompute["Kernel matrix computation<br/>XX + YY - XY - YX"]
    end
    
    subgraph "Output"
        MMDValue["MMD Loss Value<br/>Scalar tensor"]
    end
    
    Source --> Linear
    Target --> Linear
    Source --> RBF
    Target --> RBF
    
    Linear --> LinearCompute
    RBF --> RBFCompute
    
    LinearCompute --> MMDValue
    RBFCompute --> MMDValue
```

**Sources**: [loss.py:5-51]()

### Kernel Methods

The `MMDLoss` class supports two kernel types:

**Linear Kernel** ([loss.py:32-36]()):
- Computes mean difference between distributions
- Formula: `(mean(source) - mean(target))^T × (mean(source) - mean(target))`
- Computationally efficient for high-dimensional gene expression data

**RBF (Gaussian) Kernel** ([loss.py:13-30]()):
- Uses multiple bandwidth parameters for kernel computation
- Adaptive bandwidth selection based on data distribution
- More flexible but computationally intensive

### Configuration Parameters

| Parameter | Type | Purpose | Default |
|-----------|------|---------|---------|
| `kernel_type` | str | Kernel selection ('linear' or 'rbf') | 'linear' |
| `kernel_mul` | float | Bandwidth multiplier for RBF kernel | 2.0 |
| `kernel_num` | int | Number of kernel bandwidths | 1 |
| `fix_sigma` | float | Fixed bandwidth (optional) | None |

**Sources**: [loss.py:6-11]()

## WeightedMSELoss Implementation

The `WeightedMSELoss` class implements a biologically-aware MSE loss that weights genes based on their expected perturbation response and preserves gene correlation structure.

### Weighting Strategy

```mermaid
graph TB
    subgraph "Input Processing"
        Outputs["outputs<br/>Model predictions"]
        Targets["targets<br/>Ground truth expression"]
        Control["control<br/>Baseline expression"]
    end
    
    subgraph "Weight Computation"
        GeneDiff["gene_diff = abs(targets - control)<br/>Per-gene perturbation magnitude"]
        NormDiff["Normalize by mean difference<br/>per sample"]
        Weights["Gene-specific weights<br/>Higher for responsive genes"]
    end
    
    subgraph "Loss Components"
        WeightedMSE["Weighted MSE<br/>weights * (outputs - targets)^2"]
        CorrPenalty["Correlation penalty<br/>||corrcoef(outputs) - corrcoef(targets)||^2"]
    end
    
    subgraph "Final Loss"
        TotalLoss["mse_loss + penalty_alpha * corr_penalty"]
    end
    
    Targets --> GeneDiff
    Control --> GeneDiff
    GeneDiff --> NormDiff
    NormDiff --> Weights
    
    Outputs --> WeightedMSE
    Targets --> WeightedMSE
    Weights --> WeightedMSE
    
    Outputs --> CorrPenalty
    Targets --> CorrPenalty
    
    WeightedMSE --> TotalLoss
    CorrPenalty --> TotalLoss
```

**Sources**: [loss.py:53-74]()

### Gene Weighting Mechanism

The weighting mechanism prioritizes genes that show significant perturbation response:

```python
gene_diff = torch.abs(targets - control)
weights = (gene_diff / (gene_diff.mean(dim=1, keepdim=True) + epsilon)).detach()
```

This approach ([loss.py:61-62]()):
- Computes absolute difference from control for each gene
- Normalizes by per-sample mean difference 
- Adds epsilon for numerical stability
- Uses `.detach()` to prevent gradient flow through weights

### Correlation Preservation

The correlation penalty term maintains gene co-expression relationships:

```python
output_corr = torch.corrcoef(outputs.T)
target_corr = torch.corrcoef(targets.T)
corr_penalty = torch.mean((output_corr - target_corr) ** 2)
```

This mechanism ([loss.py:68-72]()) ensures the model preserves biological gene interaction patterns during perturbation prediction.

**Sources**: [loss.py:67-74]()

## Training Pipeline Integration

```mermaid
graph TB
    subgraph "Training Stages"
        Stage1["Stage 1: Original State<br/>Standard loss functions"]
        Stage2["Stage 2: Perturbation<br/>MMDLoss for distribution matching"]
        FineTune["Fine-tuning<br/>WeightedMSELoss for expression"]
    end
    
    subgraph "Loss Function Usage"
        MMDUsage["MMDLoss<br/>- Unpaired data alignment<br/>- Domain adaptation<br/>- Distribution matching"]
        WSEUsage["WeightedMSELoss<br/>- Gene expression prediction<br/>- Biological weighting<br/>- Correlation preservation"]
    end
    
    subgraph "Data Types"
        Unpaired["Unpaired perturbation data<br/>Different cell types/conditions"]
        Paired["Paired expression data<br/>Control vs. perturbed"]
    end
    
    Stage2 --> MMDUsage
    FineTune --> WSEUsage
    
    Unpaired --> MMDUsage
    Paired --> WSEUsage
    
    MMDUsage --> Stage2
    WSEUsage --> FineTune
```

**Sources**: [loss.py:1-76]()

The loss functions integrate into the UniCure training pipeline at specific stages:

- **MMDLoss**: Used during perturbation modeling to handle unpaired data from different experimental conditions
- **WeightedMSELoss**: Applied during fine-tuning tasks where paired control-perturbation data is available

Both loss functions are designed to handle the biological characteristics of transcriptomic data, including high dimensionality, sparse perturbation effects, and preserved gene co-expression relationships.

---