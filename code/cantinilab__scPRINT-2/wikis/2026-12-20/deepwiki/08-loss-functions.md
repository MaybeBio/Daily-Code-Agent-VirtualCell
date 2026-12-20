# Loss Functions

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/ablation_study.yml](config/ablation_study.yml)
- [config/base_v2.yml](config/base_v2.yml)
- [scprint2/model/encoders.py](scprint2/model/encoders.py)
- [scprint2/model/loss.py](scprint2/model/loss.py)
- [scprint2/model/model.py](scprint2/model/model.py)
- [scprint2/model/utils.py](scprint2/model/utils.py)
- [scprint2/tasks/cell_emb.py](scprint2/tasks/cell_emb.py)
- [scprint2/tasks/denoise.py](scprint2/tasks/denoise.py)
- [scprint2/tasks/finetune.py](scprint2/tasks/finetune.py)
- [scprint2/tasks/generate.py](scprint2/tasks/generate.py)
- [scprint2/tasks/grn.py](scprint2/tasks/grn.py)
- [scprint2/tasks/impute.py](scprint2/tasks/impute.py)
- [scprint2/tokenizers/protein_embedder.py](scprint2/tokenizers/protein_embedder.py)
- [scprint2/utils/utils.py](scprint2/utils/utils.py)
- [slurm/submit.sh](slurm/submit.sh)

</details>



This page documents the loss functions used in scPRINT-2 for training and fine-tuning. These losses enable the model to learn meaningful representations of single-cell expression data through multiple complementary objectives.

For information about how these losses are applied during training, see [Training](#6). For model architecture details, see [Core Model Architecture](#3).

## Overview

scPRINT-2 employs a composite loss function combining multiple objectives:

1. **Expression Reconstruction**: ZINB, NB, or MSE losses for predicting gene expression
2. **Classification**: Hierarchical multi-label classification with ontology awareness
3. **Contrastive Learning**: Cell embedding similarity objectives (CCE and ECS)
4. **Regularization**: Batch effect correction (MMD, adversarial) and VAE compression (KL divergence)

Each loss component is scaled by a configurable weight, allowing flexible training objectives for different tasks.

### Loss Function Architecture

```mermaid
graph TB
    subgraph "Model Outputs"
        ExprOut["Expression Decoder<br/>μ, θ, π"]
        ClsOut["Classification Heads<br/>logits per class"]
        CellEmb["Cell Embeddings<br/>compressed representations"]
    end
    
    subgraph "Expression Losses"
        ZINB["zinb()<br/>Zero-Inflated NB"]
        NB["nb()<br/>Negative Binomial"]
        MSE["mse()<br/>Mean Squared Error"]
        ExprChoice{{"zinb=True?"}}
        
        ExprChoice -->|Yes| ZINB
        ExprChoice -->|No, zinb_and_mse| ZINB
        ExprChoice -->|No, zinb_and_mse| MSE
        ExprChoice -->|No| MSE
    end
    
    subgraph "Classification Losses"
        HierCls["hierarchical_classification()<br/>BCE with hierarchy"]
        AdvOrg["Adversarial Organism<br/>reverse gradient"]
        AdvAssay["Adversarial Assay<br/>reverse gradient"]
    end
    
    subgraph "Contrastive Losses"
        CCE["contrastive_loss()<br/>NT-Xent / InfoNCE"]
        ECS["ecs()<br/>Elastic Cell Similarity"]
        ClassEmbd["class_embd_diss()<br/>Embedding dissimilarity"]
    end
    
    subgraph "Regularization"
        MMD["mmd()<br/>Maximum Mean Discrepancy"]
        VAEKL["VAE KL Divergence<br/>Gaussian regularization"]
    end
    
    subgraph "Total Loss"
        WeightedSum["Weighted Sum<br/>loss = Σ(scale_i × loss_i)"]
    end
    
    ExprOut --> ExprChoice
    ClsOut --> HierCls
    ClsOut --> AdvOrg
    ClsOut --> AdvAssay
    CellEmb --> CCE
    CellEmb --> ECS
    CellEmb --> ClassEmbd
    CellEmb --> MMD
    CellEmb --> VAEKL
    
    ZINB --> WeightedSum
    NB --> WeightedSum
    MSE --> WeightedSum
    HierCls --> WeightedSum
    AdvOrg --> WeightedSum
    AdvAssay --> WeightedSum
    CCE --> WeightedSum
    ECS --> WeightedSum
    ClassEmbd --> WeightedSum
    MMD --> WeightedSum
    VAEKL --> WeightedSum
    
    WeightedSum --> Optimizer["Optimizer<br/>AdamW"]
```

**Sources**: [scprint2/model/loss.py:1-700](), [scprint2/model/model.py:1160-1500]()

### Loss Scaling Configuration

Loss components are weighted using configurable scale parameters set in the model or config files:

| Loss Component | Scale Parameter | Default Value | Purpose |
|----------------|-----------------|---------------|---------|
| Expression | `1.0` | Always 1.0 | Base reconstruction |
| Classification | `class_scale` | 1.0-6.0 | Cell type prediction |
| CCE Contrastive | `cce_scale` | 0.0-0.3 | Cell embedding similarity |
| ECS | `ecs_scale` | 0.0-0.2 | Elastic cell similarity |
| Class Embedding Dissimilarity | `class_embd_diss_scale` | 0.0-0.3 | Class-specific embedding |
| MVC | `mvc_scale` | 0.0-1.0 | Multi-view coding |
| MMD | - | Variable | Batch correction |
| VAE KL | `vae_kl_scale` | 0.0-0.0005 | Compression regularization |
| Adversarial | `adv_class_scale` | 0.0-1.0 | Remove batch info |

**Sources**: [scprint2/model/model.py:266-307](), [config/base_v2.yml:31-45](), [config/ablation_study.yml:32-42]()

## Expression Reconstruction Losses

Expression reconstruction losses measure how well the model predicts gene expression values. scPRINT-2 primarily uses zero-inflated negative binomial (ZINB) distribution to model count data.

### Zero-Inflated Negative Binomial (ZINB)

The ZINB loss models gene expression as a mixture of:
1. **Structural zeros**: Genes truly not expressed (controlled by dropout parameter π)
2. **Negative binomial counts**: Expression levels for non-zero genes (parameterized by mean μ and dispersion θ)

```mermaid
graph LR
    subgraph "ZINB Distribution"
        Input["Target Counts<br/>x ∈ ℕ"]
        
        ZeroCheck{{"x = 0?"}}
        
        StructuralZero["P(structural zero)<br/>= sigmoid(π)"]
        NBZero["P(NB zero)<br/>= NB(0 | μ, θ)"]
        ZeroProb["P(x=0) = sigmoid(π) +<br/>(1-sigmoid(π))·NB(0)"]
        
        NonZero["P(x>0) = <br/>(1-sigmoid(π))·NB(x | μ, θ)"]
        
        Loss["ZINB Loss<br/>= -log P(x)"]
    end
    
    Input --> ZeroCheck
    ZeroCheck -->|Yes| StructuralZero
    ZeroCheck -->|Yes| NBZero
    StructuralZero --> ZeroProb
    NBZero --> ZeroProb
    ZeroProb --> Loss
    
    ZeroCheck -->|No| NonZero
    NonZero --> Loss
```

**Implementation**: The `zinb()` function computes the negative log-likelihood:

```python
def zinb(target, mu, theta, pi, eps=1e-4, mask=False) -> Tensor:
    """
    Zero-inflated negative binomial loss.
    
    Args:
        target: Ground truth counts [batch, genes]
        mu: Mean parameter (positive support) [batch, genes]
        theta: Dispersion parameter (positive support) [batch, genes]
        pi: Zero-inflation logits (real support) [batch, genes]
    """
```

The loss combines:
- **Case x=0**: `softplus(π + θ·log(θ) - log(θ+μ)) - softplus(-π)`
- **Case x>0**: `-softplus(-π) + π·θ·log(θ) - log(θ+μ) + x·log(μ) - log(θ+μ) + lgamma(x+θ) - lgamma(θ) - lgamma(x+1)`

**Sources**: [scprint2/model/loss.py:109-158]()

### Negative Binomial (NB)

A simpler variant without zero-inflation, used when `zinb=False`:

```python
def nb(target, mu, theta, eps=1e-4) -> Tensor:
    """
    Negative binomial loss without zero-inflation.
    
    Returns: -mean(θ·log(θ) - log(θ+μ) + x·log(μ) - log(θ+μ) + lgamma(x+θ) - lgamma(θ) - lgamma(x+1))
    """
```

**Sources**: [scprint2/model/loss.py:62-89]()

### Mean Squared Error (MSE)

Used for normalized expression or when `zinb_and_mse=True`:

```python
def mse(input, target, mask=False) -> Tensor:
    """
    MSE on log-normalized expression:
    1. Log2(x + 1) transform
    2. Normalize to 10,000 counts per cell
    3. Compute MSE
    """
```

Can be combined with ZINB by setting `model.zinb_and_mse = True` in the training configuration.

**Sources**: [scprint2/model/loss.py:28-38](), [scprint2/model/model.py:278]()

### Masked Variants

All expression losses have masked variants that only compute loss on non-zero or specified positions:

- `masked_mse()`: MSE only on mask positions
- `masked_mae()`: Mean absolute error on mask
- `masked_nb()`: NB loss on mask

**Sources**: [scprint2/model/loss.py:15-59]()

## Classification Losses

Classification losses enable the model to predict cell annotations across multiple ontology classes simultaneously. The key innovation is hierarchical loss computation that respects ontology structures.

### Hierarchical Classification

The `hierarchical_classification()` function handles multi-label classification with ontology hierarchies:

```mermaid
graph TB
    subgraph "Input"
        Pred["Predictions<br/>logits [batch, n_labels]"]
        GT["Ground Truth<br/>labels [batch]"]
        Hierarchy["Label Hierarchy<br/>binary matrix [n_parents, n_labels]"]
    end
    
    subgraph "Processing"
        LeafLabels["Leaf Labels<br/>cl < n_labels"]
        ParentLabels["Parent Labels<br/>cl >= n_labels"]
        
        LeafProc["Direct BCE Loss<br/>weight = 1.0"]
        
        ParentProc["Expand to Children<br/>via hierarchy matrix"]
        WeightChildren["Weight by 1/√n_children"]
        ParentLoss["Logsumexp over children<br/>instead of max"]
    end
    
    subgraph "Output"
        BCE["Binary Cross Entropy<br/>with weights"]
    end
    
    Pred --> LeafLabels
    GT --> LeafLabels
    GT --> ParentLabels
    Hierarchy --> ParentProc
    
    LeafLabels --> LeafProc
    ParentLabels --> ParentProc
    ParentProc --> WeightChildren
    WeightChildren --> ParentLoss
    
    LeafProc --> BCE
    ParentLoss --> BCE
```

**Key features**:

1. **Leaf labels** (e.g., specific cell types): Standard binary cross-entropy with weight 1.0
2. **Parent labels** (e.g., "immune cell"): 
   - Uses hierarchy matrix to identify all children
   - Weights by `1/√n_children` to balance contribution
   - Computes `logsumexp` over children for differentiable aggregation
3. **Unknown labels** (`cl == -1`): Weight set to 0, excluded from loss

**Example**: For a label hierarchy where "T cell" (leaf) is a child of "lymphocyte" (parent):
- If ground truth is "T cell" (leaf): Direct BCE on that position
- If ground truth is "lymphocyte" (parent): BCE applied to logsumexp of ["T cell", "B cell", "NK cell"] predictions

**Sources**: [scprint2/model/loss.py:244-346]()

### Multi-Class Application

The model applies hierarchical classification to up to 9 ontology classes simultaneously:

| Class | Purpose | Typical # Labels |
|-------|---------|------------------|
| `cell_type_ontology_term_id` | Cell type annotation | ~100-1000 |
| `tissue_ontology_term_id` | Tissue of origin | ~50-200 |
| `disease_ontology_term_id` | Disease state | ~50-200 |
| `age_group` | Age category | ~10 |
| `assay_ontology_term_id` | Sequencing technology | ~20 |
| `self_reported_ethnicity_ontology_term_id` | Ethnicity | ~20 |
| `sex_ontology_term_id` | Biological sex | 2-3 |
| `organism_ontology_term_id` | Species | ~16 |
| `cell_culture` | Culture vs. primary | 2 |

The total classification loss is:
```
class_loss = class_scale × Σ(hierarchical_classification(pred[cls], gt[cls], hierarchy[cls]))
```

**Sources**: [scprint2/model/model.py:1235-1280](), [config/base_v2.yml:101-128]()

### Adversarial Classification

When `do_adv_cls=True`, the model adds adversarial losses to remove batch-specific information from cell type embeddings:

1. **Adversarial Organism Loss**: Tries to make cell type embeddings organism-agnostic
2. **Adversarial Assay Loss**: Tries to make embeddings assay-agnostic

These use gradient reversal during backpropagation.

**Sources**: [scprint2/model/model.py:575-598](), [scprint2/model/loss.py:348-397]()

## Contrastive Losses

Contrastive losses encourage the model to learn semantically meaningful cell embeddings by enforcing similarity constraints.

### NT-Xent Contrastive Loss (CCE)

The `contrastive_loss()` function implements the NT-Xent (Normalized Temperature-scaled Cross Entropy) loss, also known as InfoNCE:

```mermaid
graph LR
    subgraph "Contrastive Learning"
        Embed1["Cell Embeddings 1<br/>from noisy input"]
        Embed2["Cell Embeddings 2<br/>from different noise"]
        
        Similarity["Cosine Similarity Matrix<br/>S[i,j] = cos(e1[i], e2[j]) / τ"]
        
        Positive["Positive Pairs<br/>diagonal: (i, i)"]
        Negative["Negative Pairs<br/>off-diagonal: (i, j≠i)"]
        
        CrossEnt["Cross Entropy Loss<br/>-log(exp(S[i,i]) / Σ_j exp(S[i,j]))"]
    end
    
    Embed1 --> Similarity
    Embed2 --> Similarity
    Similarity --> Positive
    Similarity --> Negative
    Positive --> CrossEnt
    Negative --> CrossEnt
```

**Implementation**:
```python
def contrastive_loss(x, y, temperature=0.1) -> Tensor:
    """
    NT-Xent loss between two augmented views.
    
    - Positive pairs: x[i] and y[i] (same cell, different augmentation)
    - Negative pairs: x[i] and y[j] for all j ≠ i
    - Temperature τ controls distribution sharpness (lower = more confident)
    """
```

**In scPRINT-2**: Applied to cell embeddings from different dropout masks to encourage robustness to noise.

**Sources**: [scprint2/model/loss.py:181-216](), [scprint2/model/model.py:1380-1395]()

### Elastic Cell Similarity (ECS)

The `ecs()` function penalizes embeddings that are too similar, promoting diversity:

```python
def ecs(cell_emb, ecs_threshold=0.5) -> Tensor:
    """
    Elastic cell similarity loss.
    
    1. Compute cosine similarity between all cell pairs
    2. Mask diagonal (self-similarity)
    3. Only consider positive similarities
    4. Penalize: mean(1 - (cos_sim - threshold)²)
    
    Effect: Pushes similarities toward the threshold value
    """
```

**Purpose**: Prevents collapse where all embeddings become identical. The elastic penalty is minimal near the threshold (0.5) but increases quadratically as similarities move away.

**Sources**: [scprint2/model/loss.py:219-241]()

### Class Embedding Dissimilarity

An additional contrastive objective that encourages embeddings from different classes to be dissimilar:

```python
def class_embd_diss(cell_emb, labels, temperature=0.1) -> Tensor:
    """
    Maximize dissimilarity between embeddings of different classes.
    
    For each pair (i, j):
    - If same class: no penalty
    - If different class: encourage low cosine similarity
    """
```

Controlled by `class_embd_diss_scale` parameter.

**Sources**: [scprint2/model/loss.py:400-450](), [scprint2/model/model.py:1400-1410]()

## Regularization Losses

Regularization losses help the model learn generalizable representations and correct for technical artifacts.

### Maximum Mean Discrepancy (MMD)

The `mmd()` function computes Maximum Mean Discrepancy between distributions, used for batch effect correction:

```mermaid
graph TB
    subgraph "MMD for Batch Correction"
        Batch1["Batch 1 Embeddings<br/>e1 [n1, d]"]
        Batch2["Batch 2 Embeddings<br/>e2 [n2, d]"]
        
        K11["K(e1, e1)<br/>within-batch 1"]
        K22["K(e2, e2)<br/>within-batch 2"]
        K12["K(e1, e2)<br/>cross-batch"]
        
        MMDCalc["MMD² = mean(K11) +<br/>mean(K22) - 2·mean(K12)"]
        
        Loss["Minimize MMD<br/>→ batches indistinguishable"]
    end
    
    Batch1 --> K11
    Batch2 --> K22
    Batch1 --> K12
    Batch2 --> K12
    
    K11 --> MMDCalc
    K22 --> MMDCalc
    K12 --> MMDCalc
    
    MMDCalc --> Loss
```

**Kernels**: Supports multiple kernel types:
- `gaussian`: RBF kernel with bandwidth parameter
- `multiscale`: Multiple Gaussian kernels with different bandwidths
- `linear`: Linear kernel (dot product)

**Use case**: During fine-tuning for batch correction, MMD loss is applied to cell embeddings from different batches to make them indistinguishable while preserving biological variation.

**Sources**: [scprint2/model/loss.py:497-613](), [scprint2/tasks/finetune.py:287-310]()

### VAE KL Divergence

When using VAE-style compression (`compress_class_dim` specified), a KL divergence term regularizes the latent space:

```python
# Computed in VAEDecoder
mu, logvar = encoder(x)
kl_loss = -0.5 * (1 + logvar - mu.pow(2) - logvar.exp()).mean()
```

**Warm-up schedule**: KL weight increases linearly from 0 to `vae_kl_scale` over `vae_kl_warmup_steps` (default: 40,000 steps) to prevent posterior collapse.

**Sources**: [scprint2/model/decoders.py:200-250](), [scprint2/model/model.py:303-304](), [scprint2/model/model.py:1450-1460]()

### Adversarial Batch Correction

Gradient reversal layers remove batch information from cell type embeddings:

```python
class GradReverse(Function):
    """
    Reverses gradients during backprop:
    - Forward: identity
    - Backward: multiply gradients by -λ
    """
```

Applied to organism and assay decoders to make cell type embeddings batch-invariant.

**Sources**: [scprint2/model/loss.py:348-397]()

## Loss Computation in Training

### Training Step Flow

```mermaid
graph TB
    subgraph "Forward Pass"
        Input["Input Batch<br/>genes, expression, depth"]
        Noise["Apply Noise<br/>downsample_profile()"]
        Forward["model.forward()"]
        Outputs["Outputs<br/>expr_pred, cell_emb, class_pred"]
    end
    
    subgraph "Loss Computation"
        ExprLoss["Expression Loss<br/>zinb() or mse()"]
        ClsLoss["Classification Loss<br/>hierarchical_classification()"]
        ContLoss["Contrastive Loss<br/>contrastive_loss() + ecs()"]
        RegLoss["Regularization<br/>VAE KL, adversarial"]
        
        WeightScale["Apply Scale Factors<br/>class_scale, cce_scale, etc."]
        TotalLoss["Total Loss = Σ(scaled losses)"]
    end
    
    subgraph "Backward Pass"
        Backward["loss.backward()"]
        GradClip["Gradient Clipping<br/>max_norm=2.0-40.0"]
        OptimizerStep["optimizer.step()"]
    end
    
    Input --> Noise
    Noise --> Forward
    Forward --> Outputs
    
    Outputs --> ExprLoss
    Outputs --> ClsLoss
    Outputs --> ContLoss
    Outputs --> RegLoss
    
    ExprLoss --> WeightScale
    ClsLoss --> WeightScale
    ContLoss --> WeightScale
    RegLoss --> WeightScale
    
    WeightScale --> TotalLoss
    TotalLoss --> Backward
    Backward --> GradClip
    GradClip --> OptimizerStep
```

**Key implementation**: The `_get_loss()` method in the model computes the combined loss:

```python
def _get_loss(self, output, truth, class_truth):
    """
    Compute total loss from model outputs.
    
    Returns:
        loss: Total weighted loss
        expr_loss: Expression reconstruction component
        class_loss: Classification component
        contrastive_loss: Contrastive learning component
        reg_loss: Regularization component
    """
```

**Sources**: [scprint2/model/model.py:1160-1520]()

### Ablation Study Configuration

The ablation configuration explores different loss combinations:

```yaml
scprint_training:
  ecs_scale: 0          # Disable ECS
  cce_scale: 0          # Disable contrastive
  class_embd_diss_scale: 0.1
  class_scale: 6        # High classification weight
  vae_kl_scale: 0.0002
```

This allows systematic testing of each loss component's contribution to model performance.

**Sources**: [config/ablation_study.yml:32-42]()

## Loss Masking and Sampling

### Masking Strategy

Several mechanisms control which positions contribute to loss computation:

1. **Value masking**: For denoising tasks, mask random genes
2. **Zero masking**: Optionally ignore zero counts (`mask_zeros=True`)
3. **TF-weighted masking**: Preferentially mask transcription factors using `WeightedMasker`

```python
class WeightedMasker:
    """
    Masks genes with TF-weighted probabilities.
    
    Args:
        genes: Model gene vocabulary
        tf_weight: Relative weight for dropping non-TFs vs TFs
                  (e.g., 10 = 10x more likely to drop non-TF)
    """
```

**Sources**: [scprint2/model/utils.py:441-478](), [scprint2/model/model.py:337-344]()

### Noise Application

Training applies noise to create denoising objectives:

```python
def downsample_profile(mat, dropout, method='new'):
    """
    Simulate technical dropout by:
    1. Sampling zeros: Poisson(mat × dropout/2)
    2. Technical zeros: Bernoulli(dropout/2) for each gene
    
    Returns downsampled count matrix
    """
```

Controlled by `noise` parameter (list of dropout rates, e.g., `[0.6, 0.8]`).

**Sources**: [scprint2/model/utils.py:339-422](), [scprint2/model/model.py:1195-1215]()

## Summary

scPRINT-2's loss function architecture combines:

| Category | Functions | Purpose |
|----------|-----------|---------|
| **Expression** | `zinb()`, `nb()`, `mse()` | Reconstruct gene expression counts |
| **Classification** | `hierarchical_classification()` | Predict cell annotations with ontology awareness |
| **Contrastive** | `contrastive_loss()`, `ecs()` | Learn robust cell embeddings |
| **Regularization** | `mmd()`, VAE KL, adversarial | Batch correction and generalization |

The flexible weighting system allows task-specific optimization:
- **Pretraining**: High expression + moderate classification
- **Fine-tuning**: High classification + MMD for batch correction
- **Denoising**: Focus on expression reconstruction
- **Embedding**: Balance contrastive + classification

**Sources**: [scprint2/model/loss.py:1-700](), [scprint2/model/model.py:266-307](), [scprint2/model/model.py:1160-1520]()

---