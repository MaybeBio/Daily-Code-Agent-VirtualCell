# Fine-tuning and Batch Correction

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)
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

</details>



## Purpose and Scope

This document describes the fine-tuning and batch correction capabilities of scPRINT-2, specifically the `FinetuneBatchClass` task. This task enables:

1. **Fine-tuning** pre-trained models on new datasets or specific cell populations
2. **Batch effect removal** using Maximum Mean Discrepancy (MMD) loss to reduce technical variation
3. **Task-specific optimization** for improved cell type classification on target datasets

For general cell embedding without fine-tuning, see [Cell Embedding and Classification](#5.2). For initial model training, see [Pretraining](#6.2).

---

## Overview

Batch effects are systematic technical variations in single-cell data that arise from differences in sample processing, sequencing runs, or experimental conditions rather than true biological variation. These effects can obscure biological signals and complicate downstream analysis.

The `FinetuneBatchClass` task addresses this by:

- **Adapting** pre-trained scPRINT-2 models to new datasets through supervised fine-tuning
- **Removing batch effects** by constraining cell embeddings to be invariant across batches using MMD loss
- **Preserving biological signal** through simultaneous classification objectives that maintain cell type information
- **Evaluating results** using standard batch correction metrics from scib_metrics

Sources: [scprint2/tasks/finetune.py:1-282]()

---

## System Architecture

```mermaid
graph TB
    subgraph "Input Data"
        AnnData["AnnData Object<br/>with batch labels"]
        BatchKey["batch_key<br/>obs column"]
        PredictKeys["predict_keys<br/>obs columns"]
    end
    
    subgraph "FinetuneBatchClass"
        Init["__init__()<br/>Configure parameters"]
        Preprocess["Preprocessor<br/>Normalize + filter"]
        Dataset["SimpleAnnDataset<br/>+ KNN neighbors"]
        Collator["Collator<br/>Batch preparation"]
        DataLoader["DataLoader<br/>Multi-worker"]
    end
    
    subgraph "Model Components"
        PretrainedModel["scPRINT2 Model<br/>Pre-trained weights"]
        FreezeLogic{"ft_mode?"}
        XpressorMode["xpressor mode<br/>Freeze transformer<br/>Train decoders only"]
        FullMode["full mode<br/>Train all parameters"]
    end
    
    subgraph "Training Loop"
        Forward["Forward Pass<br/>Get embeddings"]
        ClassLoss["Classification Loss<br/>Cross-entropy"]
        MMDLoss["MMD Loss<br/>Batch invariance"]
        TotalLoss["Weighted Total Loss"]
        Backward["Backward + Optimize"]
    end
    
    subgraph "Output"
        FinetunedModel["Fine-tuned Model<br/>Reduced batch effects"]
        Embeddings["Batch-corrected<br/>Cell Embeddings"]
        Metrics["scib_metrics<br/>ASW, kBET, iLISI"]
    end
    
    AnnData --> Preprocess
    BatchKey --> Init
    PredictKeys --> Init
    
    Init --> Preprocess
    Preprocess --> Dataset
    Dataset --> Collator
    Collator --> DataLoader
    
    PretrainedModel --> FreezeLogic
    FreezeLogic -->|xpressor| XpressorMode
    FreezeLogic -->|full| FullMode
    
    DataLoader --> Forward
    XpressorMode --> Forward
    FullMode --> Forward
    
    Forward --> ClassLoss
    Forward --> MMDLoss
    ClassLoss --> TotalLoss
    MMDLoss --> TotalLoss
    TotalLoss --> Backward
    Backward --> Forward
    
    Backward --> FinetunedModel
    FinetunedModel --> Embeddings
    Embeddings --> Metrics
```

**Diagram: Fine-tuning and Batch Correction Pipeline**

Sources: [scprint2/tasks/finetune.py:28-282](), [scprint2/model/model.py:35-262]()

---

## FinetuneBatchClass Parameters

The `FinetuneBatchClass` task is configured through several key parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `batch_key` | str | "batch" | Column in `adata.obs` indicating batch labels |
| `predict_keys` | List[str] | ["cell_type_ontology_term_id"] | Classification targets for supervised fine-tuning |
| `max_len` | int | 5000 | Maximum number of genes per cell |
| `learn_batches_on` | Optional[str] | None | Key to learn new batch embeddings (e.g., for new species) |
| `do_mmd_on` | Optional[str] | None | Embedding type to apply MMD loss on (e.g., "cell_type_ontology_term_id") |
| `num_workers` | int | 8 | Data loader worker processes |
| `batch_size` | int | 16 | Training batch size |
| `num_epochs` | int | 8 | Number of fine-tuning epochs |
| `lr` | float | 0.0002 | Learning rate |
| `ft_mode` | str | "xpressor" | Fine-tuning mode: "xpressor" or "full" |
| `frac_train` | float | 0.8 | Fraction of data for training (rest for validation) |
| `loss_scalers` | dict | {} | Custom weights for loss components |
| `use_knn` | bool | True | Use k-nearest neighbors for metacell aggregation |

Sources: [scprint2/tasks/finetune.py:28-65]()

---

## Fine-tuning Modes

scPRINT-2 supports two fine-tuning modes that control which model parameters are updated:

```mermaid
graph TB
    subgraph "xpressor Mode"
        XParams["Parameter Freezing"]
        XTransformer["Transformer Layers<br/>FROZEN ❄️"]
        XGeneEmb["Gene Encoder<br/>FROZEN ❄️"]
        XExprEnc["Expression Encoder<br/>FROZEN ❄️"]
        XPosEnc["Position Encoder<br/>FROZEN ❄️"]
        XDecoders["Decoders<br/>TRAINABLE 🔥"]
        XClassHeads["Classification Heads<br/>TRAINABLE 🔥"]
        
        XParams --> XTransformer
        XParams --> XGeneEmb
        XParams --> XExprEnc
        XParams --> XPosEnc
        XParams --> XDecoders
        XParams --> XClassHeads
    end
    
    subgraph "full Mode"
        FParams["Parameter Updates"]
        FTransformer["Transformer Layers<br/>TRAINABLE 🔥"]
        FGeneEmb["Gene Encoder<br/>TRAINABLE/FROZEN*"]
        FExprEnc["Expression Encoder<br/>TRAINABLE 🔥"]
        FPosEnc["Position Encoder<br/>TRAINABLE 🔥"]
        FDecoders["Decoders<br/>TRAINABLE 🔥"]
        FClassHeads["Classification Heads<br/>TRAINABLE 🔥"]
        
        FParams --> FTransformer
        FParams --> FGeneEmb
        FParams --> FExprEnc
        FParams --> FPosEnc
        FParams --> FDecoders
        FParams --> FClassHeads
    end
    
    subgraph "Use Cases"
        XCase["xpressor:<br/>- Limited data<br/>- Similar to training domain<br/>- Faster convergence<br/>- Lower memory"]
        FCase["full:<br/>- Abundant data<br/>- Different from training<br/>- Maximum adaptation<br/>- Higher memory"]
    end
```

**Diagram: Fine-tuning Mode Comparison**

### xpressor Mode

In `xpressor` mode, only the decoder and classification head parameters are updated. The core transformer and encoder weights remain frozen. This approach:

- **Requires less memory** - Only decoder gradients are computed
- **Trains faster** - Fewer parameters to optimize
- **Works well with limited data** - Prevents overfitting to small datasets
- **Preserves learned representations** - Maintains pre-trained feature extractors

The implementation freezes parameters by setting `requires_grad=False`:

```python
# Line 152-168 in finetune.py
if self.ft_mode == "xpressor":
    for param in model.transformer.parameters():
        param.requires_grad = False
    for param in model.expr_encoder.parameters():
        param.requires_grad = False
    # ... freeze other encoders ...
```

### full Mode

In `full` mode, all model parameters except optionally frozen gene embeddings are updated:

- **Maximum adaptation capacity** - Can learn task-specific features throughout the network
- **Better for domain shift** - When target data differs significantly from pre-training
- **Requires more data** - Needs sufficient samples to avoid overfitting
- **Higher computational cost** - Full backpropagation through all layers

Gene embeddings may remain frozen if `model.freeze_embeddings=True` or if using memory-mapped embeddings.

Sources: [scprint2/tasks/finetune.py:152-178]()

---

## Batch Effect Removal with MMD Loss

### Maximum Mean Discrepancy (MMD)

MMD loss measures the distance between distributions by comparing their mean embeddings in a reproducing kernel Hilbert space (RKHS). For batch correction, it enforces that cell embeddings from different batches have similar distributions.

```mermaid
graph LR
    subgraph "Batch A"
        A1["Cell 1"]
        A2["Cell 2"]
        A3["Cell 3"]
        AMean["Mean Embedding<br/>μ_A"]
    end
    
    subgraph "Batch B"
        B1["Cell 1"]
        B2["Cell 2"]
        B3["Cell 3"]
        BMean["Mean Embedding<br/>μ_B"]
    end
    
    subgraph "MMD Loss"
        Distance["||μ_A - μ_B||²<br/>Minimize difference"]
        Kernel["RBF Kernel<br/>k(x,y) = exp(-||x-y||²/2σ²)"]
    end
    
    A1 --> AMean
    A2 --> AMean
    A3 --> AMean
    
    B1 --> BMean
    B2 --> BMean
    B3 --> BMean
    
    AMean --> Distance
    BMean --> Distance
    Distance --> Kernel
```

**Diagram: MMD Loss for Batch Effect Removal**

### Mathematical Formulation

The MMD loss between two batches is computed as:

```
MMD²(P, Q) = E[k(x,x')] - 2E[k(x,y)] + E[k(y,y')]
```

Where:
- `P`, `Q` are distributions of embeddings from two batches
- `k(·,·)` is a kernel function (typically RBF/Gaussian)
- `x, x'` are samples from batch P
- `y, y'` are samples from batch Q

The implementation uses an RBF kernel with bandwidth selection:

Sources: [scprint2/model/loss.py:285-309]()

### Application in Fine-tuning

MMD loss is applied to specific embedding types specified by `do_mmd_on`. Common choices:

| Embedding Type | Purpose |
|----------------|---------|
| `"cell_type_ontology_term_id"` | Remove batch effects from cell type embeddings |
| `"tissue_ontology_term_id"` | Harmonize tissue-specific embeddings |
| `"all"` | Apply to full cell embedding |

The loss is weighted and combined with classification loss:

```python
# From finetune.py training loop
total_loss = class_loss + mmd_scale * mmd_loss
```

The `mmd_scale` is typically 0.1-1.0 and can be customized via `loss_scalers` dictionary.

Sources: [scprint2/tasks/finetune.py:180-282]()

---

## Training Process

```mermaid
graph TB
    subgraph "Data Preparation"
        Split["Train/Val Split<br/>frac_train = 0.8"]
        TrainSet["Training Dataset"]
        ValSet["Validation Dataset"]
    end
    
    subgraph "Epoch Loop"
        TrainBatch["Load Training Batch"]
        Forward["Forward Pass"]
        GetEmbs["Extract Embeddings<br/>per do_mmd_on key"]
        CompClass["Compute Classification Loss"]
        CompMMD["Compute MMD Loss<br/>between batches"]
        WeightLoss["total_loss = class_loss +<br/>mmd_scale * mmd_loss"]
        Backward["Backward Pass"]
        UpdateParams["Update Parameters"]
        
        ValBatch["Load Validation Batch"]
        ValForward["Validation Forward"]
        ValMetrics["Compute Val Metrics<br/>F1, Accuracy"]
    end
    
    subgraph "Monitoring"
        TrackLoss["Track Loss History"]
        EarlyStop{"Validation<br/>improving?"}
        SaveBest["Save Best Model"]
    end
    
    Split --> TrainSet
    Split --> ValSet
    
    TrainSet --> TrainBatch
    TrainBatch --> Forward
    Forward --> GetEmbs
    GetEmbs --> CompClass
    GetEmbs --> CompMMD
    CompClass --> WeightLoss
    CompMMD --> WeightLoss
    WeightLoss --> Backward
    Backward --> UpdateParams
    UpdateParams --> TrainBatch
    
    ValSet --> ValBatch
    ValBatch --> ValForward
    ValForward --> ValMetrics
    ValMetrics --> TrackLoss
    
    TrackLoss --> EarlyStop
    EarlyStop -->|Yes| TrainBatch
    EarlyStop -->|No| SaveBest
```

**Diagram: Fine-tuning Training Loop**

### Training Algorithm

The fine-tuning process follows these steps:

1. **Data Split**: Divide dataset into training and validation sets based on `frac_train`
2. **Optimizer Setup**: Use AdamW with learning rate `lr`
3. **Epoch Loop**:
   - For each training batch:
     - Forward pass through model
     - Extract embeddings for each key in `predict_keys`
     - Compute classification loss (cross-entropy with hierarchy support)
     - If `do_mmd_on` specified, compute MMD loss between batches
     - Combine losses and backpropagate
     - Update parameters (subset determined by `ft_mode`)
   - Validation phase:
     - Evaluate on validation set
     - Compute metrics (F1, accuracy)
     - Track best model
4. **Model Selection**: Return model with best validation performance

Sources: [scprint2/tasks/finetune.py:180-282]()

### Loss Components

```mermaid
graph TB
    subgraph "Loss Components"
        ClassLoss["Classification Loss<br/>CrossEntropyLoss<br/>with hierarchy"]
        MMDLoss["MMD Loss<br/>Batch invariance"]
        RegLoss["Regularization<br/>Weight decay"]
    end
    
    subgraph "Weighting"
        ClassScale["class_scale<br/>from model or loss_scalers"]
        MMDScale["mmd_scale<br/>from loss_scalers"]
    end
    
    subgraph "Total Loss"
        Weighted["total_loss =<br/>class_scale * class_loss +<br/>mmd_scale * mmd_loss"]
    end
    
    ClassLoss --> ClassScale
    MMDLoss --> MMDScale
    ClassScale --> Weighted
    MMDScale --> Weighted
    RegLoss --> Weighted
```

**Diagram: Loss Function Composition**

The classification loss supports hierarchical ontologies (e.g., cell type hierarchies) using the `hierarchical_crossentropy` function, which applies penalties based on the semantic distance between predicted and true labels in the ontology tree.

Sources: [scprint2/tasks/finetune.py:180-282](), [scprint2/model/loss.py:154-229]()

---

## Evaluation with scib_metrics

The fine-tuned model is evaluated using the `scib_metrics` package, which provides standardized benchmarks for batch correction methods.

### Key Metrics

| Metric | Category | Description | Interpretation |
|--------|----------|-------------|----------------|
| **ASW_batch** | Batch Correction | Avg Silhouette Width for batch labels | Higher = better batch mixing |
| **ASW_label** | Bio Conservation | Avg Silhouette Width for cell type labels | Higher = better cell type separation |
| **iLISI** | Batch Correction | Integration Local Inverse Simpson's Index | Higher = better batch mixing |
| **cLISI** | Bio Conservation | Cell-type Local Inverse Simpson's Index | Higher = better cell type separation |
| **kBET** | Batch Correction | k-nearest neighbor Batch Effect Test | Higher = better batch mixing |
| **ARI** | Bio Conservation | Adjusted Rand Index for clustering | Higher = better preservation of structure |
| **NMI** | Bio Conservation | Normalized Mutual Information | Higher = better preservation |
| **Graph Connectivity** | Bio Conservation | Connectivity of KNN graph | Higher = better structure preservation |

### Metric Categories

```mermaid
graph TB
    subgraph "Batch Correction Metrics"
        BatchGoal["Goal: Remove technical<br/>variation between batches"]
        ASWBatch["ASW_batch<br/>Batch label silhouette"]
        iLISI["iLISI<br/>Local batch diversity"]
        kBET["kBET<br/>Batch mixing in KNN"]
        
        BatchGoal --> ASWBatch
        BatchGoal --> iLISI
        BatchGoal --> kBET
    end
    
    subgraph "Bio Conservation Metrics"
        BioGoal["Goal: Preserve biological<br/>signal and structure"]
        ASWLabel["ASW_label<br/>Cell type silhouette"]
        cLISI["cLISI<br/>Cell type locality"]
        ARI["ARI<br/>Clustering agreement"]
        GraphConn["Graph Connectivity<br/>Structure preservation"]
        
        BioGoal --> ASWLabel
        BioGoal --> cLISI
        BioGoal --> ARI
        BioGoal --> GraphConn
    end
    
    subgraph "Trade-off"
        Balance["Balance between<br/>batch correction and<br/>bio conservation"]
        OverCorrect["Over-correction:<br/>High batch metrics<br/>Low bio metrics"]
        UnderCorrect["Under-correction:<br/>Low batch metrics<br/>High bio metrics"]
        Optimal["Optimal:<br/>High batch metrics<br/>High bio metrics"]
        
        Balance --> OverCorrect
        Balance --> UnderCorrect
        Balance --> Optimal
    end
    
    ASWBatch --> Balance
    iLISI --> Balance
    ASWLabel --> Balance
    ARI --> Balance
```

**Diagram: scib_metrics Evaluation Framework**

### Computing Metrics

The evaluation is performed using the `Benchmarker` class from `scib_metrics`:

```python
from scib_metrics.benchmark import Benchmarker

bm = Benchmarker(
    adata,
    batch_key="batch",
    label_key="cell_type_ontology_term_id",
    embedding_obsm_keys=["scprint_emb"],
    bio_conservation_metrics=BioConservation(),
    batch_correction_metrics=BatchCorrection(),
)

results = bm.benchmark()
```

The `results` DataFrame contains all metric values, which can be compared against baseline methods (no integration, random shuffling) and other integration methods (Harmony, Seurat, scVI, etc.).

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:1-500]()

---

## Usage Example

### Basic Fine-tuning

```python
from scprint2 import scPRINT2
from scprint2.tasks import FinetuneBatchClass
import scanpy as sc

# Load pre-trained model
model = scPRINT2.load_from_checkpoint("path/to/checkpoint.ckpt")

# Load dataset with batch labels
adata = sc.read_h5ad("dataset.h5ad")
# adata.obs must contain:
#   - "batch" column with batch identifiers
#   - "cell_type_ontology_term_id" column with cell types

# Configure fine-tuning task
finetune_task = FinetuneBatchClass(
    batch_key="batch",
    predict_keys=["cell_type_ontology_term_id"],
    do_mmd_on="cell_type_ontology_term_id",  # Apply MMD to cell type embeddings
    ft_mode="xpressor",  # Freeze transformer, train decoders only
    num_epochs=8,
    batch_size=16,
    lr=0.0002,
)

# Run fine-tuning
finetuned_model = finetune_task(model, adata)

# Model is now adapted to the dataset with reduced batch effects
```

### Fine-tuning with Custom Loss Weights

```python
finetune_task = FinetuneBatchClass(
    batch_key="batch",
    predict_keys=["cell_type_ontology_term_id", "tissue_ontology_term_id"],
    do_mmd_on="cell_type_ontology_term_id",
    ft_mode="full",  # Train all parameters
    num_epochs=10,
    loss_scalers={
        "class": 1.0,      # Classification loss weight
        "mmd": 0.5,        # MMD loss weight (reduce if over-correcting)
    },
)

finetuned_model = finetune_task(model, adata)
```

### Fine-tuning for New Species

When adapting to a new species, use `learn_batches_on` to learn species-specific embeddings:

```python
finetune_task = FinetuneBatchClass(
    batch_key="batch",
    predict_keys=["cell_type_ontology_term_id"],
    learn_batches_on="organism_ontology_term_id",  # Learn organism embeddings
    do_mmd_on="cell_type_ontology_term_id",
    ft_mode="full",
    num_epochs=12,
)

# adata.obs["organism_ontology_term_id"] should contain new organism ID
finetuned_model = finetune_task(model, adata)
```

### Evaluating Batch Correction

```python
from scprint2.tasks import Embedder
from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection

# Generate embeddings with fine-tuned model
embedder = Embedder(
    pred_embedding=["cell_type_ontology_term_id"],
    doclass=True,
)
adata_embedded = embedder(finetuned_model, adata)

# Benchmark batch correction
bm = Benchmarker(
    adata_embedded,
    batch_key="batch",
    label_key="cell_type_ontology_term_id",
    embedding_obsm_keys=["scprint_emb_cell_type_ontology_term_id"],
    bio_conservation_metrics=BioConservation(),
    batch_correction_metrics=BatchCorrection(),
)

results = bm.benchmark()
print(results)

# Key metrics to check:
# - ASW_batch (higher is better, range -1 to 1)
# - ASW_label (higher is better)
# - iLISI (higher is better)
# - kBET (higher is better, range 0 to 1)
```

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:1-500](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb:1-500]()

---

## Implementation Details

### Class Structure

```mermaid
classDiagram
    class FinetuneBatchClass {
        +batch_key: str
        +predict_keys: List[str]
        +learn_batches_on: Optional[str]
        +do_mmd_on: Optional[str]
        +ft_mode: str
        +num_epochs: int
        +batch_size: int
        +lr: float
        +frac_train: float
        +loss_scalers: dict
        
        +__call__(model, adata) scPRINT2
        -_split_data(adata) Tuple
        -_setup_dataloaders(train, val) Tuple
        -_train_epoch(model, loader, optimizer)
        -_validate(model, loader) dict
        -_compute_mmd_loss(embeddings, batch_labels) Tensor
    }
    
    class scPRINT2 {
        +transformer: FlashTransformer
        +expr_encoder: ExprEncoder
        +gene_encoder: GeneEncoder
        +decoders: dict
        +class_scale: float
        
        +forward(batch) dict
        +freeze_parameters(mode: str)
    }
    
    class Preprocessor {
        +is_symbol: bool
        +force_preprocess: bool
        
        +__call__(adata) AnnData
    }
    
    class SimpleAnnDataset {
        +adata: AnnData
        +obs_labels: List[str]
        
        +__getitem__(idx) dict
    }
    
    class Collator {
        +max_len: int
        +organisms: List[str]
        
        +__call__(batch) dict
    }
    
    FinetuneBatchClass ..> scPRINT2 : fine-tunes
    FinetuneBatchClass ..> Preprocessor : uses
    FinetuneBatchClass ..> SimpleAnnDataset : uses
    FinetuneBatchClass ..> Collator : uses
```

**Diagram: FinetuneBatchClass Component Relationships**

Sources: [scprint2/tasks/finetune.py:28-282](), [scprint2/model/model.py:35-262]()

### Data Flow

The fine-tuning process transforms data through several stages:

1. **Preprocessing**: [scprint2/tasks/finetune.py:88-96]()
   - Quality control filtering
   - Gene vocabulary alignment
   - Expression normalization

2. **Dataset Creation**: [scprint2/tasks/finetune.py:98-110]()
   - Split into train/validation sets
   - Create `SimpleAnnDataset` instances
   - Optionally compute KNN neighbors for metacell aggregation

3. **Batch Collation**: [scprint2/tasks/finetune.py:112-125]()
   - Pad gene sequences to `max_len`
   - Encode categorical variables
   - Stack into tensors

4. **Forward Pass**: [scprint2/tasks/finetune.py:180-220]()
   - Gene and expression encoding
   - Transformer attention layers
   - Decoder predictions

5. **Loss Computation**: [scprint2/tasks/finetune.py:222-250]()
   - Classification loss per `predict_keys`
   - MMD loss if `do_mmd_on` specified
   - Combine with loss scalers

6. **Parameter Update**: [scprint2/tasks/finetune.py:252-270]()
   - Backpropagation
   - Optimizer step (AdamW)
   - Clip gradients if needed

Sources: [scprint2/tasks/finetune.py:80-282]()

### Memory Optimization

For large datasets or limited GPU memory:

- **Use xpressor mode** to reduce memory footprint
- **Reduce batch_size** (e.g., 8 or 16)
- **Reduce max_len** to process fewer genes per cell
- **Use gradient accumulation** (modify training loop)
- **Enable mixed precision** training (set model precision to "16-mixed")

---

## Common Pitfalls and Troubleshooting

### Over-correction

**Symptom**: High batch correction metrics (ASW_batch, iLISI) but low bio conservation metrics (ASW_label, ARI)

**Solution**:
- Reduce `mmd_scale` in `loss_scalers` (e.g., from 1.0 to 0.3)
- Decrease `num_epochs` to prevent over-fitting to batch invariance
- Ensure sufficient cells per cell type in each batch

### Under-correction

**Symptom**: Low batch correction metrics but high bio conservation metrics

**Solution**:
- Increase `mmd_scale` in `loss_scalers`
- Use `ft_mode="full"` for stronger adaptation
- Increase `num_epochs` for longer training

### Poor Classification Performance

**Symptom**: Low F1 scores during validation

**Solution**:
- Check label quality in `predict_keys` columns
- Increase `class_scale` relative to `mmd_scale`
- Use hierarchical labels if available
- Ensure model has seen similar cell types during pre-training

### Out of Memory Errors

**Solution**:
- Reduce `batch_size`
- Use `ft_mode="xpressor"` instead of "full"
- Reduce `max_len` (number of genes)
- Enable gradient checkpointing in model

Sources: [scprint2/tasks/finetune.py:28-282]()

---

## Comparison with Other Methods

scPRINT-2 batch correction via `FinetuneBatchClass` differs from other methods:

| Method | Approach | Pros | Cons |
|--------|----------|------|------|
| **FinetuneBatchClass** | Fine-tune foundation model with MMD loss | - Preserves pre-trained knowledge<br/>- Flexible loss weighting<br/>- Supervised classification | - Requires labels<br/>- Computational cost |
| **Harmony** | Linear correction in PCA space | - Fast<br/>- No labels needed | - Linear assumptions<br/>- Limited to PCA |
| **scVI** | VAE with batch covariate | - Probabilistic<br/>- Generative model | - Training from scratch<br/>- No pre-trained knowledge |
| **Seurat CCA** | Canonical correlation analysis | - Well-established<br/>- Integrates well with Seurat | - Pairwise integration<br/>- Computationally intensive |
| **Combat** | Linear batch effect removal | - Fast<br/>- Works on expression | - Strong assumptions<br/>- No embeddings |

The key advantage of `FinetuneBatchClass` is leveraging scPRINT-2's pre-trained representations, which encode biological priors from 350M+ cells, while adapting to dataset-specific batch effects.

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:1-1000]()

---

## Related Tasks

- **[Cell Embedding and Classification](#5.2)**: For zero-shot embedding without fine-tuning
- **[Fine-tuning Strategies](#6.3)**: General fine-tuning approaches beyond batch correction
- **[Batch Correction Metrics](#10.3)**: Detailed explanation of scib_metrics evaluation

---