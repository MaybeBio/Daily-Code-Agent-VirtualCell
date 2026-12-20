# Task System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Makefile](Makefile)
- [README.md](README.md)
- [docs/index.md](docs/index.md)
- [docs/tokenizers.md](docs/tokenizers.md)
- [mkdocs.yml](mkdocs.yml)
- [scprint2/__init__.py](scprint2/__init__.py)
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
- [tests/test_base.py](tests/test_base.py)

</details>



The Task System provides a modular, reusable interface layer between the scPRINT2 foundation model and specific biological analysis applications. Each task encapsulates data preprocessing, model inference configuration, and result post-processing for a particular analysis type, enabling zero-shot predictions and fine-tuning workflows without modifying the core model.

This page provides an architectural overview of the task system. For detailed documentation on specific tasks, see:
- [Denoising](#5.1) - Expression enhancement and data quality improvement
- [Cell Embedding and Classification](#5.2) - Cell representation learning and ontology prediction
- [Gene Regulatory Network Inference](#5.3) - Attention-based GRN extraction
- [Imputation](#5.4) - Missing gene expression prediction
- [Fine-tuning and Batch Correction](#5.5) - Model adaptation and batch effect removal
- [Generative Modeling](#5.6) - Expression synthesis from embeddings
- [Cross-Species Analysis](#5.7) - Gene vocabulary expansion for new organisms

For information about the core model architecture that tasks build upon, see [Core Model Architecture](#3).

## Task System Architecture

### Design Principles

The task system follows a callable class pattern where each task:
1. **Initializes** with task-specific configuration (batch size, gene selection strategy, output formats)
2. **Preprocesses** input AnnData objects and configures data loaders
3. **Configures** the model's prediction mode and output requirements
4. **Executes** inference by calling the model's `_predict()` or `_generate()` methods
5. **Postprocesses** raw model outputs into analysis-ready formats
6. **Returns** results as annotated AnnData objects with metrics

```mermaid
graph TB
    subgraph "Task Initialization"
        TaskConfig["Task Configuration<br/>(batch_size, max_len, etc.)"]
    end
    
    subgraph "Task Execution Flow"
        InputData["Input AnnData"]
        Preprocess["Data Preprocessing<br/>Gene Selection<br/>SimpleAnnDataset"]
        Collate["Collator<br/>Batch Formation<br/>Token Encoding"]
        ModelConfig["Model Configuration<br/>pred_embedding<br/>predict_mode<br/>save_expr"]
        Inference["Model Inference<br/>_predict() or _generate()"]
        Postprocess["Result Postprocessing<br/>Metric Calculation<br/>Plotting"]
        OutputData["Output AnnData<br/>+ Metrics Dict"]
    end
    
    TaskConfig --> InputData
    InputData --> Preprocess
    Preprocess --> Collate
    Collate --> ModelConfig
    ModelConfig --> Inference
    Inference --> Postprocess
    Postprocess --> OutputData
```

**Diagram: Task Execution Lifecycle**

Sources: [scprint2/tasks/denoise.py:87-247](), [scprint2/tasks/cell_emb.py:79-231](), [scprint2/tasks/grn.py:120-151]()

### Component Interactions

Tasks interact with three major components: data loading infrastructure (scdataloader), the core model (scPRINT2), and result persistence systems.

```mermaid
graph LR
    subgraph "Task Layer"
        Denoiser["Denoiser"]
        Embedder["Embedder"]
        GNInfer["GNInfer"]
        Imputer["Imputer"]
        FinetuneBatchClass["FinetuneBatchClass"]
        Generate["Generate"]
    end
    
    subgraph "Data Infrastructure"
        SimpleAnnDataset["SimpleAnnDataset<br/>obs_to_output<br/>get_knn_cells"]
        Collator["Collator<br/>organisms<br/>valid_genes<br/>how, genelist"]
        DataLoader["DataLoader<br/>batch_size<br/>num_workers"]
    end
    
    subgraph "Model Interface"
        scPRINT2["scPRINT2"]
        _predict["_predict()<br/>gene_pos, expression<br/>depth, knn_cells"]
        _generate["_generate()<br/>gene_pos, cell_embs<br/>depth_mult"]
        pred_log_adata["pred_log_adata<br/>save_expr<br/>predict_mode"]
    end
    
    subgraph "Output Layer"
        AnnDataResult["AnnData<br/>.layers<br/>.obsm<br/>.varp"]
        Metrics["Metrics Dict<br/>Spearman corr<br/>F1 scores"]
    end
    
    Denoiser --> SimpleAnnDataset
    Embedder --> SimpleAnnDataset
    GNInfer --> SimpleAnnDataset
    Imputer --> SimpleAnnDataset
    FinetuneBatchClass --> SimpleAnnDataset
    
    SimpleAnnDataset --> Collator
    Collator --> DataLoader
    
    DataLoader --> _predict
    DataLoader --> _generate
    _predict --> scPRINT2
    _generate --> scPRINT2
    
    scPRINT2 --> pred_log_adata
    
    pred_log_adata --> AnnDataResult
    scPRINT2 --> Metrics
    
    AnnDataResult --> Denoiser
    AnnDataResult --> Embedder
    Metrics --> Embedder
```

**Diagram: Task System Component Interactions**

Sources: [scprint2/tasks/denoise.py:100-156](), [scprint2/tasks/cell_emb.py:96-164](), [scprint2/tasks/grn.py:152-312](), [scprint2/model/model.py:1144-1332]()

## Common Task Interface Pattern

All tasks share a common interface pattern, though specific parameters and outputs vary:

| Task Class | Primary Method | Key Inputs | Key Outputs |
|------------|---------------|------------|-------------|
| `Denoiser` | `__call__(model, adata)` | downsampled expression | denoised AnnData + metrics |
| `Embedder` | `__call__(model, adata)` | raw expression | AnnData with embeddings + classifications |
| `GNInfer` | `__call__(model, adata, cell_type)` | expression + cell type filter | AnnData with GRN in `.varp` |
| `Imputer` | `__call__(model, adata)` | partial gene panel | AnnData with imputed genes |
| `FinetuneBatchClass` | `__call__(model, adata/train/val)` | batched data + labels | fine-tuned model |
| `Generate` | `__call__(model, adata)` | cell embeddings | AnnData with synthetic expression |

### Initialization Parameters

Tasks are configured at initialization with parameters that control:

**Data Selection**
- `how`: Gene selection strategy (`"random expr"`, `"most var"`, `"some"`, `"most expr"`)
- `max_len`: Maximum number of genes to process
- `genelist`: Explicit gene list when `how="some"`
- `max_cells`: Maximum cells to process (for memory management)

**Processing Configuration**
- `batch_size`: Batch size for DataLoader
- `num_workers`: Worker processes for data loading
- `use_knn`: Whether to use k-nearest neighbor information for metacell models

**Output Configuration**
- `doplot`: Generate visualization plots
- `save_every`: Checkpoint frequency for large datasets
- `pred_embedding`: Which class embeddings to use/predict

Sources: [scprint2/tasks/denoise.py:26-85](), [scprint2/tasks/cell_emb.py:26-77](), [scprint2/tasks/grn.py:37-116]()

### Data Preprocessing Pipeline

All tasks follow a standard preprocessing pipeline before model inference:

```mermaid
graph TB
    Input["Input AnnData<br/>n_obs × n_vars"]
    
    subgraph "Gene Selection"
        GeneStrategy{"Gene Selection<br/>Strategy"}
        MostVar["Most Variable<br/>sc.pp.highly_variable_genes"]
        RandomExpr["Random Expressed<br/>From model.genes"]
        SomeGenes["Specified List<br/>From genelist param"]
        MostExpr["Most Expressed<br/>Top by total counts"]
    end
    
    subgraph "Cell Filtering"
        CellFilter["Cell Filtering<br/>max_cells limit<br/>Cell type filtering"]
        CellSort["Sort by Total Counts<br/>Keep highest expressing"]
    end
    
    subgraph "Dataset Creation"
        SimpleDataset["SimpleAnnDataset<br/>obs_to_output=['organism_ontology_term_id']<br/>get_knn_cells=use_knn"]
        CollatorSetup["Collator Setup<br/>organisms, valid_genes<br/>how, genelist, max_len"]
    end
    
    subgraph "Batch Formation"
        DataLoaderSetup["DataLoader<br/>batch_size, num_workers<br/>shuffle=False"]
        Batching["Batched Tensors<br/>genes, x, depth<br/>knn_cells (optional)"]
    end
    
    Input --> GeneStrategy
    GeneStrategy --> MostVar
    GeneStrategy --> RandomExpr
    GeneStrategy --> SomeGenes
    GeneStrategy --> MostExpr
    
    MostVar --> CellFilter
    RandomExpr --> CellFilter
    SomeGenes --> CellFilter
    MostExpr --> CellFilter
    
    CellFilter --> CellSort
    CellSort --> SimpleDataset
    SimpleDataset --> CollatorSetup
    CollatorSetup --> DataLoaderSetup
    DataLoaderSetup --> Batching
```

**Diagram: Task Data Preprocessing Pipeline**

Sources: [scprint2/tasks/denoise.py:100-141](), [scprint2/tasks/cell_emb.py:101-126](), [scprint2/tasks/grn.py:152-237]()

## Task Catalog

### Inference Tasks

These tasks use the pretrained model in zero-shot or few-shot mode without modifying model parameters.

**Denoiser** ([scprint2/tasks/denoise.py:25-350]())
- **Purpose**: Enhance expression resolution and remove technical noise
- **Key Feature**: Downsamples input to benchmark denoising capability
- **Configuration**: `downsample_expr`, `predict_depth_mult`, `apply_zero_pred`
- **Output**: `.layers['scprint_mu']`, `.layers['scprint_theta']`, `.layers['scprint_pi']`

**Embedder** ([scprint2/tasks/cell_emb.py:25-401]())
- **Purpose**: Generate cell embeddings and predict ontology labels
- **Key Feature**: Multi-scale embeddings at different compression levels
- **Configuration**: `pred_embedding`, `keep_all_labels_pred`, `doclass`
- **Output**: `.obsm['scprint_emb_*']`, `.obs['pred_*']` columns

**GNInfer** ([scprint2/tasks/grn.py:36-587]())
- **Purpose**: Extract gene regulatory networks from attention patterns
- **Key Feature**: Multiple aggregation and filtration strategies
- **Configuration**: `layer`, `preprocess`, `head_agg`, `filtration`
- **Output**: `.varp['GRN']` adjacency matrix

**Imputer** ([scprint2/tasks/impute.py:25-212]())
- **Purpose**: Predict expression for missing genes (e.g., spatial panels)
- **Key Feature**: Masking vs generative imputation modes
- **Configuration**: `method`, `genes_to_use`, `genes_to_impute`
- **Output**: Imputed expression in `.layers['scprint_mu']`

**Generate** ([scprint2/tasks/generate.py:25-137]())
- **Purpose**: Synthesize expression profiles from cell embeddings
- **Key Feature**: Generates expression for arbitrary gene lists from embeddings
- **Configuration**: `genelist`, `embedding_to_use`
- **Output**: Synthetic expression in `.X` and `.layers`

Sources: [scprint2/tasks/denoise.py:1-350](), [scprint2/tasks/cell_emb.py:1-401](), [scprint2/tasks/grn.py:1-587](), [scprint2/tasks/impute.py:1-212](), [scprint2/tasks/generate.py:1-137]()

### Training Tasks

These tasks modify model parameters through fine-tuning or adaptation.

**FinetuneBatchClass** ([scprint2/tasks/finetune.py:28-425]())
- **Purpose**: Fine-tune model for batch correction and classification
- **Key Feature**: `xpressor` mode (freeze most layers) vs `full` mode
- **Configuration**: `ft_mode`, `predict_keys`, `do_mmd_on`, `learn_batches_on`
- **Process**: 
  1. Freeze parameters based on `ft_mode`
  2. Create train/val splits
  3. Optimize with MMD loss for batch effects
  4. Return fine-tuned model
- **Output**: Modified model with updated parameters

**add_organism Method** ([scprint2/model/model.py:643-730]())
- **Purpose**: Extend model to new species through transfer learning
- **Key Feature**: Expands gene vocabulary and embeddings in-place
- **Configuration**: `organism` ontology ID, `genes`, `emb`, `locs`
- **Process**:
  1. Validate gene positions if model uses positional encoding
  2. Compute overlap between new genes and embeddings
  3. Extend gene encoder and position encoder
  4. Update organism list
- **Output**: Model with expanded gene vocabulary

Sources: [scprint2/tasks/finetune.py:1-425](), [scprint2/model/model.py:643-730]()

## Model Configuration for Tasks

Tasks configure the model's behavior by setting specific attributes before inference:

### Prediction Mode Configuration

Tasks set model flags to control output generation:

```python
# From Denoiser and Embedder
model.pred_log_adata = True          # Enable AnnData logging
model.save_expr = True/False         # Save expression predictions
model.predict_mode = "none"          # No sampling during prediction
model.doplot = doplot                # Generate diagnostic plots

# From Embedder
model.pred_embedding = pred_embedding  # Which embeddings to compute
model.keep_all_labels_pred = keep_all_labels_pred  # Keep all predictions vs top-1

# From GNInfer
model.attn.precomp_attn = precomp_attn  # Precompute full attention matrices
model.attn.gene_dim = len(genes)        # Number of genes for attention tracking
```

Sources: [scprint2/tasks/denoise.py:144-148](), [scprint2/tasks/cell_emb.py:96-100](), [scprint2/tasks/grn.py:238-278]()

### Attention Extraction Configuration

The GNInfer task configures the model's attention tracking system:

```python
# Enable attention tracking (from GNInfer)
model.attn.data = None                    # Reset attention storage
model.attn.precomp_attn = (head_agg == "mean_full")  # Full vs partial attention
model.attn.gene_dim = len(selected_genes)  # Dimensions for attention matrices
model.attn.apply_softmax = (preprocess == "softmax")  # Apply softmax in model

# Call model with attention layer specification
model._predict(
    gene_pos, expression, depth,
    keep_output=False,
    get_attention_layer=[0, 1, ...]  # Which transformer layers to extract from
)
```

Sources: [scprint2/tasks/grn.py:238-310](), [scprint2/model/utils.py:84-169]()

## Data Flow Through Tasks

### Batch Processing Pattern

All tasks follow a consistent batch processing pattern:

```mermaid
graph TB
    subgraph "Task Setup"
        TaskInit["Task Initialization<br/>Configuration Parameters"]
        ModelLoad["Model Loading<br/>scPRINT2.load_from_checkpoint()"]
        DataPrepare["Data Preparation<br/>Gene selection<br/>Cell filtering"]
    end
    
    subgraph "Batch Loop"
        LoadBatch["Load Batch<br/>genes, x, depth<br/>from DataLoader"]
        ToDevice["Transfer to Device<br/>.to(device)"]
        ModelCall["Model Forward Pass<br/>model._predict() or _generate()"]
        ResultStore["Store Results<br/>Accumulate in lists/tensors"]
    end
    
    subgraph "Postprocessing"
        Concat["Concatenate Results<br/>torch.cat() or np.concatenate()"]
        CreateAnnData["Create AnnData<br/>Add to .layers, .obsm, .varp"]
        ComputeMetrics["Compute Metrics<br/>If ground truth available"]
        SaveCheckpoints["Save Checkpoints<br/>For large datasets"]
    end
    
    subgraph "Output"
        FinalAnnData["Final AnnData Object"]
        MetricsDict["Metrics Dictionary"]
    end
    
    TaskInit --> ModelLoad
    ModelLoad --> DataPrepare
    DataPrepare --> LoadBatch
    
    LoadBatch --> ToDevice
    ToDevice --> ModelCall
    ModelCall --> ResultStore
    ResultStore --> LoadBatch
    
    ResultStore --> Concat
    Concat --> CreateAnnData
    CreateAnnData --> ComputeMetrics
    ComputeMetrics --> SaveCheckpoints
    
    SaveCheckpoints --> FinalAnnData
    SaveCheckpoints --> MetricsDict
```

**Diagram: Batch Processing Data Flow**

Sources: [scprint2/tasks/denoise.py:159-208](), [scprint2/tasks/cell_emb.py:140-192]()

### Memory Management Strategy

Tasks implement memory management strategies for large datasets:

**Checkpoint Saving** (Denoiser, Embedder)
- Save intermediate results every `save_every` cells
- Prevents OOM errors on large datasets
- Results combined at the end using `sc.concat()`

```python
# From Denoiser
model._predict(
    gene_pos, expression, depth,
    max_size_in_mem=self.save_every,    # Trigger save after N cells
    name="denoise_" + rand + "_",        # Checkpoint filename prefix
)

# Load and concatenate checkpoints
pred_adata = []
for i in range(model.counter + 1):
    file = f"{mdir}/step_{step}_{name}_{rand}_{i}_{rank}.h5ad"
    pred_adata.append(sc.read_h5ad(file))
    os.remove(file)
pred_adata = concat(pred_adata)
```

Sources: [scprint2/tasks/denoise.py:204-233](), [scprint2/tasks/cell_emb.py:170-196]()

**GPU Memory Management** (GNInfer)
- Process attention in chunks for large gene sets
- Empty cache after each batch
- Use CPU for aggregation when necessary

```python
# From GNInfer
with torch.no_grad(), torch.autocast(device_type=device, dtype=dtype):
    for batch in tqdm(dataloader):
        gene_pos, expression, depth = (
            batch["genes"].to(device),
            batch["x"].to(device),
            batch["depth"].to(device),
        )
        model._predict(gene_pos, expression, depth, ...)
        torch.cuda.empty_cache()  # Free GPU memory after each batch
```

Sources: [scprint2/tasks/grn.py:286-310]()

## Usage Patterns

### Basic Task Execution

The standard pattern for using any task:

```python
from scprint2 import scPRINT2
from scprint2.tasks import Denoiser, Embedder, GNInfer
import scanpy as sc

# Load model
model = scPRINT2.load_from_checkpoint(
    'v2-medium.ckpt',
    precpt_gene_emb=None,
)

# Load data
adata = sc.read_h5ad('dataset.h5ad')
adata.obs['organism_ontology_term_id'] = 'NCBITaxon:9606'

# Create and run task
denoiser = Denoiser(
    batch_size=10,
    max_len=5000,
    downsample_expr=0.7,
)
metrics, random_indices, denoised_adata = denoiser(model, adata)
```

Sources: [tests/test_base.py:42-68](), [README.md:228-246]()

### Sequential Task Composition

Tasks can be composed sequentially, passing outputs between tasks:

```python
# First: Generate embeddings and classifications
embedder = Embedder(
    batch_size=64,
    max_len=2000,
    doclass=True,
    pred_embedding=["cell_type_ontology_term_id"],
)
adata_embedded, metrics = embedder(model, adata)

# Second: Use embeddings to generate expression for new genes
generator = Generate(
    genelist=new_gene_list,
    batch_size=64,
    embedding_to_use=["cell_type_ontology_term_id"],
)
synthetic_adata = generator(model, adata_embedded)

# Third: Infer GRN for specific cell type
grn_inferer = GNInfer(
    layer=[0, 1],
    num_genes=1000,
    preprocess="softmax",
    filtration="thresh",
)
grn_adata = grn_inferer(model, adata, cell_type="T cell")
```

Sources: [tests/test_base.py:70-109](), [scprint2/tasks/generate.py:46-136]()

### Fine-tuning Workflow

The fine-tuning task follows a different pattern:

```python
from scprint2.tasks import FinetuneBatchClass

# Create fine-tuning task
finetuner = FinetuneBatchClass(
    batch_key="batch",
    predict_keys=["cell_type_ontology_term_id"],
    ft_mode="xpressor",      # "xpressor" or "full"
    num_epochs=8,
    lr=0.0002,
    do_mmd_on="cell_type_ontology_term_id",  # Remove batch effects
)

# Fine-tune and get updated model
model_finetuned = finetuner(
    model=model,
    adata=adata,    # Will be split into train/val
    # OR provide explicit splits:
    # train_data=train_adata,
    # val_data=val_adata,
)

# Use fine-tuned model for subsequent tasks
embedder = Embedder(...)
results = embedder(model_finetuned, new_adata)
```

Sources: [scprint2/tasks/finetune.py:85-380](), [README.md:309-310]()

## Task Output Formats

### AnnData Layer Structure

Tasks write outputs to standardized AnnData slots:

| Task | Output Location | Content |
|------|----------------|---------|
| Denoiser | `.layers['scprint_mu']` | Mean expression predictions |
| Denoiser | `.layers['scprint_theta']` | Dispersion parameters (ZINB) |
| Denoiser | `.layers['scprint_pi']` | Zero-inflation logits |
| Embedder | `.obsm['scprint_emb_*']` | Cell embeddings at multiple scales |
| Embedder | `.obs['pred_*']` | Predicted class labels |
| GNInfer | `.varp['GRN']` | Gene regulatory network adjacency matrix |
| Imputer | `.layers['scprint_mu']` | Imputed gene expression |
| Generate | `.X` | Synthetic expression matrix |

Sources: [scprint2/model/utils.py:86-139](), [scprint2/tasks/denoise.py:249-284](), [scprint2/tasks/cell_emb.py:200-299]()

### Metrics Dictionary Structure

Tasks return metrics dictionaries with task-specific evaluations:

**Denoiser Metrics**
```python
{
    'reco2full': 0.85,      # Spearman correlation: denoised to ground truth
    'noisy2full': 0.72,     # Spearman correlation: noisy to ground truth
    'reco2noisy': 0.88,     # Spearman correlation: denoised to noisy
    'improvement': 0.13,     # reco2full - noisy2full
}
```

**Embedder Metrics**
```python
{
    'f1_pred_cell_type_ontology_term_id': 0.92,
    'accuracy_pred_cell_type_ontology_term_id': 0.94,
    'f1_pred_disease_ontology_term_id': 0.87,
    # ... for each predicted class
}
```

**GNInfer Metrics**
```python
{
    'auroc': 0.78,          # Area under ROC curve vs ground truth
    'auprc': 0.65,          # Area under precision-recall curve
    'early_precision': 0.82, # Precision in top-k predictions
}
```

Sources: [scprint2/tasks/denoise.py:282-318](), [scprint2/tasks/cell_emb.py:305-369](), [scprint2/tasks/grn.py:477-527]()

## Extension Points

### Creating Custom Tasks

New tasks can be created by following the established pattern:

1. **Inherit from base pattern**: Create a class with `__init__` and `__call__` methods
2. **Configure model state**: Set `model.pred_log_adata`, `model.predict_mode`, etc.
3. **Prepare data**: Use `SimpleAnnDataset` and `Collator` for preprocessing
4. **Run inference**: Call `model._predict()` or `model._generate()` in batch loop
5. **Process outputs**: Extract results from model state and format as AnnData
6. **Return results**: Return AnnData object(s) and optional metrics dictionary

Example skeleton:

```python
class CustomTask:
    def __init__(self, batch_size=64, custom_param=None):
        self.batch_size = batch_size
        self.custom_param = custom_param
    
    def __call__(self, model, adata):
        # 1. Configure model
        model.pred_log_adata = False
        model.predict_mode = "none"
        
        # 2. Prepare data
        dataset = SimpleAnnDataset(adata, ...)
        collator = Collator(model.organisms, model.genes, ...)
        dataloader = DataLoader(dataset, collate_fn=collator, ...)
        
        # 3. Run inference
        results = []
        for batch in dataloader:
            output = model._predict(batch['genes'], batch['x'], ...)
            results.append(output)
        
        # 4. Process outputs
        final_result = self._postprocess(results)
        
        # 5. Return results
        return final_result
```

Sources: [scprint2/tasks/denoise.py:25-350](), [scprint2/tasks/cell_emb.py:25-401]()

---

**Summary**: The Task System provides a standardized, modular interface for biological analysis applications built on scPRINT2. Tasks handle the complete pipeline from data preprocessing through model configuration to result formatting, enabling researchers to leverage the foundation model for diverse single-cell analysis workflows without modifying the core model architecture.

---