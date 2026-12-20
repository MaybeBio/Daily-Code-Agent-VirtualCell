# Command-Line Interface

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.github/workflows/main.yml](.github/workflows/main.yml)
- [.github/workflows/release.yml](.github/workflows/release.yml)
- [Makefile](Makefile)
- [README.md](README.md)
- [docs/index.md](docs/index.md)
- [docs/tokenizers.md](docs/tokenizers.md)
- [mkdocs.yml](mkdocs.yml)
- [scprint2/__init__.py](scprint2/__init__.py)
- [scprint2/cli.py](scprint2/cli.py)
- [tests/test_base.py](tests/test_base.py)

</details>



## Purpose and Scope

This document provides comprehensive reference for the scPRINT-2 command-line interface (CLI). The CLI provides access to all model training, fine-tuning, and inference capabilities through a unified command structure built on PyTorch Lightning's CLI framework. 

For programmatic usage of tasks in Python scripts or notebooks, see [Task System](#5). For deployment in HPC environments using SLURM, see [SLURM Integration](#7.2). For containerized execution, see [Docker Containers](#7.3).

---

## CLI Architecture

The scPRINT-2 CLI is implemented through the `MyCLI` class which extends PyTorch Lightning's `LightningCLI`. The system provides two categories of commands: **training commands** (fit, train, test, predict) and **task-specific commands** (denoise, embed, gninfer, impute, gene_emb, generate, finetune).

```mermaid
graph TB
    subgraph "User Entry Point"
        UserCmd["$ scprint2 [command] [args]"]
    end
    
    subgraph "MyCLI Class"
        MyCLI["MyCLI<br/>(scprint2/cli.py:28-380)"]
        AddArgs["add_arguments_to_parser<br/>(cli.py:36-69)"]
        AddSubcmds["_add_subcommands<br/>(cli.py:71-144)"]
        RunSubcmd["_run_subcommand<br/>(cli.py:146-330)"]
    end
    
    subgraph "Training Commands"
        FitCmd["fit<br/>Full training workflow"]
        TrainCmd["train<br/>Training only"]
        TestCmd["test<br/>Evaluation only"]
        PredictCmd["predict<br/>Inference only"]
    end
    
    subgraph "Task Commands"
        DenoiseCmd["denoise<br/>Denoiser task"]
        EmbedCmd["embed<br/>Embedder task"]
        GNInferCmd["gninfer<br/>GNInfer task"]
        ImputeCmd["impute<br/>Imputer task"]
        FinetuneCmd["finetune<br/>FinetuneBatchClass"]
        GenerateCmd["generate<br/>Generate task"]
        GeneEmbCmd["gene_emb<br/>GeneEmbeddingExtractor"]
    end
    
    subgraph "Core Components"
        Trainer["Trainer<br/>PyTorch Lightning"]
        scPRINT2Model["scPRINT2<br/>Model class"]
        DataModule["DataModule<br/>scdataloader"]
        TaskClasses["Task Classes<br/>Denoiser, Embedder, etc."]
    end
    
    UserCmd --> MyCLI
    MyCLI --> AddArgs
    MyCLI --> AddSubcmds
    MyCLI --> RunSubcmd
    
    AddSubcmds --> FitCmd
    AddSubcmds --> TrainCmd
    AddSubcmds --> TestCmd
    AddSubcmds --> PredictCmd
    AddSubcmds --> DenoiseCmd
    AddSubcmds --> EmbedCmd
    AddSubcmds --> GNInferCmd
    AddSubcmds --> ImputeCmd
    AddSubcmds --> FinetuneCmd
    AddSubcmds --> GenerateCmd
    AddSubcmds --> GeneEmbCmd
    
    FitCmd --> Trainer
    TrainCmd --> Trainer
    TestCmd --> Trainer
    PredictCmd --> Trainer
    
    DenoiseCmd --> TaskClasses
    EmbedCmd --> TaskClasses
    GNInferCmd --> TaskClasses
    ImputeCmd --> TaskClasses
    FinetuneCmd --> TaskClasses
    GenerateCmd --> TaskClasses
    GeneEmbCmd --> TaskClasses
    
    Trainer --> scPRINT2Model
    Trainer --> DataModule
    TaskClasses --> scPRINT2Model
```

**Sources:** [scprint2/cli.py:1-381](), [README.md:249-283]()

---

## Command Categories

The CLI provides eleven main commands organized into two categories:

### Training Commands

These commands interact with PyTorch Lightning's `Trainer` and require both model and data configuration.

| Command | Purpose | Primary Use Case |
|---------|---------|------------------|
| `fit` | Full training workflow including validation | Pretraining or fine-tuning from scratch |
| `train` | Training loop only | Training without validation |
| `test` | Evaluation on test set | Model evaluation |
| `predict` | Inference mode | Batch predictions |

### Task Commands

These commands execute specific biological analysis tasks and require a pretrained checkpoint.

| Command | Task Class | Purpose | Output |
|---------|-----------|---------|--------|
| `denoise` | `Denoiser` | Expression denoising | Denoised `.h5ad` |
| `embed` | `Embedder` | Cell embeddings + classification | Embeddings + predictions in `.h5ad` |
| `gninfer` | `GNInfer` | Gene regulatory network inference | GRN in `.varp['GRN']` |
| `impute` | `Imputer` | Missing value imputation | Imputed expression in `.h5ad` |
| `finetune` | `FinetuneBatchClass` | Batch correction via fine-tuning | Fine-tuned checkpoint |
| `generate` | `Generate` | Expression generation | Synthetic expression in `.h5ad` |
| `gene_emb` | `GeneEmbeddingExtractor` | Gene embedding extraction | Gene embeddings |

**Sources:** [scprint2/cli.py:24-25](), [scprint2/cli.py:71-144](), [README.md:254-283]()

---

## Core CLI Implementation

### MyCLI Class Structure

The `MyCLI` class provides the backbone for command-line interaction:

```mermaid
graph TB
    subgraph "MyCLI Initialization"
        Init["__init__<br/>Inherits from LightningCLI"]
    end
    
    subgraph "Argument Configuration"
        AddArgs["add_arguments_to_parser<br/>(cli.py:36-69)"]
        EarlyStopping["EarlyStopping callback<br/>monitor: val_loss<br/>patience: 5"]
        LRMonitor["LearningRateMonitor<br/>interval: epoch"]
        TrainingMode["TrainingMode callback<br/>Custom training logic"]
        Links["Parameter Links<br/>data.genes_dict → model.genes<br/>data.organisms → model.organisms"]
    end
    
    subgraph "Subcommand Registration"
        AddSubcmds["_add_subcommands<br/>(cli.py:71-144)"]
        TrainerSubcmds["Trainer Methods<br/>fit, train, test, predict"]
        TaskSubcmds["Task Commands<br/>embed, gninfer, denoise, etc."]
        TaskArgs["Task-specific args<br/>--ckpt_path, --adata<br/>--output_filename, --species"]
    end
    
    subgraph "Execution"
        RunSubcmd["_run_subcommand<br/>(cli.py:146-330)"]
        TrainerPath["Execute Trainer method"]
        TaskPath["Load model → preprocess data<br/>→ instantiate task → execute"]
    end
    
    Init --> AddArgs
    AddArgs --> EarlyStopping
    AddArgs --> LRMonitor
    AddArgs --> TrainingMode
    AddArgs --> Links
    
    Init --> AddSubcmds
    AddSubcmds --> TrainerSubcmds
    AddSubcmds --> TaskSubcmds
    TaskSubcmds --> TaskArgs
    
    Init --> RunSubcmd
    RunSubcmd --> TrainerPath
    RunSubcmd --> TaskPath
```

**Sources:** [scprint2/cli.py:28-380]()

---

## Common Arguments

All commands accept a core set of arguments for configuration and execution control:

### Global Arguments

| Argument | Type | Default | Description |
|----------|------|---------|-------------|
| `--config` | str | - | Path to YAML configuration file(s), can be repeated |
| `--seed_everything` | int | 42 | Random seed for reproducibility |
| `--set_float32_matmul_precision` | bool | False | Set matmul precision to medium |
| `--wandblog` | str | "" | Weights & Biases logging configuration |
| `--project` | str | - | W&B project name |

### Task Command Arguments

All task commands (denoise, embed, gninfer, etc.) share these required arguments:

| Argument | Type | Required | Description |
|----------|------|----------|-------------|
| `--ckpt_path` | str | Yes | Path to pretrained model checkpoint |
| `--adata` | str | Yes | Path to input AnnData `.h5ad` file |
| `--output_filename` | str | Yes | Base path for output files |
| `--species` | str | No | Species ontology ID (e.g., "NCBITaxon:9606") if not in adata |
| `--use_raw` | bool | False | Use `.raw.X` instead of `.X` |
| `--skip_validate` | bool | True | Skip validation during preprocessing |
| `--is_symbol` | bool | False | Gene names are symbols instead of Ensembl IDs |

**Sources:** [scprint2/cli.py:101-134](), [scprint2/cli.py:67-69]()

---

## Training Commands

### fit Command

The `fit` command executes the full training workflow including validation. It requires configuration files specifying model architecture, data sources, and training hyperparameters.

**Basic Syntax:**
```bash
scprint2 fit --config config/base_v2.yml --config config/pretrain_large.yml [options]
```

**Configuration Linking:**

The CLI automatically links data and model parameters:

```mermaid
graph LR
    subgraph "DataModule Parameters"
        DataGenes["data.genes_dict<br/>Gene vocabulary"]
        DataOrgs["data.organisms<br/>Species list"]
        DataLabels["data.labels_hierarchy<br/>Label structure"]
        DataDecoders["data.decoders<br/>Classification decoders"]
        DataClasses["data.classes<br/>Class definitions"]
        DataBins["data.n_bins<br/>Expression bins"]
    end
    
    subgraph "Model Parameters"
        ModelGenes["model.genes<br/>Model gene set"]
        ModelOrgs["model.organisms<br/>Model organisms"]
        ModelLabels["model.labels_hierarchy<br/>Model label hierarchy"]
        ModelDecoders["model.label_decoders<br/>Model decoders"]
        ModelClasses["model.classes<br/>Model classes"]
        ModelBins["model.n_input_bins<br/>Input bins"]
    end
    
    DataGenes -->|"parser.link_arguments<br/>(cli.py:52-53)"| ModelGenes
    DataOrgs -->|"cli.py:63-65"| ModelOrgs
    DataLabels -->|"cli.py:56-58"| ModelLabels
    DataDecoders -->|"cli.py:53-55"| ModelDecoders
    DataClasses -->|"cli.py:62"| ModelClasses
    DataBins -->|"cli.py:59-61"| ModelBins
```

**Distributed Training Configuration:**

For DDP/FSDP strategies, the CLI automatically configures timeouts:

```mermaid
graph TB
    CheckStrategy["Check strategy<br/>(cli.py:343-352)"]
    IsDDP{"strategy in<br/>[ddp, ddp_find_unused,<br/>fsdp]?"}
    SetTimeout["Set environment variables<br/>NCCL_TIMEOUT = 32400s<br/>TORCH_DISTRIBUTED_TIMEOUT = 32400s<br/>PL_TRAINER_STRATEGY_TIMEOUT = 32400s"]
    UpdateTrainer["Update Trainer strategy<br/>(cli.py:363-380)<br/>strategy._timeout = 9 hours"]
    NoAction["No timeout modification"]
    
    CheckStrategy --> IsDDP
    IsDDP -->|Yes| SetTimeout
    SetTimeout --> UpdateTrainer
    IsDDP -->|No| NoAction
```

**Example:**
```bash
# Pretrain from scratch
scprint2 fit --config config/base_v2.yml --config config/pretrain_large.yml

# Resume from checkpoint
scprint2 fit --config config/base_v2.yml --ckpt_path large.ckpt
```

**Sources:** [scprint2/cli.py:343-380](), [README.md:276-279]()

---

## Task Commands

Task commands follow a consistent execution pattern implemented in `_run_subcommand`:

```mermaid
graph TB
    Start["_run_subcommand<br/>(cli.py:146-330)"]
    LoadAnnData["Load AnnData<br/>sc.read_h5ad(adata)<br/>(cli.py:168)"]
    DropCol["Drop is_primary_data<br/>(cli.py:169)"]
    SetSpecies["Set organism_ontology_term_id<br/>if --species provided<br/>(cli.py:170-173)"]
    Preprocess["Preprocessor<br/>do_postp=False<br/>force_preprocess=True<br/>(cli.py:174-180)"]
    LoadModel["scPRINT2.load_from_checkpoint<br/>precpt_gene_emb=None<br/>(cli.py:184-186)"]
    CheckGenes["Check gene mismatch<br/>model.genes vs ontology<br/>(cli.py:187-192)"]
    CheckCUDA["Check CUDA availability<br/>Convert to float32 if CPU<br/>(cli.py:193-196)"]
    InstantiateTask["Instantiate Task class<br/>(e.g., Denoiser(**conf))"]
    ExecuteTask["Execute task<br/>task(model=model, adata=adata)"]
    SaveOutput["Save output<br/>.h5ad or .ckpt"]
    
    Start --> LoadAnnData
    LoadAnnData --> DropCol
    DropCol --> SetSpecies
    SetSpecies --> Preprocess
    Preprocess --> LoadModel
    LoadModel --> CheckGenes
    CheckGenes --> CheckCUDA
    CheckCUDA --> InstantiateTask
    InstantiateTask --> ExecuteTask
    ExecuteTask --> SaveOutput
```

**Sources:** [scprint2/cli.py:146-330]()

### denoise Command

Expression denoising and imputation using downsampled prediction.

**Syntax:**
```bash
scprint2 denoise --adata input.h5ad --ckpt_path v2-medium.ckpt \
                 --species "NCBITaxon:9606" --output_filename denoised
```

**Key Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `--max_cells` | int | - | Maximum number of cells to process |
| `--batch_size` | int | 64 | Batch size for inference |
| `--num_workers` | int | 4 | DataLoader workers |
| `--max_len` | int | 1000 | Maximum genes per cell |
| `--downsample_expr` | float | 0.7 | Downsampling ratio for training signal |
| `--predict_depth_mult` | float | 10 | Depth multiplier for prediction |
| `--use_knn` | bool | False | Use KNN neighbors |

**Execution Flow:**
1. Load and preprocess AnnData (lines 168-181 in cli.py)
2. Load model checkpoint (lines 184-186)
3. Instantiate `Denoiser` task (line 247)
4. Execute denoising (lines 248-251)
5. Save metrics and denoised expression (lines 252-262)

**Output:**
- `{output_filename}_denoised.h5ad`: AnnData with denoised expression in `.layers['scprint_denoised']`

**Sources:** [scprint2/cli.py:246-262](), [README.md:257-260]()

### embed Command

Generate cell embeddings and predict ontology classifications.

**Syntax:**
```bash
scprint2 embed --adata input.h5ad --ckpt_path v2-medium.ckpt \
               --species "NCBITaxon:9606" --output_filename embedded
```

**Key Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `--batch_size` | int | 64 | Batch size for inference |
| `--how` | str | "random expr" | Cell selection strategy |
| `--max_len` | int | 1000 | Maximum genes per cell |
| `--doclass` | bool | True | Perform classification |
| `--pred_embedding` | list | All 9 classes | Classes to predict |
| `--doplot` | bool | True | Generate UMAP plots |
| `--keep_all_labels_pred` | bool | False | Keep all prediction scores |

**Classification Classes:**

The `--pred_embedding` parameter accepts these ontology classes:

```mermaid
graph TB
    EmbedTask["Embedder Task"]
    
    subgraph "Ontology Classifications"
        CellType["cell_type_ontology_term_id<br/>Cell type annotation"]
        Tissue["tissue_ontology_term_id<br/>Tissue of origin"]
        Disease["disease_ontology_term_id<br/>Disease state"]
        AgeGroup["age_group<br/>Age category"]
        Assay["assay_ontology_term_id<br/>Sequencing assay"]
        Ethnicity["self_reported_ethnicity_ontology_term_id<br/>Ethnicity"]
        Sex["sex_ontology_term_id<br/>Biological sex"]
        Organism["organism_ontology_term_id<br/>Species"]
        CellCulture["cell_culture<br/>Culture status"]
    end
    
    EmbedTask --> CellType
    EmbedTask --> Tissue
    EmbedTask --> Disease
    EmbedTask --> AgeGroup
    EmbedTask --> Assay
    EmbedTask --> Ethnicity
    EmbedTask --> Sex
    EmbedTask --> Organism
    EmbedTask --> CellCulture
```

**Output:**
- `{output_filename}_embedded.h5ad`: AnnData with:
  - `.obsm['scprint_emb']`: Primary embeddings
  - `.obsm['scprint_emb_8']`, `scprint_emb_32`, `scprint_emb_64`, `scprint_emb_256`: Multi-scale embeddings
  - `.obs['pred_*']`: Top-3 predictions for each classification class

**Sources:** [scprint2/cli.py:209-226](), [README.md:263-267](), [tests/test_base.py:71-94]()

### gninfer Command

Infer gene regulatory networks from attention patterns.

**Syntax:**
```bash
scprint2 gninfer --adata input.h5ad --ckpt_path v2-medium.ckpt \
                 --species "NCBITaxon:9606" --cell_type "T cell" \
                 --output_filename grn
```

**Key Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `--cell_type` | str | Required | Cell type for GRN inference (from `.obs['cell_type']`) |
| `--layer` | list | [0, 1] | Transformer layers to extract attention from |
| `--preprocess` | str | "softmax" | Attention preprocessing: softmax, sinkhorn |
| `--head_agg` | str | "mean_full" | Attention head aggregation method |
| `--filtration` | str | "none" | Edge filtration: none, thresh, top-k, tmfg |
| `--num_genes` | int | 100 | Number of genes for network |
| `--max_cells` | int | - | Maximum cells to use |

**Attention Processing Pipeline:**

```mermaid
graph LR
    Extract["Extract Attention<br/>from layers<br/>(--layer)"]
    Preprocess["Preprocess<br/>softmax/sinkhorn<br/>(--preprocess)"]
    Aggregate["Aggregate Heads<br/>mean_full/max/etc<br/>(--head_agg)"]
    Filter["Filter Edges<br/>thresh/top-k/tmfg<br/>(--filtration)"]
    Output["GRN Matrix<br/>.varp['GRN']"]
    
    Extract --> Preprocess
    Preprocess --> Aggregate
    Aggregate --> Filter
    Filter --> Output
```

**Output:**
- `{output_filename}_{cell_type}_grn.h5ad`: AnnData with:
  - `.varp['GRN']`: Gene regulatory network as sparse matrix (TF → target)

**Sources:** [scprint2/cli.py:116-122](), [scprint2/cli.py:228-244](), [README.md:270-273](), [tests/test_base.py:96-109]()

### impute Command

Impute missing gene expression values.

**Syntax:**
```bash
scprint2 impute --adata input.h5ad --ckpt_path v2-medium.ckpt \
                --species "NCBITaxon:9606" --output_filename imputed
```

**Key Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `--batch_size` | int | 64 | Batch size for inference |
| `--max_len` | int | 1000 | Maximum genes per cell |
| `--num_workers` | int | 4 | DataLoader workers |

**Output:**
- `{output_filename}_denoised.h5ad`: AnnData with imputed expression including ZINB parameters (μ, θ, π)

**Sources:** [scprint2/cli.py:312-328]()

### finetune Command

Fine-tune model for batch correction using MMD loss.

**Syntax:**
```bash
scprint2 finetune --adata input.h5ad --ckpt_path v2-medium.ckpt \
                  --species "NCBITaxon:9606" --output_filename finetuned
```

**Output:**
- `{output_filename}_finetuned.ckpt`: Fine-tuned model checkpoint

**Sources:** [scprint2/cli.py:263-277]()

### generate Command

Generate synthetic expression profiles from cell embeddings.

**Syntax:**
```bash
scprint2 generate --adata input.h5ad --ckpt_path v2-medium.ckpt \
                  --species "NCBITaxon:9606" --output_filename generated
```

**Output:**
- `{output_filename}_denoised.h5ad`: AnnData with synthetic expression

**Sources:** [scprint2/cli.py:295-311]()

### gene_emb Command

Extract gene-level embeddings from expression data.

**Syntax:**
```bash
scprint2 gene_emb --adata input.h5ad --ckpt_path v2-medium.ckpt \
                  --species "NCBITaxon:9606" --output_filename gene_embs
```

**Output:**
- `{output_filename}_denoised.h5ad`: AnnData with gene embeddings

**Sources:** [scprint2/cli.py:278-294]()

---

## Configuration File Integration

The CLI integrates with Hydra-based YAML configuration files for training commands. Configuration files can be layered using multiple `--config` flags.

### Configuration Hierarchy

```mermaid
graph TB
    BaseConfig["base_v2.yml<br/>Base configuration<br/>Common parameters"]
    ModelConfig["pretrain_large.yml<br/>Model-specific config<br/>Architecture, d_model, nlayers"]
    CLI["CLI Arguments<br/>--config overrides"]
    
    BaseConfig --> Merged["Merged Configuration"]
    ModelConfig --> Merged
    CLI --> Merged
    
    Merged --> DataModule["DataModule"]
    Merged --> Model["scPRINT2 Model"]
    Merged --> Trainer["Trainer"]
```

### Key Configuration Sections

**Model Configuration:**
- `d_model`: Embedding dimension
- `nhead`: Number of attention heads  
- `nlayers`: Number of transformer layers
- `transformer`: Attention implementation (normal, flash, flashv2)
- `precpt_gene_emb`: Path to gene embeddings file

**Data Configuration:**
- `collection_name`: lamindb collection name
- `batch_size`: Training batch size
- `max_len`: Maximum genes per cell
- `clss_to_predict`: Classification classes to train on

**Trainer Configuration:**
- `max_epochs`: Maximum training epochs
- `gradient_clip_val`: Gradient clipping threshold
- `strategy`: Training strategy (ddp, fsdp)
- `precision`: Mixed precision (16-mixed, 32)

**Sources:** [scprint2/cli.py:36-69](), [README.md:276-279]()

---

## Help and Documentation

### Getting Help

Each command provides detailed help documentation:

```bash
# General help
scprint2 --help

# Command-specific help
scprint2 fit --help
scprint2 denoise --help
scprint2 embed --help
```

### Example Workflows

**Denoising workflow:**
```bash
# Download checkpoint
hf download jkobject/scPRINT v2-medium.ckpt --local-dir .

# Denoise dataset
scprint2 denoise \
    --adata my_data.h5ad \
    --ckpt_path v2-medium.ckpt \
    --species "NCBITaxon:9606" \
    --output_filename denoised \
    --max_cells 10000 \
    --batch_size 32
```

**Embedding and classification workflow:**
```bash
scprint2 embed \
    --adata my_data.h5ad \
    --ckpt_path v2-medium.ckpt \
    --species "NCBITaxon:9606" \
    --output_filename embedded \
    --doclass True \
    --pred_embedding cell_type_ontology_term_id disease_ontology_term_id
```

**GRN inference workflow:**
```bash
scprint2 gninfer \
    --adata my_data.h5ad \
    --ckpt_path v2-medium.ckpt \
    --species "NCBITaxon:9606" \
    --cell_type "T cell" \
    --output_filename grn \
    --layer 0 1 \
    --preprocess softmax \
    --head_agg mean_full
```

**Training from scratch:**
```bash
scprint2 fit \
    --config config/base_v2.yml \
    --config config/pretrain_medium.yml \
    --trainer.max_epochs 100 \
    --trainer.gradient_clip_val 2.0
```

**Sources:** [README.md:249-286](), [docs/index.md:236-271]()

---

## Task Argument Reference Tables

### Denoiser Arguments

| Argument | Type | Default | Description |
|----------|------|---------|-------------|
| `max_cells` | int | None | Maximum cells to process |
| `batch_size` | int | 64 | Inference batch size |
| `num_workers` | int | 4 | DataLoader workers |
| `max_len` | int | 1000 | Maximum genes per cell |
| `downsample_expr` | float | 0.7 | Expression downsampling ratio |
| `predict_depth_mult` | float | 10.0 | Prediction depth multiplier |
| `use_knn` | bool | False | Use KNN neighbors |

### Embedder Arguments

| Argument | Type | Default | Description |
|----------|------|---------|-------------|
| `batch_size` | int | 64 | Inference batch size |
| `num_workers` | int | 4 | DataLoader workers |
| `how` | str | "random expr" | Cell selection strategy |
| `max_len` | int | 1000 | Maximum genes per cell |
| `doclass` | bool | True | Perform classification |
| `pred_embedding` | list | All classes | Classes to predict |
| `doplot` | bool | True | Generate plots |
| `keep_all_labels_pred` | bool | False | Keep all predictions |
| `use_knn` | bool | False | Use KNN neighbors |

### GNInfer Arguments

| Argument | Type | Default | Description |
|----------|------|---------|-------------|
| `cell_type` | str | Required | Cell type for GRN |
| `layer` | list | [0, 1] | Attention layers |
| `batch_size` | int | 64 | Inference batch size |
| `how` | str | "most var within" | Gene selection |
| `preprocess` | str | "softmax" | Attention preprocessing |
| `head_agg` | str | "mean_full" | Head aggregation |
| `filtration` | str | "none" | Edge filtration method |
| `num_genes` | int | 100 | Number of genes |
| `max_cells` | int | None | Maximum cells |
| `use_knn` | bool | False | Use KNN neighbors |

**Sources:** [scprint2/cli.py:95-144](), [tests/test_base.py:55-107]()

---

## Implementation Details

### Task Instantiation Pattern

All task commands follow this pattern in `_run_subcommand` [scprint2/cli.py:146-330]():

1. **Load and validate data** [cli.py:168-181]():
   - Read AnnData from path
   - Drop unwanted columns
   - Set species if provided
   - Run `Preprocessor` with `force_preprocess=True`

2. **Load model** [cli.py:184-196]():
   - Load checkpoint with `scPRINT2.load_from_checkpoint`
   - Set `precpt_gene_emb=None` to use embedded weights
   - Check for gene mismatches with ontology
   - Convert to float32 if no CUDA available

3. **Execute task** [cli.py:209-328]():
   - Remove config keys not relevant to task
   - Instantiate task class with remaining config
   - Call task with model and adata
   - Print metrics if applicable
   - Save output to specified path

### Callback Registration

The `add_arguments_to_parser` method [scprint2/cli.py:36-69]() registers three callback types:

1. **EarlyStopping** [cli.py:37-46]():
   - Monitors `val_loss`
   - Patience: 5 epochs
   - Prevents checking on train epoch end

2. **LearningRateMonitor** [cli.py:47-50]():
   - Logs learning rate per epoch
   - Integrates with Weights & Biases

3. **TrainingMode** [cli.py:51]():
   - Custom callback for noise/masking schedule
   - Controls warmup duration and LR reduction

**Sources:** [scprint2/cli.py:36-69]()

---

## Advanced Usage

### Multi-Configuration Training

Layer multiple configuration files to combine settings:

```bash
scprint2 fit \
    --config config/base_v2.yml \          # Base settings
    --config config/pretrain_large.yml \   # Model architecture
    --config config/custom_data.yml        # Custom data config
```

### Parameter Overrides

Override specific parameters from command line:

```bash
scprint2 fit \
    --config config/base_v2.yml \
    --trainer.max_epochs 50 \
    --model.d_model 512 \
    --data.batch_size 16
```

### Distributed Training Setup

Configure DDP with timeout handling:

```bash
scprint2 fit \
    --config config/base_v2.yml \
    --trainer.strategy ddp \
    --trainer.devices 4 \
    --trainer.gradient_clip_val 2.0
```

The CLI automatically sets timeouts to 9 hours [scprint2/cli.py:25](), [scprint2/cli.py:343-352](), [scprint2/cli.py:377]().

**Sources:** [scprint2/cli.py:343-380](), [README.md:276-279]()

---