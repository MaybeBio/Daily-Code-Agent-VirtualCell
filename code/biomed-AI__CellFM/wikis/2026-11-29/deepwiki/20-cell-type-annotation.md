# Cell Type Annotation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb](tutorials/CellAnnotation/CellAnnotation_finetune.ipynb)
- [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb](tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb)
- [tutorials/IdentifyingCelltypelncRNAs.ipynb](tutorials/IdentifyingCelltypelncRNAs.ipynb)
- [tutorials/MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb)

</details>



Cell type annotation is a fundamental downstream application of CellFM that enables automated identification and classification of cell types from single-cell RNA sequencing data. This page covers the implementation of both fine-tuning and zero-shot approaches for cell type annotation using the pre-trained CellFM foundation model.

For gene function prediction applications, see [Gene Function Prediction](#6.2). For batch effect correction, see [Batch Effect Correction](#6.3).

## Overview of Annotation Approaches

CellFM supports two primary strategies for cell type annotation, each with different computational requirements and performance characteristics:

```mermaid
graph TB
    subgraph "CellFM Foundation Model"
        FM["Pre-trained CellFM<br/>CellFM_80M_weight.ckpt"]
    end
    
    subgraph "Fine-tuning Approach"
        FT["Full Fine-tuning<br/>Update all parameters"]
        LORA["LoRA Fine-tuning<br/>Low-rank adaptation"]
    end
    
    subgraph "Zero-shot Approach"
        ZS["Frozen Backbone<br/>Train only classification head"]
    end
    
    subgraph "Model Components"
        BB["Backbone<br/>annotation_model.py"]
        NET["Net<br/>classification network"]
        CLS["Classifier<br/>task-specific head"]
    end
    
    FM --> FT
    FM --> LORA
    FM --> ZS
    
    FT --> BB
    LORA --> BB
    ZS --> BB
    
    BB --> NET
    NET --> CLS
```

**Fine-tuning Approach**: Updates the entire model parameters or uses LoRA for efficient adaptation. Provides higher accuracy but requires more computational resources.

**Zero-shot Approach**: Freezes the pre-trained backbone and only trains the classification head. Faster training with competitive performance for many datasets.

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:8-15](), [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:8-15]()

## Model Architecture for Cell Annotation

The cell annotation model consists of a frozen or fine-tunable backbone connected to task-specific classification heads:

```mermaid
graph TB
    subgraph "Input Processing"
        DATA["Single-cell Expression Data<br/>SCrna class"]
        PREP["Data Preprocessing<br/>Prepare class"]
        LOADER["DataLoader<br/>build_dataset()"]
    end
    
    subgraph "CellFM Backbone"
        GENEEMB["Gene Embeddings<br/>backbone.gene_emb"]
        VALENC["Value Encoder<br/>backbone.value_enc"]
        RETLAYERS["Retention Layers<br/>backbone.encoder"]
        CLSTOKEN["CLS Token<br/>backbone.cls_token"]
    end
    
    subgraph "Classification Network"
        CLUSTEREMB["Cluster Embeddings<br/>model.cluster_emb"]
        QUERYLAYER["Query Layers<br/>model.query_layer"]
        CLASSIFIER["Classifier<br/>model.classifier"]
    end
    
    subgraph "Loss & Optimization"
        NLLLOSS["NLL Loss<br/>ops.NLLLoss()"]
        ADAM["Adam Optimizer<br/>nn.Adam()"]
        METRICS["Accuracy Metric<br/>annote_metric()"]
    end
    
    DATA --> PREP
    PREP --> LOADER
    LOADER --> GENEEMB
    LOADER --> VALENC
    
    GENEEMB --> RETLAYERS
    VALENC --> RETLAYERS
    RETLAYERS --> CLSTOKEN
    
    CLSTOKEN --> CLUSTEREMB
    CLUSTEREMB --> QUERYLAYER
    QUERYLAYER --> CLASSIFIER
    
    CLASSIFIER --> NLLLOSS
    NLLLOSS --> ADAM
    CLASSIFIER --> METRICS
```

The `Net` class implements a dual-prediction architecture with both cluster-wise and class-wise predictions for robust cell type classification.

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:442-464](), [tutorials/IdentifyingCelltypelncRNAs.ipynb:135-199]()

## Data Preparation Pipeline

Cell annotation requires specific data preprocessing to handle single-cell expression data and cell type labels:

### Data Loading and Preprocessing

| Component | Class/Function | Purpose |
|-----------|----------------|---------|
| Data Reader | `read_h5ad()` | Load train/test H5AD files and normalize expression |
| Dataset Class | `SCrna` | Handle cell type labels and gene mapping |
| Preprocessor | `Prepare` | Apply masking, sampling, and attention masks |
| Data Loader | `build_dataset()` | Create MindSpore dataset with batching |

```mermaid
graph LR
    subgraph "Input Data"
        TRAIN["train.h5ad<br/>Training cells"]
        TEST["test.h5ad<br/>Test cells"]
    end
    
    subgraph "SCrna Processing"
        CONCAT["Concatenate datasets<br/>ad.concat()"]
        NORM["CPM Normalization<br/>data/T*1e5"]
        GENES["Gene Mapping<br/>geneset dictionary"]
        LABELS["Label Encoding<br/>cat.codes"]
    end
    
    subgraph "Prepare Pipeline"
        SEPARATE["separate()<br/>Non-zero separation"]
        SAMPLE["sample()<br/>Gene sampling"]
        COMPRESS["compress()<br/>Data compression"]
        MASK["attn_mask()<br/>Attention masks"]
        PAD["pad_zero()<br/>Sequence padding"]
    end
    
    TRAIN --> CONCAT
    TEST --> CONCAT
    CONCAT --> NORM
    NORM --> GENES
    GENES --> LABELS
    
    LABELS --> SEPARATE
    SEPARATE --> SAMPLE
    SAMPLE --> COMPRESS
    COMPRESS --> MASK
    MASK --> PAD
```

The `SCrna` class handles cell type categorical encoding and gene intersection with the CellFM vocabulary, while `Prepare` applies the standard CellFM preprocessing pipeline.

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:157-174](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:193-230](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:248-294]()

## Training Workflows

### Fine-tuning Workflow

Fine-tuning allows updating the entire model or using LoRA for parameter-efficient training:

```mermaid
graph TB
    subgraph "Model Initialization"
        CKPT["Load Checkpoint<br/>CellFM_80M_weight.ckpt"]
        BACKBONE["Create Backbone<br/>Backbone(geneset, cfg)"]
        LOADPARAM["Load Parameters<br/>ms.load_param_into_net()"]
        NETMODEL["Create Net Model<br/>Net(backbone, cfg)"]
    end
    
    subgraph "Training Configuration"
        LORA["LoRA Config<br/>cfg.lora = 32/64"]
        FREEZE["Freeze Module<br/>freeze_module(filter_tag=['lora'])"]
        OPTIM["Optimizer<br/>nn.Adam(lr=1e-4)"]
        WRAPPER["Training Wrapper<br/>Wrapper(model, optimizer)"]
    end
    
    subgraph "Training Loop"
        TRAINER["Model Trainer<br/>Model(wrapper, eval_network)"]
        TRAIN["Training<br/>trainer.train(epochs, train_loader)"]
        EVAL["Evaluation<br/>trainer.eval(test_loader)"]
        CKPTSAVE["Checkpoint Save<br/>ModelCheckpoint()"]
    end
    
    CKPT --> BACKBONE
    BACKBONE --> LOADPARAM
    LOADPARAM --> NETMODEL
    
    NETMODEL --> LORA
    LORA --> FREEZE
    FREEZE --> OPTIM
    OPTIM --> WRAPPER
    
    WRAPPER --> TRAINER
    TRAINER --> TRAIN
    TRAIN --> EVAL
    TRAIN --> CKPTSAVE
```

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:443-465](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:474-476](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:494-507]()

### Zero-shot Workflow

Zero-shot training freezes the backbone and only trains the classification components:

```mermaid
graph TB
    subgraph "Model Setup"
        LOAD["Load Pre-trained<br/>CellFM_80M_weight.ckpt"]
        CREATE["Create Model<br/>Net(backbone, cfg)"]
        FREEZEALL["Freeze Backbone<br/>freeze_module(model.extractor)"]
    end
    
    subgraph "Training Components"
        TRAINABLE["Trainable Parameters<br/>query_layer + classifier"]
        OPT["Optimizer<br/>nn.Adam(trainable_params)"]
        LOSS["Loss Function<br/>NLL Loss"]
    end
    
    subgraph "Fast Training"
        EPOCHS["Fewer Epochs<br/>10-30 epochs"]
        EVAL["Quick Evaluation<br/>accuracy metric"]
        SAVE["Save Weights<br/>classification head only"]
    end
    
    LOAD --> CREATE
    CREATE --> FREEZEALL
    FREEZEALL --> TRAINABLE
    TRAINABLE --> OPT
    OPT --> LOSS
    LOSS --> EPOCHS
    EPOCHS --> EVAL
    EVAL --> SAVE
```

Sources: [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:472-473](), [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:491-503]()

## Configuration and Optimization

### Key Configuration Parameters

| Parameter | Purpose | Fine-tuning | Zero-shot |
|-----------|---------|-------------|-----------|
| `cfg.lora` | LoRA rank (0=disabled) | 0, 32, or 64 | N/A |
| `cfg.num_cls` | Number of cell types | Set from data | Set from data |
| `cfg.enc_nlayers` | Encoder layers | Default (24) | Reduced (2) |
| `cfg.nonz_len` | Sequence length | 2048 | 2048 |
| Learning rate | Optimization | 1e-4 | 1e-4 |
| Weight decay | Regularization | 1e-5 | 1e-5 |

### LoRA Implementation

LoRA (Low-Rank Adaptation) enables efficient fine-tuning by adding trainable low-rank matrices:

```mermaid
graph LR
    subgraph "Standard Fine-tuning"
        FULL["All Parameters<br/>~80M parameters"]
        SLOW["Slow Training<br/>High memory"]
    end
    
    subgraph "LoRA Fine-tuning"
        RANK["LoRA Rank<br/>32 or 64"]
        FREEZE["Frozen Weights<br/>Original parameters"]
        ADAPT["Adaptation Matrices<br/>Low-rank additions"]
        FAST["Fast Training<br/>Low memory"]
    end
    
    subgraph "Filter Configuration"
        FILTER["Filter Tag<br/>['lora']"]
        SELECT["Select Parameters<br/>freeze_module()"]
    end
    
    FULL --> SLOW
    RANK --> FREEZE
    RANK --> ADAPT
    FREEZE --> FAST
    ADAPT --> FAST
    
    FILTER --> SELECT
    SELECT --> FREEZE
```

When `cfg.lora > 0`, only parameters with "lora" in their name remain trainable, significantly reducing computational requirements.

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:424-425](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:131-138]()

## Evaluation and Metrics

Cell annotation performance is evaluated using accuracy metrics through the `annote_metric` class:

### Performance Comparison

| Approach | Training Time | Memory Usage | Typical Accuracy |
|----------|---------------|--------------|------------------|
| Full Fine-tuning | High | High | 95%+ |
| LoRA Fine-tuning | Medium | Medium | 94%+ |
| Zero-shot | Low | Low | 92%+ |

### Evaluation Implementation

The evaluation pipeline uses MindSpore's `Model` class with custom metrics:

```python
trainer = Model(
    wrapper,
    eval_network=model,
    metrics={'accuracy': annote_metric(trainset.cls, key='accuracy')},
    eval_indexes=[0,1,2]
)
result = trainer.eval(test_loader)
```

The `annote_metric` function computes classification accuracy by comparing predicted cell type labels against ground truth annotations.

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:501-505](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:920-921](), [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:917-918]()

---