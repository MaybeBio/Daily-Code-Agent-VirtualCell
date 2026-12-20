# Examples and Tutorials

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb](notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb](notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb](notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb](notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb](notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb](notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb)

</details>



This page provides an overview of the example notebooks and tutorials available for scPRINT-2. These practical examples demonstrate how to use the model for various single-cell analysis tasks, from basic denoising to advanced cross-species analysis.

For detailed API documentation, see [API Reference](#12.1). For information about the task system architecture, see [Task System](#5). For deployment and CLI usage, see [Command-Line Interface](#7.1).

## Purpose and Organization

The scPRINT-2 repository includes a comprehensive collection of Jupyter notebooks located in [notebooks/scPRINT-2-repro-notebooks/](). These notebooks serve two purposes:

1. **Educational tutorials** - Step-by-step guides for common analysis workflows
2. **Reproduction notebooks** - Code to reproduce benchmark results and paper figures

Each tutorial demonstrates a specific capability of scPRINT-2, with working code examples, data loading procedures, and interpretation of results. The notebooks are organized by task type and can be run independently.

## Tutorial Overview

### Tutorial Structure

```mermaid
graph TB
    subgraph "Core Capabilities"
        Denoise["Denoising Tutorial<br/>denoising_V2.ipynb"]
        Embed["Embedding Tutorial<br/>smart_seq_class.ipynb"]
        GRN["Gene Network Tutorial<br/>gene_networks.ipynb"]
    end
    
    subgraph "Advanced Applications"
        CrossSpecies["Cross-Species Analysis<br/>cross-species-embbedding.ipynb"]
        Spatial["Spatial Transcriptomics<br/>xenium_imputation.ipynb"]
        Batch["Batch Correction<br/>batch_corr_op.ipynb"]
        Generate["Generative Modeling<br/>generative_modelling.ipynb"]
    end
    
    subgraph "Fine-tuning & Customization"
        Finetune["Fine-tuning Tutorial<br/>fine_tuning_cross_species_emb_mmd.ipynb"]
        LargeScale["Large Dataset Analysis<br/>large_dataset_analysis.ipynb"]
    end
    
    subgraph "Prerequisites"
        Setup["Model Loading<br/>scPRINT2.load_from_checkpoint()"]
        Data["Data Preprocessing<br/>Preprocessor class"]
    end
    
    Setup --> Denoise
    Setup --> Embed
    Setup --> GRN
    Data --> Denoise
    Data --> Embed
    Data --> GRN
    
    Denoise --> CrossSpecies
    Embed --> CrossSpecies
    Embed --> Batch
    Embed --> LargeScale
    
    Denoise --> Spatial
    
    Embed --> Generate
    
    CrossSpecies --> Finetune
```

**Tutorial Selection Guide**

| Task | Notebook | Key Classes/Functions |
|------|----------|----------------------|
| Expression enhancement | `denoising_V2.ipynb` | `Denoiser`, `downsample_profile` |
| Cell type annotation | `smart_seq_class.ipynb` | `Embedder`, `compute_classification` |
| Gene regulatory networks | `gene_networks.ipynb` | `GNInfer`, `BenGRN` |
| Cross-species embedding | `cross-species-embbedding.ipynb` | `Embedder`, `add_organism` |
| Spatial data imputation | `xenium_imputation.ipynb` | `Denoiser`, `spatialdata_io` |
| Batch effect removal | `batch_corr_op.ipynb` | `FinetuneBatchClass`, `Benchmarker` |
| Expression generation | `generative_modelling.ipynb` | `Generate`, `Embedder` |
| Model fine-tuning | `fine_tuning_cross_species_emb_mmd.ipynb` | `Trainer`, `DataModule` |

Sources: [notebooks/scPRINT-2-repro-notebooks/](directory structure)

## Prerequisites and Setup

### Environment Setup

All tutorials require the following basic setup:

```python
import scanpy as sc
from scprint2 import scPRINT2
from scdataloader import Preprocessor
import torch

torch.set_float32_matmul_precision("medium")
```

### Model Loading

Most notebooks begin by loading a pretrained checkpoint:

```python
model_checkpoint_file = "path/to/model.ckpt"
model = scPRINT2.load_from_checkpoint(
    model_checkpoint_file, 
    precpt_gene_emb=None,
    gene_pos_file=None
)
model = model.to("cuda")
```

Model checkpoints can be:
- Downloaded from HuggingFace: `hf_hub_download(repo_id="jkobject/scPRINT", filename="v2-medium.ckpt")`
- Loaded from local path: directly specify file path
- Different model sizes: `v2-small.ckpt`, `v2-medium.ckpt`, `v2-large.ckpt`

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:108-115](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:86-94]()

### Data Preprocessing

The `Preprocessor` class standardizes input data:

```python
preprocessor = Preprocessor(
    force_preprocess=True,
    skip_validate=True,
    is_symbol=False,  # Set to True if using gene symbols
    do_postp=model.expr_emb_style == "metacell"
)
adata = preprocessor(adata)
```

Key preprocessing steps:
1. Gene vocabulary alignment to scPRINT-2's ontology
2. Normalization and quality control filtering
3. Addition of missing genes (padded with zeros)
4. Batch annotation creation

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:290-302]()

## Tutorial Workflows

### Basic Analysis Flow

```mermaid
graph LR
    subgraph "Input Stage"
        RawData["Raw AnnData<br/>adata.X = counts"]
        Download["sc.read()<br/>or ln.Artifact.load()"]
    end
    
    subgraph "Preprocessing"
        AddMeta["Add metadata<br/>organism_ontology_term_id"]
        Preprocess["Preprocessor()<br/>normalize, filter, align genes"]
        KNN["sc.pp.neighbors()<br/>if expr_emb_style='metacell'"]
    end
    
    subgraph "Task Execution"
        TaskInit["Initialize Task<br/>Denoiser/Embedder/GNInfer"]
        TaskRun["Run inference<br/>task(model, adata)"]
    end
    
    subgraph "Output Stage"
        Results["AnnData with results<br/>.layers, .obsm, .varp"]
        Visualize["Visualization<br/>UMAP, confusion matrix"]
        Metrics["Evaluation<br/>correlations, benchmarks"]
    end
    
    RawData --> Download
    Download --> AddMeta
    AddMeta --> Preprocess
    Preprocess --> KNN
    KNN --> TaskInit
    TaskInit --> TaskRun
    TaskRun --> Results
    Results --> Visualize
    Results --> Metrics
```

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:274-314]()

### Common Parameters

Most task classes accept similar parameters:

| Parameter | Purpose | Typical Values |
|-----------|---------|----------------|
| `batch_size` | Number of cells per batch | 20-50 |
| `max_len` | Maximum genes to process | 2000-5000 |
| `max_cells` | Maximum cells to process | 5000-1000000 |
| `num_workers` | Parallel data loading threads | 8 |
| `doclass` | Enable classification | True/False |
| `pred_embedding` | Embedding layers to extract | `[0, 2, 4, 6, 8]` |

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:303-313]()

## Example Data Sources

### Data Loading Patterns

```mermaid
graph TB
    subgraph "Data Sources"
        CellXGene["CellXGene Datasets<br/>datasets.cellxgene.cziscience.com"]
        LaminDB["LaminDB Collections<br/>ln.Artifact.filter()"]
        Figshare["Figshare Archives<br/>figshare.com/ndownloader"]
        Local["Local H5AD Files<br/>sc.read()"]
    end
    
    subgraph "Loading Methods"
        Direct["Direct URL<br/>sc.read(backup_url=...)"]
        Artifact["Artifact Loading<br/>artifact.load()"]
        Download["Manual Download<br/>wget/curl + unzip"]
    end
    
    subgraph "Example Datasets"
        Retina["Retina<br/>53bd4177-79c6-40c8-b84d-ff300dcf1b5b"]
        Kidney["Kidney<br/>01bc7039-961f-4c24-b407-d535a2a7ba2c"]
        Lung["Lung SMART-seq<br/>6ebba0e0-a159-406f-8095-451115673a2c"]
        Xenium["Xenium Spatial<br/>Xenium_Prime_Human_Skin_FFPE"]
        CrossSp["Cross-Species<br/>task3_cat.h5ad, task3_tiger.h5ad"]
    end
    
    CellXGene --> Direct
    LaminDB --> Artifact
    Figshare --> Download
    Local --> Direct
    
    Direct --> Retina
    Direct --> Kidney
    Direct --> Lung
    Artifact --> CrossSp
    Download --> Xenium
```

### Dataset Examples

**CellXGene Datasets** (used in denoising, classification tutorials):
```python
datasets = {
    "retina": "https://datasets.cellxgene.cziscience.com/53bd4177-79c6-40c8-b84d-ff300dcf1b5b.h5ad",
    "kidney": "https://datasets.cellxgene.cziscience.com/01bc7039-961f-4c24-b407-d535a2a7ba2c.h5ad",
    "pancreas": "https://figshare.com/ndownloader/files/24539828",
}
adata = sc.read(LOC + "retina.h5ad", backup_url=datasets["retina"])
```

**LaminDB Artifacts** (used in cross-species tutorials):
```python
import lamindb as ln
artifact = ln.Artifact.filter(uid="vhwQPOwZ3kyGtOv00001")[0]
adata = artifact.load()
```

**Benchmark Datasets** (cross-species analysis):
```python
# Download from Figshare
url = "https://figshare.com/ndownloader/files/50608386?private_link=6187811b6c3fae02a4d3"
# Extract datasets
cat = sc.read("./normalize_log/task3_cat.h5ad")
tiger = sc.read("./normalize_log/task3_tiger.h5ad")
```

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:243-258](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:88-122]()

## Common Code Patterns

### Pattern 1: Basic Inference

```python
from scprint2.tasks import Denoiser

# Initialize task
task = Denoiser(
    batch_size=20,
    max_len=5000,
    num_workers=8,
    downsample_expr=0.7,  # Simulate noisy data
    predict_depth_mult=10  # Target depth increase
)

# Run inference
results, idx, processed_adata = task(model, adata)

# Access results
denoised_expr = processed_adata.layers['scprint_mu']
uncertainty = processed_adata.layers['scprint_pi']
```

### Pattern 2: Embedding Extraction

```python
from scprint2.tasks import Embedder

embedder = Embedder(
    batch_size=20,
    max_len=2000,
    doclass=True,  # Enable classification
    pred_embedding=[0, 2, 4, 6, 8]  # Multiple layer embeddings
)

metrics, idx, adata_result = embedder(model, adata)

# Extract embeddings at different layers
emb_layer0 = adata_result.obsm['scprint_emb_0']
emb_layer8 = adata_result.obsm['scprint_emb_8']

# Extract predictions
cell_types = adata_result.obs['pred_cell_type_ontology_term_id']
confidence = adata_result.obsm['scprint_emb_cell_type_ontology_term_id']
```

### Pattern 3: Gene Network Inference

```python
from scprint2.tasks import GNInfer

gninfer = GNInfer(
    batch_size=10,
    max_len=2000,
    layer=[0, 1],  # Extract attention from layers 0 and 1
    preprocess='softmax',  # Attention preprocessing
    head_agg='mean_full',  # Aggregate across heads
)

metrics, idx, adata_grn = gninfer(model, adata)

# Access gene regulatory network
grn_matrix = adata_grn.varp['GRN']
# Shape: (n_genes, n_genes) - TF to target edges
```

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:303-314](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:156-168](), [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:144-155]()

## Evaluation and Visualization

### Metrics Computation

```mermaid
graph LR
    subgraph "Denoising Metrics"
        Corr["Spearman Correlation<br/>reco2full, noisy2full"]
        Depth["Depth-wise Improvement<br/>plot_cell_depth_wise_corr"]
    end
    
    subgraph "Classification Metrics"
        Accuracy["Accuracy<br/>by ontology class"]
        Confusion["Confusion Matrix<br/>display_confusion_matrix()"]
        Top3["Top-3 Accuracy<br/>hierarchical labels"]
    end
    
    subgraph "Integration Metrics"
        SCIB["scib_metrics<br/>Benchmarker"]
        BatchMetrics["Batch Correction<br/>ASW, kBET, iLISI"]
        BioMetrics["Bio Conservation<br/>NMI, ARI, F1"]
    end
    
    subgraph "GRN Metrics"
        BenGRN["BenGRN Framework<br/>vs ChIP-seq/perturbation"]
        AUROC["AUROC<br/>edge prediction"]
        AUPRC["AUPRC<br/>precision-recall"]
    end
    
    Corr --> Depth
    Accuracy --> Confusion
    Accuracy --> Top3
    
    SCIB --> BatchMetrics
    SCIB --> BioMetrics
    
    BenGRN --> AUROC
    BenGRN --> AUPRC
```

### Common Evaluation Code

**Denoising Evaluation**:
```python
from scipy.stats import spearmanr
from scprint2.tasks.denoise import plot_cell_depth_wise_corr

# Correlation metrics
corr_reco2full = spearmanr(denoised.X, ground_truth.X)
corr_noisy2full = spearmanr(noisy.X, ground_truth.X)

# Depth-wise improvement
plot_cell_depth_wise_corr(adata_result, ground_truth_adata)
```

**Classification Evaluation**:
```python
from scprint2.tasks.cell_emb import display_confusion_matrix, compute_classification

# Compute accuracy
metrics = compute_classification(adata_result, class_key='cell_type_ontology_term_id')

# Visualize confusion
display_confusion_matrix(
    adata_result.obs['cell_type'],
    adata_result.obs['pred_cell_type_ontology_term_id']
)
```

**Batch Correction Evaluation**:
```python
from scib_metrics.benchmark import Benchmarker

bm = Benchmarker(
    adata,
    batch_key="batch",
    label_key="cell_type",
    embedding_obsm_keys=["scprint_emb_8"],
    bio_conservation_metrics=BioConservation(),
    batch_correction_metrics=BatchCorrection()
)
results = bm.benchmark()
```

**GRN Evaluation**:
```python
from bengrn import BenGRN

bengrn = BenGRN(
    grn_adata=adata_grn,
    doplot=True
)
results = bengrn.compute_scores()
# Returns AUROC, AUPRC vs ChIP-seq and perturbation data
```

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:403-407](), [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb:217-224](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:257-272](), [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:174-183]()

## Advanced Topics

### Multi-Species Analysis

For analyzing data from multiple species (cat/tiger, human/mouse):

1. **Option A**: Pretend both species are same organism (use 1-to-1 orthologs)
```python
# Both get same organism ID
adata_cat.obs["organism_ontology_term_id"] = "NCBITaxon:10090"  
adata_tiger.obs["organism_ontology_term_id"] = "NCBITaxon:10090"
combined = sc.concat([adata_cat, adata_tiger])
```

2. **Option B**: Add new organism embeddings
```python
import pandas as pd

# Load gene embeddings and locations
cat_emb = pd.read_parquet("gene_embs/catus_emb.parquet")
cat_locs = pd.read_parquet("gene_locs/felis_catus.parquet")

# Add to model
model.add_organism(
    "NCBITaxon:9685",  # Cat
    emb=cat_emb,
    genes=cat_locs,
    locs=cat_locs
)
```

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:448-467](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:293-308]()

### Fine-tuning for Batch Correction

```python
from scprint2.tasks import FinetuneBatchClass
from lightning.pytorch import Trainer

# Initialize task with MMD loss
finetune_task = FinetuneBatchClass(
    batch_size=16,
    max_len=2000,
    lr=1e-4,
    mode="xpressor",  # or "full" for all parameters
    adversarial_loss=True,
    mmd_loss_weight=1.0
)

# Setup trainer
trainer = Trainer(
    max_epochs=10,
    accelerator="gpu",
    devices=1,
    precision="16-mixed"
)

# Fine-tune
trainer.fit(model, datamodule)
```

Sources: [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb:144-175]()

### Large-Scale Analysis

For datasets with millions of cells:

```python
from scprint2.tasks import Embedder

embedder = Embedder(
    batch_size=50,  # Larger batches
    max_len=2000,
    max_cells=10_000_000,  # Process up to 10M cells
    num_workers=16,
    doclass=True,
    pred_embedding=[8]  # Only final layer to save memory
)

# Process in chunks if needed
for chunk_start in range(0, len(adata), chunk_size):
    chunk = adata[chunk_start:chunk_start+chunk_size]
    results, idx, chunk_result = embedder(model, chunk)
    # Save chunk_result incrementally
```

Sources: [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb:44-71]()

## Tutorial Navigation

The sub-pages provide detailed walkthroughs for each analysis type:

- **[Denoising Tutorial](#9.1)** - Expression enhancement with configurable noise levels
- **[Embedding and Classification Tutorial](#9.2)** - Cell type annotation and embedding extraction
- **[Gene Network Inference Tutorial](#9.3)** - GRN inference and benchmarking against ChIP-seq
- **[Cross-Species Analysis Tutorial](#9.4)** - Human-mouse embedding and optimal transport
- **[Spatial Transcriptomics Tutorial](#9.5)** - Xenium data imputation with morphology overlay
- **[Use Cases](#9.6)** - Real-world applications and analysis pipelines

Each tutorial includes:
- Complete working code examples
- Data download/loading instructions
- Parameter explanations and tuning guidance
- Evaluation metrics and visualization
- Interpretation of results

## Notebook Execution

### Running Locally

```bash
# Navigate to notebook directory
cd notebooks/scPRINT-2-repro-notebooks/

# Launch Jupyter
jupyter notebook

# Or use specific notebook
jupyter notebook denoising_V2.ipynb
```

### Running on HPC (SLURM)

```bash
# Convert notebook to script
jupyter nbconvert --to script notebook.ipynb

# Submit as batch job
sbatch submit_notebook.sh
```

### Common Issues

| Issue | Solution |
|-------|----------|
| CUDA out of memory | Reduce `batch_size` or `max_len` |
| Gene vocabulary mismatch | Set `is_symbol=True` in Preprocessor |
| Missing metadata | Add required obs columns (organism_ontology_term_id) |
| Slow preprocessing | Use `skip_validate=True` for known-good data |
| KNN computation fails | Check if `do_postp=True` for metacell models |

Sources: [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb:1-84]()

---

**Sources**: 
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb]()
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb]()

---