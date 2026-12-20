# Getting Started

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



This guide provides an introduction to the GET (Genomic Expression Transformer) Model, a foundation model for predicting gene expression and chromatin accessibility across human cell types. This page will help you set up the environment, understand the system architecture, and run your first examples using the GET Model.

For more detailed information about data preprocessing, see [Data Preprocessing](#7.2). For model training examples, see [Model Training Examples](#7.3), and for inference examples, see [Inference Examples](#7.4).

## Installation Options

There are three ways to install and use the GET Model:

### Pip Installation

If you only need the model and analysis package, you can install with pip:

```bash
pip install git+https://github.com/GET-Foundation/get_model.git@master
```

Note that the R package `pcalg` required for causal analysis will not be available with this method unless installed manually.

Sources: [README.md:52-54]()

### Conda Installation

For a more complete environment including analysis tools:

```bash
mamba env create -f env.yml
```

This installs:
- get_model (main model package)
- gcell (analysis interface and demo backend)
- genomespy (interactive genome browser for Jupyter)
- Additional tools: wget, gawk, bedtools, htslib, r-pcalg, scanpy, snapatac2

For Mac OS with Apple Silicon:

```bash
mamba env create -f env_osx.yml
# install brew if needed
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
# install R and required packages
brew install r
R -e 'if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install("pcalg")'
```

Sources: [README.md:56-86]()

### Docker/Singularity Installation

For containerized usage:

```bash
# Pull Docker image
docker pull fuxialexander/get_model:latest

# Start bash shell in container
docker run --entrypoint /bin/bash -it -v /home/user:/home/user fuxialexander/get_model

# Start Jupyter notebook server
docker run --entrypoint /opt/conda/bin/jupyter -it -p 8888:8888 -v /home/user:/home/user \
  fuxialexander/get_model notebook --allow-root --ip 0.0.0.0 --no-browser \
  --NotebookApp.token='' --NotebookApp.password=''

# For Singularity
singularity pull get.sif docker://fuxialexander/get_model:latest
singularity exec --nv get.sif /opt/conda/bin/python
```

Sources: [README.md:88-138]()

## System Architecture

### System Components Overview

```mermaid
graph TD
    subgraph "Configuration Management"
        loadConfig["load_config()"]
        exportConfig["export_config()"]
        hydraConfig["Hydra Framework"]
        yamlConfigs["YAML Config Files"]
    end
    
    subgraph "Dataset System"
        regionDataset["RegionMotifDataset"]
        zarrLoader["Zarr Data Loading"]
        generatePaths["generate_paths()"]
        collateFunc["Collate Functions"]
    end
    
    subgraph "Model Architecture"
        baseModel["BaseGETModel"]
        regionFinetune["GETRegionFinetune"]
        regionATAC["GETRegionFinetuneATAC"]
        regionPretrain["GETRegionPretrain"]
    end
    
    subgraph "Training Pipeline" 
        runZarr["run_zarr()"]
        litModel["LitModel"]
        trainer["Lightning Trainer"]
    end
    
    loadConfig --> yamlConfigs
    loadConfig --> regionDataset
    loadConfig --> baseModel
    generatePaths --> zarrLoader
    zarrLoader --> regionDataset
    regionDataset --> collateFunc
    baseModel --> regionFinetune
    baseModel --> regionATAC
    baseModel --> regionPretrain
    regionFinetune --> litModel
    litModel --> runZarr
    runZarr --> trainer
```

The GET Model system consists of several interconnected components:

1. **Configuration System**: Uses `load_config()` and Hydra to manage YAML-based configurations
2. **Dataset System**: `RegionMotifDataset` handles Zarr data loading with `generate_paths()` utility
3. **Model System**: `BaseGETModel` and specialized variants like `GETRegionFinetune`
4. **Training System**: `run_zarr()` orchestrates training through PyTorch Lightning
5. **Inference System**: Same `run_zarr()` function with `stage='predict'` parameter

Sources: [get_model/config/config.py](), [get_model/dataset/utils.py:9-51](), [get_model/run_region.py](), [tutorials/finetune_pbmc.ipynb:50-51]()
</thinking>

### Data Flow Architecture

```mermaid
flowchart LR
    subgraph "Input Data"
        zarrPath["zarr_path"]
        atacData["ATAC-seq (.natac/.watac)"]
        rnaData["RNA-seq (.exp)"]
        motifData["Motif Scanner"]
    end
    
    subgraph "Dataset Processing"
        regionMotif["RegionMotifDataset"]
        collateFn["collate_region_motif()"]
        batchAssembly["Batch Assembly"]
    end
    
    subgraph "Model Forward Pass"
        motifScanner["MotifScanner"]
        regionEmbed["RegionEmbed"] 
        getTransformer["GETTransformer"]
        taskHeads["Task-Specific Heads"]
    end
    
    subgraph "Predictions"
        expPred["Expression Head"]
        atacPred["ATAC Head"]
        hicPred["Hi-C Head"]
    end
    
    zarrPath --> regionMotif
    atacData --> regionMotif
    rnaData --> regionMotif
    motifData --> regionMotif
    
    regionMotif --> collateFn
    collateFn --> batchAssembly
    batchAssembly --> motifScanner
    
    motifScanner --> regionEmbed
    regionEmbed --> getTransformer
    getTransformer --> taskHeads
    
    taskHeads --> expPred
    taskHeads --> atacPred
    taskHeads --> hicPred
```

Data flows from Zarr storage through `RegionMotifDataset` and collation functions to model components. The `MotifScanner` processes sequence data, `RegionEmbed` creates region representations, and `GETTransformer` generates contextual embeddings for task-specific prediction heads.

Sources: [get_model/dataset/utils.py:9-51](), [tutorials/finetune_pbmc.ipynb:121-126]()
</old_str>
<new_str>
### Data Flow Architecture  

```mermaid
flowchart LR
    subgraph "Input Data"
        zarrPath["zarr_path"]
        atacData["ATAC-seq (.natac/.watac)"]
        rnaData["RNA-seq (.exp)"]
        motifData["Motif Scanner"]
    end
    
    subgraph "Dataset Processing"
        regionMotif["RegionMotifDataset"]
        collateFn["collate_region_motif()"]
        batchAssembly["Batch Assembly"]
    end
    
    subgraph "Model Forward Pass"
        motifScanner["MotifScanner"]
        regionEmbed["RegionEmbed"] 
        getTransformer["GETTransformer"]
        taskHeads["Task-Specific Heads"]
    end
    
    subgraph "Predictions"
        expPred["Expression Head"]
        atacPred["ATAC Head"]
        hicPred["Hi-C Head"]
    end
    
    zarrPath --> regionMotif
    atacData --> regionMotif
    rnaData --> regionMotif
    motifData --> regionMotif
    
    regionMotif --> collateFn
    collateFn --> batchAssembly
    batchAssembly --> motifScanner
    
    motifScanner --> regionEmbed
    regionEmbed --> getTransformer
    getTransformer --> taskHeads
    
    taskHeads --> expPred
    taskHeads --> atacPred
    taskHeads --> hicPred
```

Data flows from Zarr storage through `RegionMotifDataset` and collation functions to model components. The `MotifScanner` processes sequence data, `RegionEmbed` creates region representations, and `GETTransformer` generates contextual embeddings for task-specific prediction heads.

Sources: [get_model/dataset/utils.py:9-51](), [tutorials/finetune_pbmc.ipynb:121-126]()

### Data Flow Architecture

```mermaid
flowchart LR
    subgraph "Input Data"
        zarr["Zarr Data Storage"]
        atacseq["ATAC-seq Data"]
        rnaseq["RNA-seq Data"]
        motifs["Motif Data"]
    end
    
    subgraph "Dataset Processing"
        region["RegionMotifDataset"]
        collate["Collate Function"]
    end
    
    subgraph "Model Components"
        scanner["MotifScanner"]
        embed["RegionEmbed"]
        transformer["GETTransformer"]
        heads["Task-Specific Heads"]
    end
    
    subgraph "Output Predictions"
        exp["Expression Prediction"]
        atac["ATAC-seq Prediction"]
        hic["Hi-C Prediction"]
    end
    
    zarr --> region
    atacseq --> region
    rnaseq --> region
    motifs --> region
    
    region --> collate
    collate --> scanner
    
    scanner --> embed
    embed --> transformer
    transformer --> heads
    
    heads --> exp
    heads --> atac
    heads --> hic
```

The data flow begins with reading genomic data from Zarr storage and processing it through the `RegionMotifDataset`. The model components analyze motifs, embed regions, and make predictions through task-specific heads.

Sources: [get_model/dataset/utils.py:9-51]()

## Basic Usage

### Configuring Your First Run

The GET Model uses Hydra for configuration management. Here's a simple example to get started:

```python
from get_model.config.config import load_config
from get_model.run_region import run_zarr as run

# Load the predefined tutorial configuration
cfg = load_config('finetune_tutorial')

# Customize the configuration
cfg.dataset.zarr_path = "./data/my_dataset.zarr"  # Path to your data
cfg.dataset.celltypes = "cell_type_1,cell_type_2"  # Cell types to analyze
cfg.dataset.leave_out_chromosomes = "chr10,chr11"  # Optional test set
cfg.machine.num_devices = 1  # Number of GPUs (0 for CPU)
cfg.run.project_name = "my_first_project"
cfg.run.run_name = "experiment_1"

# Run the model
trainer = run(cfg)
```

For configuration export and reuse:

```python
from get_model.config.config import export_config, load_config_from_yaml

# Export current configuration
export_config(cfg, "my_experiment_config.yaml")

# Load configuration from file
cfg = load_config_from_yaml("my_experiment_config.yaml")
```

Sources: [tutorials/finetune_pbmc.ipynb:44-51](), [tutorials/finetune_pbmc.ipynb:139-153]()

### Configuration Options

Key configuration parameters include:

| Parameter | Description | Example |
|-----------|-------------|---------|
| `dataset.zarr_path` | Path to Zarr dataset | `"./data/my_dataset.zarr"` |
| `dataset.celltypes` | Comma-separated list of cell types | `"cd4_naive,cd8_naive"` |
| `dataset.leave_out_celltypes` | Cell types to exclude from training | `"cd4_tcm"` |
| `dataset.leave_out_chromosomes` | Chromosomes to use as test set | `"chr10,chr11"` |
| `dataset.quantitative_atac` | Whether to use quantitative ATAC signal | `True/False` |
| `finetune.checkpoint` | Path to pretrained checkpoint | `"./checkpoint-best.pth"` |
| `machine.num_devices` | Number of GPUs to use | `1` (0 for CPU) |
| `machine.batch_size` | Batch size for training | `8` |
| `training.epochs` | Number of training epochs | `50` |

Sources: [tutorials/finetune_pbmc.ipynb:99-126](), [get_model/config/finetune_tutorial.yaml:10-23]()

## Running Your First Model

### Predict Expression from Motifs

One of the simplest ways to start is by predicting gene expression from motif information:

```python
from get_model.config.config import load_config
from get_model.run_region import run_zarr as run

# Load configuration
cfg = load_config('finetune_tutorial')

# Set up for expression prediction
cfg.stage = 'fit'  # 'fit', 'validate', or 'predict'
cfg.dataset.zarr_path = "./data/my_dataset.zarr"
cfg.dataset.celltypes = "cd4_naive,cd8_naive"
cfg.dataset.leave_out_chromosomes = "chr10,chr11"
cfg.finetune.checkpoint = "./checkpoint-best.pth"

# Run training
trainer = run(cfg)
print("Best checkpoint:", trainer.checkpoint_callback.best_model_path)
```

This example trains a model to predict gene expression from motif information, using chromosomes 10 and 11 as a test set.

Sources: [tutorials/finetune_pbmc.ipynb:140-147](), [tutorials/predict_atac.ipynb:71-77]()

### Interpreting Results

After training, you can interpret the model's predictions:

```python
# Switch to prediction mode
cfg.stage = 'predict'
cfg.finetune.resume_ckpt = trainer.checkpoint_callback.best_model_path
cfg.run.run_name = 'interpret'
cfg.dataset.leave_out_celltypes = 'cd4_naive'  # Cell type to interpret

# Run prediction
trainer = run(cfg)

# Load predictions with gcell
from gcell.cell.celltype import GETHydraCellType
hydra_celltype = GETHydraCellType.from_config(cfg)

# Plot predicted vs observed expression
import matplotlib.pyplot as plt
hydra_celltype.plot_pred_vs_obs()
plt.show()
```

This runs inference on the trained model and visualizes the results.

Sources: [tutorials/finetune_pbmc.ipynb:164-180](), [tutorials/finetune_pbmc.ipynb:192-230]()

## Model Types

The GET Model supports different prediction tasks through specialized model architectures:

```mermaid
classDiagram
    class BaseGETModel {
        +forward()
        +training_step()
        +validation_step()
    }
    class GETRegionFinetune {
        +region_embed
        +encoder
        +head_exp
    }
    class GETRegionPretrain {
        +mask_encoder
        +predict_motifs
    }
    class GETRegionFinetuneATAC {
        +head_atac
        +predict_accessibility
    }
    class GETRegionFinetuneHiC {
        +head_hic
        +predict_interactions
    }
    
    BaseGETModel <|-- GETRegionPretrain
    BaseGETModel <|-- GETRegionFinetune
    GETRegionFinetune <|-- GETRegionFinetuneATAC
    GETRegionFinetune <|-- GETRegionFinetuneHiC
```

The model you choose depends on your prediction task:

- **GETRegionPretrain**: For self-supervised pretraining on motif data
- **GETRegionFinetune**: For predicting gene expression from motifs
- **GETRegionFinetuneATAC**: For predicting ATAC-seq peaks from motifs
- **GETRegionFinetuneHiC**: For predicting Hi-C interactions

To select a model type:

```python
from get_model.config.config import load_config

# For expression prediction
cfg = load_config('finetune_tutorial')

# For ATAC peak prediction
cfg.model = load_config('model/GETRegionFinetuneATAC').model.model

# For pretraining
cfg.model = load_config('model/GETRegionPretrain').model.model
cfg.dataset.mask_ratio = 0.5  # Mask 50% of motifs for pretraining
```

Sources: [tutorials/predict_atac.ipynb:127-130](), [tutorials/pretrain_pbmc.ipynb:116-120]()

## Next Steps

After getting familiar with the basics, you can:

1. Learn about [Data Preprocessing](#7.2) to prepare your own data
2. Explore [Model Training Examples](#7.3) for detailed training workflows
3. Try [Inference Examples](#7.4) to interpret model predictions

You can also explore other tutorials in the repository:
- Data processing
- Finetuning and interpretation
- Motif-to-ATAC prediction
- Continue pretraining

Sources: [README.md:34-43](), [tutorials/finetune_pbmc.ipynb:7-26]()

---