

GET (**General Expression Transformer**) is a foundation model of transcription across human cell types, published in *Nature* (2024). This page walks you through installing the package, downloading tutorial data, and running your first fine-tuning and inference — getting you from zero to a trained model in the shortest path possible.

## How GET Works at a Glance

Before diving into commands, it helps to understand the three-stage lifecycle of a GET model. Each stage maps to a distinct config and entry point:

```mermaid
flowchart LR
    A["📦 Preprocessed\nZarr Dataset"] --> B["🔧 Fine-tune\nor Pretrain"]
    B --> C["✅ Validate"]
    C --> D["🔬 Inference /\nInterpretation"]
    
    style A fill:#e8f0fe,stroke:#4285f4
    style B fill:#fce8e6,stroke:#ea4335
    style C fill:#e6f4ea,stroke:#34a853
    style D fill:#fef7e0,stroke:#fbbc04
```

| Stage | Purpose | Config Example | Entry Function |
|-------|---------|---------------|----------------|
| **Pretrain** | Train from scratch with masked prediction | `pretrain_tutorial` | `run_zarr(cfg, stage='fit')` |
| **Fine-tune** | Adapt a pretrained checkpoint with LoRA | `finetune_tutorial` | `run_zarr(cfg, stage='fit')` |
| **Validate** | Evaluate checkpoint on held-out data | same as fine-tune | `run_zarr(cfg, stage='validate')` |
| **Inference** | Predict gene expression for unseen cell types | same as fine-tune | `run_zarr(cfg, stage='predict')` |

Sources: [config.py](get_model/config/config.py#L1-L467), [finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml#L1-L62), [run_region.py](get_model/run_region.py#L1-L50)

---

## Installation

Choose one of three installation methods depending on your environment and needs.

### Option A — Pip (Minimal)

The lightest option. Installs only the `get_model` package without optional tools like `snapatac2` or `scanpy`. Note that the R package `pcalg` (required for causal motif analysis) will **not** be available and must be installed separately.

```bash
pip install git+https://github.com/GET-Foundation/get_model.git@master
```

### Option B — Conda / Mamba (Recommended)

Includes `get_model` plus companion tools: `gcell` (analysis interface), `genomespy` (genome browser), `bedtools`, `htslib`, and `r-pcalg` for causal discovery.

```bash
mamba env create -f env.yml
```

> [!TIP]
> If you encounter channel-priority conflicts during conda setup, temporarily remove `channel_priority: strict` from your `.condarc` file, then restore it after installation.

**Apple Silicon (M-series) users** — use the dedicated environment file and install R/pcalg via Homebrew:

```bash
mamba env create -f env_osx.yml
brew install r
R -e 'if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install("pcalg")'
```

### Option C — Docker / Singularity (Reproducible)

A CUDA 12.5-based Docker image with the full conda environment pre-installed:

```bash
# Pull the image
docker pull fuxialexander/get_model:latest

# Start a bash shell with GPU and mounted home directory
docker run --gpus all --entrypoint /bin/bash -it -v /home/$USER:/home/$USER fuxialexander/get_model

# Or launch a Jupyter server on port 8888
docker run --gpus all --entrypoint /opt/conda/bin/jupyter -it -p 8888:8888 \
  -v /home/$USER:/home/$USER fuxialexander/get_model \
  notebook --allow-root --ip 0.0.0.0 --no-browser \
  --NotebookApp.token='' --NotebookApp.password=''
```

For **Singularity**:

```bash
singularity pull get.sif docker://fuxialexander/get_model:latest
singularity exec --nv get.sif /opt/conda/bin/python -c "import torch; print(torch.cuda.is_available())"
```

Verify your installation:

```python
import torch
print("CUDA available:", torch.cuda.is_available())
import get_model   # should import without error
import gcell       # should import without error
```

Sources: [README.md](README.md#L30-L97), [env.yml](env.yml#L1-L20), [Dockerfile](Dockerfile#L1-L54), [pyproject.toml](pyproject.toml#L30-L50)

---

## Download Tutorial Data

Two preprocessed Zarr datasets are available for the tutorials. Each contains single-cell multiome (RNA + ATAC) data already converted to the format GET expects.

| Dataset | Cell Type | Download | Used In |
|---------|-----------|----------|---------|
| **Astrocyte** | Fetal astrocyte | [zenodo.org/records/14614947](https://zenodo.org/records/14614947/files/astrocyte.zarr.tar?download=1) | `finetune_tutorial` config |
| **PBMC 10k** | 16 PBMC cell types | [zenodo.org/records/14915449](https://zenodo.org/records/14915449/files/pbmc10k_multiome.zarr.tar?download=1) | `finetune_tutorial_pbmc` config |

```bash
# Example: download and extract the astrocyte dataset
wget https://zenodo.org/records/14614947/files/astrocyte.zarr.tar?download=1
mv 'astrocyte.zarr.tar?download=1' astrocyte.zarr.tar
tar -xvf astrocyte.zarr.tar
```

Sources: [README.md](README.md#L44-L48), [infer_astrocyte.ipynb](tutorials/infer_astrocyte.ipynb#L60-L67)

---

## Your First Fine-Tune

The fastest way to train a GET model is to fine-tune from a pretrained checkpoint. The workflow below uses the **astrocyte** dataset and takes as few as 10–20 epochs to converge on a single GPU.

### Step 1 — Download a Pretrained Checkpoint

```python
from pathlib import Path

if not Path('./checkpoint-best.pth').exists():
    s3_url = "s3://2023-get-xf2217/get_demo/checkpoints/regulatory_inference_checkpoint_fetal_adult/finetune_fetal_adult_leaveout_astrocyte/checkpoint-best.pth"
    ! aws s3 cp $s3_url ./checkpoint-best.pth --no-sign-request
```

### Step 2 — Configure and Launch Training

```python
from get_model.config.config import load_config, export_config, load_config_from_yaml
from get_model.run_region import run_zarr as run

# Load the predefined tutorial configuration
cfg = load_config('finetune_tutorial')

# Set runtime parameters
cfg.stage = 'fit'
cfg.run.project_name = 'quickstart'
cfg.run.run_name = 'astrocyte_finetune'
cfg.dataset.zarr_path = './astrocyte.zarr'
cfg.dataset.celltypes = 'astrocyte'
cfg.dataset.leave_out_celltypes = 'astrocyte'
cfg.dataset.quantitative_atac = False   # binary ATAC for motif interpretation
cfg.finetune.checkpoint = './checkpoint-best.pth'
cfg.machine.num_devices = 1             # 0 = CPU, ≥1 = GPU count
cfg.machine.batch_size = 4              # adjust to available GPU memory

# (Optional) Export the config for reproducibility
export_config(cfg, 'my_training_config.yaml')

# Launch training
run(cfg)
```

That's it. The trainer will log metrics (Pearson, Spearman, R²) per epoch and save the best checkpoint to `{output_dir}/{project_name}/{run_name}/checkpoints/best.ckpt`.

Sources: [finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml#L1-L62), [config.py](get_model/config/config.py#L85-L122), [infer_astrocyte.ipynb](tutorials/infer_astrocyte.ipynb#L75-L102), [run_region.py](get_model/run_region.py#L1-L50)

### Key Configuration Parameters

| Parameter | Location | What It Controls | Typical Value |
|-----------|----------|------------------|---------------|
| `dataset.zarr_path` | `cfg.dataset` | Path to the preprocessed Zarr dataset | `./astrocyte.zarr` |
| `dataset.celltypes` | `cfg.dataset` | Comma-separated cell types to include | `'astrocyte'` or `'cd4_naive,cd8_naive'` |
| `dataset.leave_out_chromosomes` | `cfg.dataset` | Chromosomes held out for validation | `'chr10,chr11'` |
| `dataset.quantitative_atac` | `cfg.dataset` | `True` = raw ATAC signal; `False` = binarized | `False` (for interpretation) |
| `finetune.checkpoint` | `cfg.finetune` | Path to pretrained `.pth` checkpoint | `./checkpoint-best.pth` |
| `finetune.use_lora` | `cfg.finetune` | Enable LoRA adapter fine-tuning | `True` or `False` |
| `finetune.layers_with_lora` | `cfg.finetune` | Which module layers receive LoRA adapters | `['region_embed', 'encoder']` |
| `training.epochs` | `cfg.training` | Total training epochs | `50–100` |
| `optimizer.lr` | `cfg.optimizer` | Peak learning rate | `1e-4` |
| `machine.batch_size` | `cfg.machine` | Batch size per device | `4–8` (GPU dependent) |
| `machine.num_devices` | `cfg.machine` | Number of GPU devices | `1` |

Sources: [finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml#L1-L62), [finetune_tutorial_pbmc.yaml](get_model/config/finetune_tutorial_pbmc.yaml#L1-L64), [pc.yaml](get_model/config/machine/pc.yaml#L1-L6), [mac.yaml](get_model/config/machine/mac.yaml#L1-L6)

---

## Run Inference and Interpretation

After fine-tuning, switch the stage to `predict` to run inference or motif-level interpretation on specific genes.

```python
cfg = load_config('finetune_tutorial')
cfg.stage = 'predict'
cfg.task.test_mode = 'interpret'           # compute Jacobians for motif importance
cfg.task.gene_list = 'MYC,SOX10,SOX2,RET'  # genes to analyze
cfg.finetune.checkpoint = './checkpoint-best.pth'
cfg.dataset.zarr_path = './astrocyte.zarr'
cfg.dataset.celltypes = 'astrocyte'

run(cfg)
```

The `test_mode` field determines what `predict_step` computes:

| `test_mode` | Output | Use Case |
|-------------|--------|----------|
| `"inference"` | Predicted vs. observed expression per gene | Quantitative prediction benchmark |
| `"interpret"` | Jacobians + embeddings for each motif layer | Identify which TF motifs drive expression |
| `"perturb"`` | WT vs. mutated prediction for specified regions | In-silico mutagenesis / variant effect |

Sources: [run_region.py](get_model/run_region.py#L208-L310), [finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml#L48-L53)

---

## Fine-Tuning on PBMC Data (Multi-Cell-Type)

For datasets with multiple cell types, the PBMC tutorial config demonstrates LoRA-based fine-tuning with cell-type leave-out evaluation:

```python
from get_model.config.config import load_config
from get_model.run_region import run_zarr as run

celltype_for_modeling = [
    'memory_b', 'cd14_mono', 'gdt', 'cd8_tem_1', 'naive_b',
    'mait', 'intermediate_b', 'cd4_naive', 'cd8_tem_2', 'cd8_naive',
    'cd4_tem', 'cd4_tcm', 'cd16_mono', 'nk', 'cdc', 'treg'
]

cfg = load_config('finetune_tutorial_pbmc')
cfg.stage = 'fit'
cfg.dataset.zarr_path = './pbmc10k_multiome.zarr'
cfg.dataset.celltypes = ','.join(celltype_for_modeling)
cfg.dataset.leave_out_celltypes = 'cd4_tcm'   # held out for zero-shot evaluation
cfg.dataset.quantitative_atac = True
cfg.finetune.checkpoint = './checkpoint-best.pth'
cfg.finetune.use_lora = True
cfg.finetune.layers_with_lora = ['region_embed', 'encoder']
cfg.machine.num_devices = 1
cfg.machine.batch_size = 8

run(cfg)
```

> [!TIP]
> As a sanity check for your data processing pipeline, train a motif→ATAC model from scratch on a single cell type with `predict_atac.ipynb`. If the data is properly processed with decent depth (>3M reads), performance should rapidly (<10 epochs) reach ~0.7 Pearson when leaving out chr10, chr11.

Sources: [finetune_tutorial_pbmc.yaml](get_model/config/finetune_tutorial_pbmc.yaml#L1-L64), [finetune_pbmc.ipynb](tutorials/finetune_pbmc.ipynb#L1-L100), [README.md](README.md#L50-L55)

---

## Project Structure Reference

The following diagram highlights the files and directories most relevant for getting started:

```
.
├── 📦 get_model/              # Core package
│   ├── config/                # ← Hydra YAML configs (start here)
│   │   ├── finetune_tutorial.yaml      # Astrocyte fine-tune config
│   │   ├── finetune_tutorial_pbmc.yaml  # PBMC fine-tune config
│   │   ├── pretrain_tutorial.yaml       # Pretrain config
│   │   ├── model/               # Model architecture variants
│   │   ├── finetune/            # Fine-tune / pretrain defaults
│   │   └── machine/             # Hardware-specific settings
│   ├── model/                 # Model implementation
│   ├── dataset/               # Data loading & collation
│   ├── run_region.py          # ← Primary entry point (run_zarr)
│   └── run.py                 # LitModel base class
├── 📓 tutorials/              # Step-by-step notebooks
│   ├── prepare_pbmc.ipynb     # Data preparation
│   ├── finetune_pbmc.ipynb    # Fine-tuning walkthrough
│   ├── infer_astrocyte.ipynb  # Inference walkthrough
│   └── predict_atac.ipynb     # Motif → ATAC prediction
├── 🗃️ data/                   # Reference genomic data (motifs, insulation)
├── env.yml / env_osx.yml      # Conda environments
└── pyproject.toml             # Package metadata & dependencies
```

Sources: [get_model/config/](get_model/config), [tutorials/](tutorials), [pyproject.toml](pyproject.toml#L1-L198)

---

## Where to Go Next

Now that you have GET installed and have run your first fine-tuning, explore the architecture and advanced workflows:

| If you want to… | Read this |
|-----------------|-----------|
| Understand how the transformer, motif scanner, and region embedding fit together | [Architecture Overview](3-architecture-overview) |
| Learn how motif PWMs are encoded and scanned across peaks | [Motif Scanner and PWM Encoding](4-motif-scanner-and-pwm-encoding) |
| Master LoRA adapters, layer freezing, and multi-checkpoint loading | [LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow) |
| Prepare your own Zarr datasets from raw FASTQ / Cell Ranger outputs | [Zarr Dataset and Data Loading](11-zarr-dataset-and-data-loading) |
| Customize model variants (add Hi-C heads, change encoder depth, etc.) | [Custom Model Variants and Extension](16-custom-model-variants-and-extension) |
| Decode the Hydra YAML composition system and all config groups | [Hydra Configuration System](13-hydra-configuration-system) |

For the full tutorial notebooks, see the `tutorials/` directory or start with [Data processing](tutorials/prepare_pbmc.ipynb) → [Fine-tune & Interpretation](tutorials/finetune_pbmc.ipynb).
