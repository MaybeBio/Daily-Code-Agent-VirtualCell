

**GET (General Expression Transformer)** is a foundation model that learns to predict transcriptional regulation across human cell types by integrating DNA sequence motifs, chromatin accessibility (ATAC-seq), and three-dimensional genome organization into a unified transformer architecture. Published in *Nature* (2024), GET represents a paradigm shift from single-modality genomics models toward a composable, multi-task framework capable of pretraining on massive multi-cell-type datasets and fine-tuning for cell-type-specific prediction, perturbation analysis, and Hi-C contact map inference.

Sources: [README.md](/README.md#L1-L5), [get_model/model/model.py](/get_model/model/model.py#L258-L290)

## What GET Solves

Traditional computational genomics approaches treat each regulatory prediction task — gene expression, chromatin accessibility, chromatin contact maps — as independent problems with bespoke models. GET unifies these under a single pretrained backbone by recognizing a shared latent structure: **cis-regulatory elements are characterized by transcription factor motif occupancy, shaped by chromatin accessibility, and organized through 3D genome folding**. By pretraining on hundreds of cell types with masked prediction objectives, GET learns a general representation of regulatory grammar that transfers efficiently to new cell types and tasks through fine-tuning with LoRA.

The model operates on two complementary input modalities:

| Input Modality | Description | Granularity |
|---|---|---|
| **Nucleotide sequence** | One-hot encoded DNA across ATAC peaks, scanned by motif PWM kernels | Per-basepair within peaks |
| **ATAC signal** | Chromatin accessibility track values aligned to peak regions | Per-basepair within peaks |
| **Region motif vectors** | Pre-computed motif × region matrices (for region-level models) | Per-genomic-region |

Sources: [README.md](/README.md#L84-L92), [get_model/model/modules.py](/get_model/model/modules.py#L135-L180), [get_model/model/model.py](/get_model/model/model.py#L258-L290)

## Architecture at a Glance

GET follows a four-stage processing pipeline that progressively transforms raw genomic inputs into task-specific predictions. Each stage is a composable module, enabling both nucleotide-level and region-level model variants to share the same transformer backbone and task heads.

```mermaid
flowchart TB
    subgraph Input["Input Layer"]
        DNA["🧬 DNA Sequence<br/>(one-hot, 4 channels)"]
        ATAC["📊 ATAC Signal<br/>(accessibility track)"]
        MOTIF_VEC["📦 Region Motif Vector<br/>(pre-computed, 283-dim)"]
    end

    subgraph Stage1["Stage 1: Motif Scanning"]
        MS["MotifScanner<br/>Conv1d(4→637, kernel=29)<br/>PWM-initialized, optional learnable"]
    end

    subgraph Stage2["Stage 2: ATAC Attention & Region Embedding"]
        ASP["ATACSplitPool<br/>Joint motif+ATAC convolution<br/>→ peak-level pooling"]
        RE["RegionEmbed<br/>Linear(800→768)"]
    end

    subgraph Stage3["Stage 3: Transformer Encoder"]
        ENC["GETTransformer<br/>12-layer, 12-head<br/>Flash Attention supported<br/>Stochastic depth (DropPath)"]
    end

    subgraph Stage4["Stage 4: Task-Specific Heads"]
        EXP["ExpressionHead<br/>Linear(768→2)"]
        ATAC_H["ATACHead<br/>MLP(768→256→1)"]
        HIC["HiCHead<br/>OuterProductMean"]
        CM["ContactMapHead<br/>ResNet Conv2d"]
    end

    DNA --> MS
    MS --> ASP
    ATAC --> ASP
    ASP --> RE
    RE --> ENC
    MOTIF_VEC -.->|"region-level<br/>variant bypass"| RE

    ENC --> EXP
    ENC --> ATAC_H
    ENC --> HIC
    ENC --> CM

    style Input fill:#e8f4fd,stroke:#2196f3
    style Stage1 fill:#fff3e0,stroke:#ff9800
    style Stage2 fill:#e8f5e9,stroke:#4caf50
    style Stage3 fill:#f3e5f5,stroke:#9c27b0
    style Stage4 fill:#fce4ec,stroke:#e91e63
```

> [!TIP]
> The nucleotide-level model (GETPretrain/GETFinetune) uses all four stages starting from raw DNA. The region-level model (GETRegionPretrain/GETRegionFinetune) bypasses MotifScanner and ATACSplitPool, operating directly on pre-computed motif vectors — this is dramatically faster for fine-tuning when motif features are already available.

Sources: [get_model/model/model.py](/get_model/model/model.py#L258-L290), [get_model/model/model.py](/get_model/model/model.py#L397-L435), [get_model/model/modules.py](/get_model/model/modules.py#L135-L180), [get_model/model/modules.py](/get_model/model/modules.py#L850-L1000), [get_model/model/transformer.py](/get_model/model/transformer.py#L100-L250)

## Model Variants

GET provides a family of model configurations organized along two axes: **input granularity** (nucleotide vs. region) and **training objective** (pretrain vs. fine-tune vs. multi-task). All variants inherit from `BaseGETModel`, which provides unified loss computation (`GETLoss`), regression metrics (`RegressionMetrics`), and layer freezing utilities.

| Model Class | Input | Objective | Key Difference |
|---|---|---|---|
| `GETPretrain` | Nucleotide | Masked prediction | Mask tokens replace ~50% of region embeddings; reconstructs original embeddings |
| `GETFinetune` | Nucleotide | Expression prediction | ExpressionHead with softplus activation; no masking |
| `GETFinetuneGBM` | Nucleotide | Expression + ATAC | Dual heads: ExpressionHead + ATACHead on encoder and pre-encoder outputs respectively |
| `GETRegionPretrain` | Region motif | Masked prediction | Operates on 283-dim motif vectors; uses CLS token |
| `GETRegionFinetune` | Region motif | Expression prediction | CLS token + ExpressionHead per region |
| `GETRegionFinetuneHiC` | Region motif | Hi-C prediction | HiCHead (OuterProductMean) on encoder output |
| `GETRegionFinetuneExpHiCABC` | Region motif | Expression + Hi-C + ABC | Triple output with contact map heads and distance prior fusion |
| `MLPRegionFinetune` | Region motif | Expression (baseline) | 3-layer MLP without transformer — used as ablation baseline |

> [!TIP]
> When fine-tuning on a new cell type, start with `GETRegionFinetune` using pre-computed motif vectors rather than `GETFinetune` with raw nucleotides. The region-level path avoids recomputing motif scans each epoch and converges significantly faster while achieving comparable performance.

Sources: [get_model/model/model.py](/get_model/model/model.py#L258-L435), [get_model/model/model.py](/get_model/model/model.py#L460-L700), [get_model/model/model.py](/get_model/model/model.py#L800-L1000)

## Project Structure

```
get_model/
├── config/                    # Hydra configuration system
│   ├── config.py              # Dataclass-based config schema (Config, RegionConfig)
│   ├── model/                 # Model architecture YAML configs
│   ├── machine/               # Hardware/environment configs
│   ├── finetune/              # Fine-tuning preset configs
│   └── *.yaml                 # Top-level experiment configs
├── model/
│   ├── model.py               # All model variants (GETPretrain, GETFinetune, etc.)
│   ├── modules.py             # Composable building blocks (MotifScanner, ATACSplitPool, heads)
│   ├── transformer.py         # Attention, Block, GETTransformer (with Flash Attention)
│   ├── motif.py               # MEME file parser for PWM initialization
│   ├── position_encoding.py   # Absolute positional encoding
│   └── pooling.py             # Pooling utilities
├── dataset/
│   ├── zarr_dataset.py        # Zarr-backed dataset classes (PretrainDataset, InferenceDataset)
│   ├── collate.py             # Batch collation functions for variable-length peaks
│   └── utils.py               # Dataset utility functions
├── run.py                     # LitModel (Lightning training loop), checkpoint loading, LoRA integration
├── lora.py                    # LoRA weight extraction and merging utilities
├── task.py                    # Task definitions (MutationTask, PeakInactivationTask)
├── optim.py                   # Optimizer with layer-wise LR decay
├── custom_callbacks.py        # Lightning callbacks
└── utils.py                   # Shared utilities (schedulers, checkpoint helpers)

data/                          # Reference data bundled with the repo
├── consensus_pwms.meme        # PWM motifs (downloaded at first use)
├── gencode.v40.annotation.gtf.gz
└── *.feather                  # CTCF motif counts, insulation scores

tutorials/                     # Jupyter notebook tutorials
├── prepare_pbmc.ipynb         # Data preprocessing walkthrough
├── finetune_pbmc.ipynb        # Fine-tuning & interpretation
├── predict_atac.ipynb         # Motif → ATAC prediction demo
├── pretrain_pbmc.ipynb        # Continued pretraining demo
└── infer_astrocyte.ipynb      # Inference on preprocessed data
```

Sources: [README.md](/README.md#L84-L120), [get_model/config/config.py](/get_model/config/config.py#L1-L200), [get_model/run.py](/get_model/run.py#L1-L100)

## Key Design Principles

**Composable modularity** is the architectural backbone of GET. Every processing stage — motif scanning, ATAC integration, region embedding, transformer encoding, and task prediction — is an independent `BaseModule` subclass with its own `Config` dataclass. This enables Hydra-driven instantiation (`instantiate(cfg.model)`) where any component can be swapped, extended, or frozen without modifying surrounding code.

**PWM-initialized convolution** distinguishes GET from generic sequence models. The `MotifScanner` initializes its Conv1d kernels from 637 position-weight matrices parsed from a MEME file, grounding the model in established transcription factor binding biology. These kernels are optionally learnable (`learnable: True`) or frozen (`learnable: False`), with motif scores normalized by per-cell-type running statistics (`motif_mean_std`).

**ATAC-modulated region representation** is the mechanism by which chromatin accessibility conditions motif activity. `ATACSplitPool` performs joint convolution over pooled motif features and log-transformed ATAC signal, then concatenates the joint representation with the motif-only pooled features — producing a cell-type-specific embedding per peak region even though the motif scanner itself is shared across cell types.

**Masked pretraining** follows the BERT paradigm: during pretraining, approximately 50% of region embeddings are replaced with a learnable mask token, and the model must reconstruct the original (unmasked) embeddings via a linear projection head. This forces the transformer encoder to learn contextual relationships between regulatory regions.

Sources: [get_model/model/modules.py](/get_model/model/modules.py#L135-L180), [get_model/model/modules.py](/get_model/model/modules.py#L850-L1000), [get_model/model/model.py](/get_model/model/model.py#L258-L290), [get_model/model/transformer.py](/get_model/model/transformer.py#L100-L250)

## Installation

GET supports three installation paths. For most users, the pip install is sufficient to use the model and analysis packages:

```bash
pip install git+https://github.com/GET-Foundation/get_model.git@master
```

For full reproducibility including the analysis interface ([gcell](https://github.com/GET-Foundation/gcell)), interactive genome browser ([genomespy](https://github.com/fuxialexander/genomespy)), and R causal discovery (`r-pcalg`), use the conda environment:

```bash
mamba env create -f env.yml
```

For containerized execution with CUDA support, a Docker image is available:

```bash
docker pull fuxialexander/get_model:latest
docker run --entrypoint /bin/bash -it --gpus all fuxialexander/get_model
```

Preprocessed tutorial datasets are hosted on Zenodo: [astrocyte](https://zenodo.org/records/14614947) and [pbmc10k_multiome](https://zenodo.org/records/14915449). Pretrained checkpoints and inference results are available via the demo S3 bucket (`s3://2023-get-xf2217/get_demo/`).

Sources: [README.md](/README.md#L26-L82), [env.yml](/env.yml#L1-L1)

## Where to Go Next

The documentation is organized to guide you from first steps through deep architectural understanding:

**Getting Started** — If you want to run GET right away:
- → [Quick Start](2-quick-start): End-to-end walkthrough from installation to your first prediction

**Deep Dive: Model Components** — If you want to understand *how* GET works internally:
- → [Architecture Overview](3-architecture-overview): Full data flow diagram and module interaction map
- → [Motif Scanner and PWM Encoding](4-motif-scanner-and-pwm-encoding): How DNA sequence becomes motif activity
- → [Region Embedding and ATAC Attention](5-region-embedding-and-atac-attention): How accessibility modulates motif representations
- → [Transformer Encoder with Flash Attention](6-transformer-encoder-with-flash-attention): Encoder architecture and attention mechanisms
- → [Task-Specific Prediction Heads](7-task-specific-prediction-heads): Expression, ATAC, Hi-C, and contact map heads

**Deep Dive: Training and Fine-Tuning** — If you want to train or adapt GET:
- → [Pretraining with Masked Prediction](8-pretraining-with-masked-prediction): Masked region prediction objective
- → [LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow): Parameter-efficient adaptation to new cell types
- → [Interpretation via Jacobian Analysis](10-interpretation-via-jacobian-analysis): Attribution and causal discovery

**Deep Dive: Data Pipeline** — If you need to prepare your own datasets:
- → [Zarr Dataset and Data Loading](11-zarr-dataset-and-data-loading): Dataset classes and data format
- → [Collate Functions and Batching](12-collate-functions-and-batching): Handling variable-length genomic regions

**Deep Dive: Configuration and Execution** — If you need to customize experiments:
- → [Hydra Configuration System](13-hydra-configuration-system): Config composition and overrides
- → [Model Config YAML Reference](14-model-config-yaml-reference): Complete YAML schema documentation
- → [Lightning Training Loop and Run Entry](15-lightning-training-loop-and-run-entry): Training orchestration

**Advanced Topics** — For specialized use cases:
- → [Custom Model Variants and Extension](16-custom-model-variants-and-extension): Building new model variants
- → [Perturbation and Mutation Analysis](17-perturbation-and-mutation-analysis): In-silico mutagenesis workflows
- → [Hi-C and Contact Map Prediction](18-hi-c-and-contact-map-prediction): 3D genome modeling
