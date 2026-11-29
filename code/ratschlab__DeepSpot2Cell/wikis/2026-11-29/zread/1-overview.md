
This page is your entry map to **DeepSpot2Cell** — a deep learning framework that predicts *virtual single-cell spatial transcriptomics* from routine H&E histopathology images, trained only on spot-level data. Here you will learn what problem the project solves, how its end-to-end workflow fits together, what lives inside the repository, and where to continue reading in this documentation.

## What is DeepSpot2Cell?

Spatial transcriptomics platforms face a fundamental resolution trade-off: Visium measures gene expression on 55 μm spots that each contain multiple cells, while true single-cell platforms such as Xenium are far more expensive and less widely available. **DeepSpot2Cell bridges this gap** — it trains on cheap, abundant spot-level Visium data and then, at inference time, predicts gene expression *per cell* by leveraging cell segmentation masks on the H&E image. This is why the paper calls the output "virtual single-cell spatial transcriptomics".

The key facts, verified directly from the repository's own summary and README, are:

- Predicts per-cell gene expression from H&E images **without requiring single-cell ground truth during training** — supervision comes from Visium spots only
- Fuses three visual contexts per cell: the cropped **cell tile**, the containing **spot tile** (55 μm), and **neighboring spot tiles**
- Morphology features come from pretrained **pathology foundation models** (UNI, H-optimus-0, Phikon v2)
- Built on **PyTorch Lightning**, Python 3.9+, MIT licensed; presented at NeurIPS 2025 (Imageomics workshop)

Sources: [README.md](README.md#L1-L17), [llms.txt](llms.txt#L1-L24)

The formal definition of the method was published as a preprint by Kalin Nonchev, Glib Manaiev, Viktor H. Koelzer, and Gunnar Rätsch (ETH Zurich), with all analysis performed in ETH's Leonhard Med secure research environment.

Sources: [README.md](README.md#L9-L11), [README.md](README.md#L98-L102)

## The End-to-End Workflow

The repository is organized around a three-stage pipeline. Understanding this pipeline is the best mental model for navigating everything else, because each stage corresponds to specific entry-point scripts:

```mermaid
flowchart LR
    A["H&E slide + Visium/Xenium\ndata (HEST format)"] --> B["1 · Preprocessing\ndataset_creation_visium.py\ndataset_creation_xenium.py"]
    B --> C["Expression tensors (h5)\n+ Foundation model\nembeddings (npy)"]
    C --> D["2 · Training\nscripts/train.py\ndeepspot2cell/model.py"]
    E["YAML config"] --> D
    D --> F["Checkpoints +\ndataset_stats.pt"]
    F --> G["3 · Inference / Evaluation\nevaluation_visium.py\nevaluation_xenium.py"]
    G --> H["Per-cell gene\nexpression predictions"]
```

During **preprocessing**, slide images are cropped into tiles and passed through a pathology foundation model to produce morphology embeddings, while gene expression is normalized and stored. During **training**, the Lightning entry script loads a YAML configuration, builds the dataset, and trains the model with spot-level losses. During **inference and evaluation**, trained checkpoints are applied to new slides — with cell segmentation masks turning spot predictions into per-cell predictions — and benchmarked against Visium or Xenium ground truth.

Sources: [scripts/train.py](scripts/train.py#L1-L17), [configs/training.example.yaml](configs/training.example.yaml#L1-L9), [tutorials/README.md](tutorials/README.md#L3-L9)

## What's Inside the Repository

The repository is compact and cleanly layered: a core Python package, thin CLI scripts on top of it, declarative YAML configs, and self-contained tutorial notebooks. The public API is intentionally small — the model and dataset classes are exported directly from the package root:

```python
from .model import DeepSpot2Cell, Phi, Rho, GeneProjectionHead
from .dataloader import DS2CDataset
```

Sources: [deepspot2cell/__init__.py](deepspot2cell/__init__.py#L1-L4)

| Path | Role | Key entry points |
|---|---|---|
| `deepspot2cell/` | Core library | `model.py` (LightningModule), `dataloader.py` (`DS2CDataset`), `loss.py`, `dataset_creation_visium.py`, `dataset_creation_xenium.py`, `generate_hybrid_gene_list.py` |
| `deepspot2cell/utils/` | Shared helpers | `utils_dataloader.py`, `utils_image.py` (registers foundation models) |
| `scripts/` | CLI workflows | `train.py`, `evaluation_visium.py`, `evaluation_xenium.py`, `update_citations.py` |
| `configs/` | Declarative settings | `training.example.yaml`, `dataset.example.yaml` |
| `tutorials/` | Hands-on learning | Three notebooks: preprocessing → training → inference, plus `notebook_utils.py` |
| `example_data/` | runnable sample | `ZEN38.h5ad` Xenium data + `ZEN38.jpg` H&E image in HEST format |
| `figures/` | Documentation assets | `architecture.jpg` (method figure) |

Sources: [tutorials/README.md](tutorials/README.md#L1-L16), [example_data/README.md](example_data/README.md#L1-L12)

Installation is a single conda environment plus an editable pip install, which is the first step of every tutorial notebook:

```bash
conda env create -f environment.yaml
conda activate deepspot2cell
pip install -e .
```

Sources: [README.md](README.md#L31-L37)

## Architecture at a Glance

The model, `DeepSpot2Cell`, is a PyTorch `LightningModule` that follows a **DeepSet-style Phi–Rho ensemble design**: many small MLPs encode (Phi) each cell's morphology embedding and the spot context, cells are aggregated with a permutation-invariant pooling, and a second ensemble of MLPs decodes (Rho) the pooled representation into gene expression. This is the conceptual view:

```mermaid
flowchart TD
    CE["Cell tile embeddings\n[B, C, D]"] --> PC["Phi cell ensemble\nn_ensemble_phi MLPs"]
    SC["Spot + neighbor spot\nembeddings"] --> PS["Phi spot ensemble"]
    PC --> OPT["Optional: CellAttentionModule\n+ CellPositionalEncoding"]
    OPT --> POOL["Invariant pooling\nsum / mean"]
    PS --> POOL
    POOL --> CAT["Concatenate cell +\ncontext features"]
    CAT --> RHO["Rho ensemble or\nGeneProjectionHead"]
    RHO --> OUT["Per-cell gene\nexpression"]
    OUT -.-> LOSS["Spot-level loss:\nmse / pearson_mse /\nhuber / pearson_huber"]
```

> [!TIP]
> The invariant **sum pooling** is the mathematical bridge that makes the whole method work: because summing per-cell outputs is commutative, a model supervised only on spot totals can still be decomposed at inference time into per-cell predictions. This is why `pooling: sum` is the default in the config.

Each building block lives in one file and has a single responsibility — use this table as your map when you later read the source:

| Component | File reference | Responsibility |
|---|---|---|
| `CellAttentionModule` | [deepspot2cell/model.py](deepspot2cell/model.py#L23-L27) | Multi-head self-attention so cells exchange morphological context *before* aggregation (optional) |
| `Phi` | [deepspot2cell/model.py](deepspot2cell/model.py#L97-L111) | 2-layer MLP encoder applied per cell embedding and per spot/context embedding |
| `Rho` | [deepspot2cell/model.py](deepspot2cell/model.py#L113-L125) | Decoder MLP ending in `Softplus` (expression is non-negative) |
| `GeneProjectionHead` | [deepspot2cell/model.py](deepspot2cell/model.py#L128-L134) | Bilinear gene-conditioned head enabling panel-agnostic inference via gene embeddings (optional) |
| `CellPositionalEncoding` | [deepspot2cell/model.py](deepspot2cell/model.py#L160-L179) | Learned embedding from normalized (x, y) cell coordinates within a patch (optional) |
| `DeepSpot2Cell` | [deepspot2cell/model.py](deepspot2cell/model.py#L182-L215) | The LightningModule wiring ensembles, losses, and scheduling together |

In the forward pass, cell embeddings flow through the Phi cell ensemble (optionally through attention and positional encoding), while the spot's own embedding and the mean of its neighbors' embeddings flow through the Phi spot ensemble; the two feature streams are concatenated before Rho produces per-cell expression. The ensemble members (default 8 per the example config) are aggregated at the end, smoothing predictions.

Sources: [deepspot2cell/model.py](deepspot2cell/model.py#L328-L366), [deepspot2cell/model.py](deepspot2cell/model.py#L370-L424), [configs/training.example.yaml](configs/training.example.yaml#L1-L207)

> [!TIP]
> When choosing `phi2rho_size`, the config documents the practical pairing: **512 for phikonv2 (embedding dim 768) and 2048 for hoptimus1 (embedding dim 1536)** — the hidden size should scale with the input embedding dimension of your chosen foundation model.

Sources: [configs/training.example.yaml](configs/training.example.yaml#L1-L207), [deepspot2cell/model.py](deepspot2cell/model.py#L370-L424)

The full method figure from the paper shows how the cell tile, the containing spot tile, and neighbor spot tiles enter the model during training:

![DeepSpot2Cell architecture](https://github.com/ratschlab/DeepSpot2Cell/blob/main/figures/architecture.jpg?raw=true)

Sources: [README.md](README.md#L15-L17)

## Key Capabilities

Three dimensions define how you configure DeepSpot2Cell for your experiment: which **foundation model** provides morphology embeddings, which **loss** supervises the spot predictions, and which **optional modules** you enable.

| Foundation model | Source | Configuration note |
|---|---|---|
| UNI | `MahmoodLab/UNI` (Hugging Face) | Adjust model paths in config |
| H-optimus-0 | `bioptimus/H-optimus-0` (Hugging Face) | Embedding dim 1536 → `phi2rho_size: 2048` |
| Phikon v2 | `owkin/phikon-v2` (Hugging Face) | Embedding dim 768 → `phi2rho_size: 512` |

Sources: [README.md](README.md#L48-L58), [configs/training.example.yaml](configs/training.example.yaml#L1-L207)

| Loss option | Category | Behavior |
|---|---|---|
| `mse` | Standard | Plain MSE on spot expression |
| `pearson_mse` | Hybrid | Adds a Pearson-correlation penalty alongside MSE |
| `huber` | Robust | Huber loss with configurable `delta` |
| `pearson_huber` | Hybrid | Pearson penalty plus Huber with `delta` |

Sources: [deepspot2cell/model.py](deepspot2cell/model.py#L232-L248), [deepspot2cell/loss.py](deepspot2cell/loss.py#L12-L19)

Beyond these, the constructor exposes an optional auxiliary **spot-consistency loss** (`aux_loss_weight`), **context dropout** on neighbor embeddings for regularization, and a physically-motivated `predict_then_sum` mode that applies Rho per cell in linear space before summing — respecting transcript additivity. All of these are simple YAML switches rather than code changes.

Sources: [deepspot2cell/model.py](deepspot2cell/model.py#L290-L327), [configs/training.example.yaml](configs/training.example.yaml#L1-L207)

## Configuration-Driven Operation

Every stage of the workflow is controlled by a YAML file rather than command-line flags, so experiments are reproducible by versioning one file. The training config is organized into six sections, each mapping to one concern of the pipeline:

| Config section | Controls |
|---|---|
| `experiment` | Run name, random seed, output directory |
| `data` | Data folder, dataset variant suffix, foundation model name/weights, train/val/test splits, QC thresholds |
| `normalization` | CPM normalization (`norm_counts: 10000`) + `log1p`, optional z-score / min-max |
| `dataloader` | Batch size, number of workers |
| `model` | Optimizer, ensemble size, hidden dims, loss type, pooling, optional modules, LR schedule |
| `trainer` | Lightning settings: epochs, precision, early stopping, checkpointing |

Sources: [configs/training.example.yaml](configs/training.example.yaml#L1-L9), [configs/training.example.yaml](configs/training.example.yaml#L181-L207)

> [!TIP]
> The `data` section encodes a naming contract: preprocessing writes into `expressions{dataset_variant}/` and `embeddings{dataset_variant}/{model_name}/`, and training reads those exact directories back. If your training run cannot find tensors, the first thing to check is that the `dataset_variant` and `model_name` strings match between your preprocessing and training configs.

Sources: [configs/training.example.yaml](configs/training.example.yaml#L14-L31)

Note also the split semantics that define the method's supervision story: **training and validation splits are Visium** (`cell_gt_available: false`, spot-level loss only), while the **test split is Xenium** (`cell_gt_available: true`) so that evaluation can score true per-cell accuracy.

Sources: [configs/training.example.yaml](configs/training.example.yaml#L41-L68)

## Where to Go Next

This page gave you the map; the catalog takes you on the tour. The recommended progression for a beginner mirrors how you would actually use the tool — install and run it first, then go deep into internals:

| Step | Page | Why read it now |
|---|---|---|
| 1 | [Quick Start](2-quick-start) | Install the environment and run your first command end-to-end |
| 2 | [Tutorial Notebook Series](3-tutorial-notebook-series) | Walk through preprocessing → training → inference in notebooks |
| 3 | [Example Data and HEST Format](4-example-data-and-hest-format) | Understand the `ZEN38` sample and the HEST data format it follows |
| 4 | [Configuration Files Primer](5-configuration-files-primer) | Learn to adapt the YAML configs to your own data |
| 5 | [Virtual Single-Cell ST Problem](6-virtual-single-cell-st-problem) | Formalize the problem introduced qualitatively on this page |
| 6 | [Architecture Overview](7-architecture-overview) | Deep dive into the Phi–Rho ensemble sketched above |
