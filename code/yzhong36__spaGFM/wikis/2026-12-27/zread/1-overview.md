

This page introduces **spaGFM** — a scalable graph foundation model for spatial transcriptomics analyses — to developers who are new to the repository. You will learn what problem the model solves, how tissue data is transformed into something a Transformer can read, how the codebase is organized, and which entry points (Python APIs, command-line tools, pretrained checkpoints) are available. No prior experience with spatial transcriptomics is required; specialized deep-dives are linked throughout.

Sources: [README.md](README.md#L1-L7), [pyproject.toml](pyproject.toml#L5-L10)

## What Is spaGFM?

spaGFM is a **graph foundation model for spatial transcriptomics** — a family of deep learning models pre-trained once on large corpora, then reused for many downstream analyses. Spatial transcriptomics experiments measure gene expression while preserving *where each cell sits in a tissue*, producing rich "cellular maps". The challenge spaGFM addresses is that capturing tissue context over large cellular graphs makes training at scale difficult. Its central trick is to **serialize cellular neighborhoods through random walks**, converting spatial graph structure into sequences that a Transformer can process efficiently. The package is published as `spaGFM` v1.0.0 under an MIT license, with its core graph-model component living in the `spaGFM.stRoamer` sub-package.

Sources: [README.md](README.md#L7-L9), [pyproject.toml](pyproject.toml#L6-L10), [spaGFM/stRoamer/__init__.py](spaGFM/stRoamer/__init__.py#L1-L5)

## The Core Idea: Reading a Tissue Like a Language

A spatial transcriptomics dataset is naturally a **graph**: every cell is a node, and physically adjacent cells are connected by edges. A Transformer, however, expects flat *sequences* of tokens — like sentences. spaGFM bridges this gap by sampling random walks over the cellular graph: starting from each cell, it strolls through neighboring cells to build a short "sentence" describing that cell's local tissue context. Each walk becomes a token sequence fed to the network. This is implemented in the sampling utility `get_patterns`, which uses `torch_cluster.random_walk` (with unbiased walk parameters `p=1, q=1`) to produce `n_total_rw` walks of length `walk_length` per node.

The repository publishes this architecture under the name **stRoamer** — "roaming" through spatial neighborhoods. The stRoamer model itself is a **masked autoencoder with momentum contrast**: it hides parts of each walk sequence, trains Transformers to reconstruct what was hidden, and maintains frozen "teacher" copies of its encoders to stabilize learning. This self-supervised scheme means the model learns tissue structure without any labels.

![spaGFM model architecture](https://github.com/yzhong36/spaGFM/blob/main/fig/model.png?raw=true)

> [!TIP]
> A key design decision worth internalizing early: cell nodes are **not** fed to the model as raw gene-expression vectors. The graph builder initializes each node with embeddings from a pre-trained single-cell language model (scGPT), so spaGFM operates on top of an existing gene-representation layer rather than relearning it from scratch.

Sources: [spaGFM/stRoamer/utils/rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L5-L27), [spaGFM/stRoamer/models/stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L11-L24), [spaGFM/stRoamer/models/stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L56-L61), [spaGFM/stRoamer/models/encoder.py](spaGFM/stRoamer/models/encoder.py#L64-L73)

## Architecture at a Glance

To read the diagram below, follow the data left-to-right: a standard `.h5ad` single-cell file (AnnData format) is first converted into a PyTorch Geometric (PyG) graph, then random walks serialize each cell's neighborhood, and finally the dual Transformer stack produces one embedding vector per cell that downstream tools consume.

```mermaid
flowchart LR
    A["AnnData (.h5ad)<br/>expression + spatial coords"] --> B["Graph builder<br/>(initial_pyG_graph)<br/>Delaunay edges + scGPT node features"]
    B --> C["PyG Graph"]
    C --> D["Random Walk Sampler<br/>(get_patterns)<br/>n_total_rw walks × walk_length"]
    D --> E["rw_encoder<br/>(neighborhood Transformer)"]
    E --> F["subgraph_encoder<br/>(cell-level Transformer)"]
    F --> G["Per-cell embeddings"]
    G --> H["Downstream tasks<br/>clustering · label transfer · UMAP"]
```

During **pre-training**, masked sequences pass through a `subgraph_decoder` plus a learnable mask token to reconstruct hidden content, while frozen EMA copies of both encoders provide stable training targets. During **inference**, only the two encoders run, and their dual outputs (first-token embedding + mean-pooled embedding) are concatenated as the final cell representation.

Sources: [tutorials/01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L137-L165), [spaGFM/stRoamer/models/stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L31-L55), [spaGFM/stRoamer/models/encoder.py](spaGFM/stRoamer/models/encoder.py#L52-L66)

## Repository Layout

The repository is deliberately small and layered: a thin installable package (`spaGFM/`) wrapping the core `stRoamer` engine, two vendored single-cell foundation models (`scFM/`) used for node-feature initialization, and runnable notebooks demonstrating both supported workflows.

```
spaGFM/
├── spaGFM/                  ← installable Python package
│   └── stRoamer/            ← core graph foundation model
│       ├── models/          ← Transformer encoders & stRoamer model
│       ├── training/        ← pre-training + fine-tuning loops
│       ├── inference/       ← zero-shot & fine-tuned embedding extraction
│       ├── evaluation/      ← downstream benchmarking CLI
│       └── utils/           ← graph building, RW sampling, metrics, plotting
├── scFM/                    ← git submodules: scGPT & scConcept
├── tutorials/               ← two end-to-end Jupyter notebooks
├── fig/                     ← architecture figure
├── environment.yaml         ← conda environment definition
└── pyproject.toml           ← package metadata, dependencies, CLI entry points
```

| Directory | Role | Key Modules |
|---|---|---|
| `spaGFM/stRoamer/models/` | Network definition | `stRoamer.py`, `encoder.py`, fine-tuning variants |
| `spaGFM/stRoamer/training/` | Self-supervised pre-training and supervised fine-tuning | `train.py`, `run_train_ft.py` |
| `spaGFM/stRoamer/inference/` | Embedding extraction (zero-shot and fine-tuned) | `run_inference.py`, `inference_ft.py` |
| `spaGFM/stRoamer/evaluation/` | Benchmark workflows | `CLI_evaluation.py` |
| `spaGFM/stRoamer/utils/` | Data pipeline and helpers | `data_build.py`, `graph_build.py`, `rw_sampler.py`, `metric_eval.py` |
| `scFM/` | External foundation models (cloned as submodules) | `scGPT/`, `scConcept/` |
| `tutorials/` | Guided walkthroughs | `01_zeroshot_inference.ipynb`, `02_ft_inference.ipynb` |

Sources: [spaGFM/stRoamer/__init__.py](spaGFM/stRoamer/__init__.py#L1-L5), [pyproject.toml](pyproject.toml#L51-L54), [environment.yaml](environment.yaml#L50-L53)

## What You Can Do with spaGFM

Every major workflow is exposed twice: as a Python function (importable from `spaGFM.stRoamer.*`) and as a console command installed by `pip install -e .`. The six entry points declared in `pyproject.toml` cover the complete lifecycle — converting data, fine-tuning, running inference, evaluating results, and plotting.

| Console Command | Python Entry Point | Purpose |
|---|---|---|
| `spagfm-adata2pyg` | `utils.CLI_adata2pyg:main` | Convert `.h5ad` files to PyG graph files (Delaunay graph construction) |
| `spagfm-finetune` | `training.CLI_run_train_ft:main` | Fine-tune pretrained checkpoints on labeled data |
| `spagfm-finetune-inference` | `inference.CLI_run_inference_ft:main` | Extract embeddings with a fine-tuned model |
| `spagfm-inference` | `inference.CLI_inference:main` | Zero-shot embedding extraction |
| `spagfm-evaluate` | `evaluation.CLI_evaluation:main` | Benchmark downstream task performance |
| `spagfm-plot-umap` | `utils.CLI_plot_UMAP:main` | Visualize embeddings via UMAP |

For beginners, the two tutorials map directly onto the two primary use cases: **zero-shot inference** (use a pretrained model as-is, e.g., cell-type label transfer on CosMx lung data via a KNN classifier) and **fine-tuning inference** (adapt the model to your own labeled data first). Both notebooks follow the same four-step rhythm: download checkpoints from Hugging Face → load the model → build graphs from AnnData → run inference with a chosen `walk_length`.

> [!TIP]
> The `walk_length` parameter (e.g., 8, 32, 64) controls how much tissue context each cell "sees" — longer walks capture broader neighborhoods but change both runtime and embedding semantics. It is set per inference run via `model['params']['walk_length']`, making it your primary quality-vs-cost dial.

Sources: [pyproject.toml](pyproject.toml#L43-L49), [tutorials/01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L68-L95), [tutorials/01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L140-L165), [spaGFM/stRoamer/utils/CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L9-L13)

## Model Zoo and Runtime Requirements

Four pretrained checkpoints are hosted on Hugging Face (`tinywind123/spaGFM`), covering two species at two scales — so you can start without any training. Notebooks fetch them with a single `snapshot_download` call, and the same repository hosts the demo CosMx lung data used by the tutorials.

| Checkpoint | Species | Parameters | Typical Use |
|---|---|---|---|
| `human_36M` | Human | 36M | Fast experiments, CPU-friendly |
| `human_317M` | Human | 317M | Best zero-shot quality |
| `mouse_36M` | Mouse | 36M | Fast experiments (mouse data) |
| `mouse_317M` | Mouse | 317M | Best zero-shot quality (mouse data) |

The project targets **Linux + GPU** environments (tested on RHEL 8/9, SLES 15 SP6). The pinned conda environment provides Python 3.10 and PyTorch 2.10.0 for CUDA 12.6, with PyTorch Geometric for graph operations, scanpy/anndata for single-cell IO, and scGPT + scConcept installed as editable submodules under `scFM/`. Core runtime dependencies (usable without the optional `data` extra) are deliberately lean: `torch>=2.0` and `torch-geometric>=2.3` form the backbone.

Sources: [README.md](README.md#L44-L49), [README.md](README.md#L11-L20), [environment.yaml](environment.yaml#L1-L24), [pyproject.toml](pyproject.toml#L19-L37)

## Suggested Learning Path

This Overview gave you the mental model; the catalog below builds practical skill in layers. Follow the steps in order — each page assumes only what came before it.

| Step | Page | What You Will Gain |
|---|---|---|
| 1 | [Quick Start](2-quick-start) | Install the environment and run your first command |
| 2 | [Model Zoo and Pretrained Checkpoints](3-model-zoo-and-pretrained-checkpoints) | Choose the right checkpoint for your species and budget |
| 3 | [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial) | Label-transfer a real dataset with no training |
| 4 | [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial) | Adapt the model to your own labeled data |
| 5 | [Architecture Overview](6-architecture-overview) | Understand the internals behind the pipeline you just ran |

When you are ready to go deeper, the *Core Model Design* pages explain how random walks become sequences ([Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization)) and how the dual encoders and reconstruction objective work ([Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline), [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective), [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization)). The *Data Pipeline* pages cover the preprocessing details ([AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion), [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction), [Random Walk Pattern Sampling](13-random-walk-pattern-sampling)), and the *Inference and Evaluation* pages show how results are measured ([Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction), [Downstream Task Benchmarking](19-downstream-task-benchmarking)).
