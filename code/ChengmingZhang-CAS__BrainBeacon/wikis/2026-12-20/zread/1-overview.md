

This page is your entry point to **BrainBeacon** — a cross-species foundation model for single-cell–resolved brain spatial transcriptomics. Here you will learn what problem the model solves, how the repository is organized, and how its dual-stage architecture turns raw spatial transcriptomics data into embeddings you can use for annotation, clustering, and in-silico perturbation. By the end of this page, you should be able to orient yourself in the codebase and choose a hands-on path forward.

## What is BrainBeacon?

Understanding the brain's cellular architecture across species is a fundamental goal of neuroscience, but spatial transcriptomics data remain fragmented across organisms and platforms. BrainBeacon tackles this by pretraining a brain-specific foundation model on **BrainST-144M**, a large-scale cross-species spatial transcriptomics corpus. The model's official tagline captures its scope precisely: *"🧠 A cross-species foundation model for single-cell–resolved brain spatial transcriptomics"* [README.md](/README.md#L9), [README.md](/README.md#L12-L23).

The core idea is a **dual-stage Transformer architecture**: the first stage models transcriptional dependencies *within* a single cell, and the second stage models spatial context *between* cells in a tissue section. Its tokenization deliberately encodes domain structure — ranked gene expression, gene-wise spatial deviation, local cell density, and molecular features — so that geometry and biology are both visible to the model [README.md](/README.md#L16). After pretraining, BrainBeacon provides unified embeddings for downstream tasks such as cell type annotation, clustering, cross-species alignment, and in-silico perturbation [docs/index.md](/docs/index.md#L11-L16).

The high-level relationship between the pretraining corpus, the two Transformer stages, and downstream applications is captured in the official overview figure:

![BrainBeacon pretraining corpus, dual-stage architecture, and downstream applications](https://github.com/ChengmingZhang-CAS/BrainBeacon/blob/main/docs/_static/overview.png?raw=true)

*Figure: Overview of the BrainBeacon pretraining corpus, dual-stage architecture, and downstream applications* [README.md](/README.md#L18-L23)

## Key Capabilities at a Glance

BrainBeacon ships with ready-to-use pipelines and tutorial notebooks covering the most common spatial transcriptomics workflows. The table below maps each capability to its main entry point, so you can jump straight to what you need [README.md](/README.md#L12-L23), [docs/index.md](/docs/index.md#L11-L16):

| Capability | Main Pipeline | Tutorial / Benchmark Assets |
|---|---|---|
| Cell embeddings | `brainbeacon/pipeline/cell_embedding.py` | `docs/notebooks/02_cell_embeddings.ipynb` |
| Cell label transfer (annotation) | `brainbeacon/pipeline/cell_label_transfer.py` | `03_sn_to_st_annotation` / `03_st_to_st_annotation` notebooks |
| Cross-species annotation | `downstream_tasks/cell_label_transfer/` | `macaque_snrna_to_st.ipynb`, `st_macaque_to_human.ipynb` |
| Virtual gene perturbation (KO / OE) | `brainbeacon/pipeline/gene_perturbation.py` | `04_aging_ko/oe`, `05_experimental_ko/oe` notebooks |
| Cell niche perturbation | `downstream_tasks/cell_niche_perturbation/` | `CNP_injection.ipynb`, `CNP_replacement.ipynb` |
| Gene niche perturbation | `downstream_tasks/gene_niche_perturbation/` | `GNP_KO.ipynb`, `GNP_OE.ipynb` |
| Interpretability | `brainbeacon/pipeline/interpretability.py` | Attention-hook API on the model |
| Clustering & benchmarks | `downstream_tasks/cell_clustering/` | `benchmark_clustering_heffel2024.py` |

Sources: [readme.md](/downstream_tasks/readme.md#L1-L9), [index.md](/docs/notebooks/index.md#L1-L18)

## Repository at a Glance

The repository follows a conventional Python package layout with a clear separation between the model core, configuration, user-facing pipelines, and research assets. Python **3.10+** is required, and the scientific stack is built on `torch>=2.0`, `scanpy`, and `anndata` [pyproject.toml](/pyproject.toml#L17-L38). The top-level structure looks like this:

```text
BrainBeacon/
├── brainbeacon/              # Core Python package
│   ├── brain_beacon.py       # Stage 1 intra-cell model + pretraining dataset
│   ├── tokenizer.py          # Spatial-aware tokenization (1,662 lines)
│   ├── bbcellformer/         # Stage 2 model library (encoder, latent, decoder...)
│   ├── configs/              # Stage 1 / Stage 2 configs + vocabulary dicts
│   ├── pipeline/             # User-facing workflows (embeddings, transfer, perturbation)
│   └── evaluation/           # Metrics, clustering, label transfer, plotting
├── docs/                     # Sphinx/Myst documentation + tutorial notebooks
├── downstream_tasks/         # Benchmark scripts and task notebooks
├── pretrained/               # Checkpoint drop-in location (not in git)
├── prior_knowledge/          # Gene dictionary + ESM2 embeddings
└── tests/                    # Basic test suite
```

Inside the package, the most important module is **`bbcellformer`**, which groups the Stage 2 machinery into composable subpackages: `embedder/`, `encoder/`, `layer/` (including `flowformer.py` and `cosformer.py` attention variants), `latent/` (VAE and contrastive layers), `decoder/`, `head/`, `objective/`, and `pipeline/`. The central class, `OmicsFormer`, was adapted from CellPLM for BrainBeacon integration [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L12-L13). The `pipeline/` package is the practical surface you will call as a user [index.md](/brainbeacon/pipeline/__init__.py#L1-L8).

> [!TIP]
> Two directories look empty but are not trivial: `pretrained/` holds only a README because checkpoints are excluded from git for size reasons — you must download them separately and place both `.pt` files there before running any pipeline [README.md](/README.md#L69-L85).

Sources: [pyproject.toml](/pyproject.toml#L17-L38), [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L12-L52)

## Architecture Overview: The Dual-Stage Design

To read the diagram below, follow the arrows from left to right: raw spatial data enters at the left, is converted into structured tokens, flows through two serial Transformer stages, and finally yields embeddings consumed by downstream tasks. Each stage has its own checkpoint and configuration module [pipeline/cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L16-L22).

```mermaid
flowchart LR
    A[Spatial Transcriptomics Data<br/>AnnData across species & platforms] --> B[Tokenizer<br/>ranked expression + spatial deviation<br/>+ local cell density + ESM2 features]
    B --> C[Stage 1: Intra-Cell Transformer<br/>BrainBeacon class<br/>gene-token modeling + CE objective]
    C --> D[Stage 2: Inter-Cell Transformer<br/>OmicsFormer<br/>spatial context + latent VAE]
    D --> E[Unified Embeddings<br/>cell & gene representations]
    E --> F[Downstream Tasks<br/>annotation, clustering,<br/>cross-species transfer, KO/OE perturbation]
    C -.-> G[stage1 checkpoint]
    D -.-> H[stage2 checkpoint]
```

**Stage 1 — Intra-cell modeling.** The `BrainBeacon` class (defined in `brainbeacon/brain_beacon.py`) fuses three trainable embedding tables — gene identity, homology group, and RNA type — sums them into a per-token representation, then passes the sequence through a standard `nn.TransformerEncoder`. A linear classification head predicts masked gene tokens with cross-entropy loss, which is the pretraining objective for this stage [brain_beacon.py](/brainbeacon/brain_beacon.py#L240-L303). ESM2 protein embeddings are projected into the model dimension and injected alongside the token embeddings, and a dedicated neighbor-projection layer encodes gene-wise spatial deviation [brain_beacon.py](/brainbeacon/brain_beacon.py#L297-L305).

**Stage 2 — Inter-cell modeling.** The `OmicsFormer` class (in `bbcellformer/model/cellformer.py`) takes cell-level representations and models their spatial relationships. Its forward path is assembled from composable parts: an `OmicsEmbeddingLayer`, a mask builder (supporting an `'hidden'` mode with *spatial* sampling via `center_ratio` and `knn_k`), an encoder, a `LatentModel` (VAE by default), and a decoder or task head with objectives such as negative-binomial reconstruction [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L25-L92).

> [!TIP]
> If you are tracing pretraining behavior, note that the two stages live in different files with different idioms: Stage 1 is a compact, self-contained module in `brain_beacon.py`, while Stage 2 is the modular `OmicsFormer` adapted from CellPLM. Reading them in that order (Stage 1 first) makes the codebase far less intimidating [brain_beacon.py](/brainbeacon/brain_beacon.py#L240-L266), [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L13-L23).

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L240-L305), [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L25-L92), [README.md](/README.md#L16)

## Tokenization: How Your Data Becomes Model Input

Tokenization is where domain knowledge enters the pipeline. The vocabulary includes auxiliary tokens for **species** (human, mouse, macaque, marmoset), **technology** (MERFISH, Xenium, STARmap, SlideSeqV2, Stereo-seq, snRNA), and **local cell density** (5 bins), alongside real gene tokens. Sequences are capped at `MAX_LENGTH = 1000` with `AUX_TOKEN = 20` reserved slots [config.py](/brainbeacon/configs/config.py#L1-L32). The tokenizer also ships platform-specific geometry — per-platform cell radii and resolution estimates — so spatial features are computed consistently across MERFISH, Xenium, STARmap, SlideSeqV2, and Stereo-seq data [tokenizer.py](/brainbeacon/tokenizer.py#L38-L61).

| Vocabulary Component | Values | Purpose |
|---|---|---|
| Species tokens | human=3, mouse=4, macaque=5, marmoset=6 | Cross-species generalization |
| Technology tokens | merfish, xenium, starmap, slideseqv2, stereo, snrna | Platform-aware modeling |
| Density bin tokens | `cell_density_bin_0` … `_4` (IDs 15–19) | Local tissue context |
| Sequence limits | MAX_LENGTH=1000, AUX_TOKEN=20 | Fixed context window |

Sources: [config.py](/brainbeacon/configs/config.py#L1-L32)

## Prior Knowledge and Pretrained Resources

BrainBeacon does not learn everything from scratch; it injects curated prior knowledge at inference and pretraining time. Three resource files are required before any tutorial or pipeline will run: the **gene dictionary** (`prior_knowledge/gene_dict.h5ad`, mapping gene IDs to symbols and homology groups), **precomputed ESM2 protein embeddings**, and gene-wise normalization statistics [downstream_tasks/readme.md](/downstream_tasks/readme.md#L35-L49). The pretraining release ships two checkpoints — `stage1_fix_step_800000.pt` for Stage 1 and `stage2_ep280_200.pt` for Stage 2 — available via a temporary Zenodo link until formal publication [README.md](/README.md#L63-L74).

| Resource | File | Role |
|---|---|---|
| Gene dictionary | `prior_knowledge/gene_dict.h5ad` | Gene ID ↔ symbol ↔ homology group mapping |
| Protein embeddings | `prior_knowledge/esm2_embeddings_d5120.txt` / `.pt` | ESM2 molecular features injected into token embeddings |
| Stage 1 checkpoint | `pretrained/stage1_fix_step_800000.pt` | Intra-cell Transformer weights |
| Stage 2 checkpoint | `pretrained/stage2_ep280_200.pt` | Inter-cell Transformer weights |
| Normalization stats | `stereo-seq_gene_nonzero_means_metacell_2.npy` | Gene-wise nonzero mean expression for normalization |

Sources: [README.md](/README.md#L63-L85), [downstream_tasks/readme.md](/downstream_tasks/readme.md#L35-L49)

## Typical Workflow

The following flowchart shows the end-to-end path a beginner takes, from environment setup to obtaining embeddings. Every arrow corresponds to a step documented in detail on a later page of this guide:

```mermaid
flowchart TD
    S1[1. Install<br/>pip install from GitHub] --> S2[2. Download checkpoints<br/>place both .pt in pretrained/]
    S2 --> S3[3. Configure paths<br/>DEFAULT_PATHS in configs]
    S3 --> S4[4. Prepare AnnData<br/>spatial transcriptomics object]
    S4 --> S5[5. Tokenize<br/>tokenize_adata_in_memory]
    S5 --> S6[6. Run pipeline<br/>cell embedding / label transfer / perturbation]
    S6 --> S7[7. Analyze<br/>embeddings, metrics, plots]
```

Installation is deliberately minimal — BrainBeacon is installed directly from GitHub with a single `pip` command, and a clean virtual environment is recommended [README.md](/README.md#L28-L44). The inference path then flows through `cell_embedding.py`, which normalizes legacy configuration keys, loads both stage checkpoints, and delegates to the `ReconstructPipeline` from the `bbcellformer` library [pipeline/cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L16-L27).

Sources: [README.md](/README.md#L28-L44), [pipeline/cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L16-L27), [installation.md](/docs/installation.md#L1-L19)

## Suggested Reading Path

This documentation is organized as a Get Started track followed by a Deep Dive track. If you are new to BrainBeacon, we recommend this progression:

1. **[Quick Start](2-quick-start)** — run your first embedding extraction end-to-end.
2. **[Pretrained Weights and Data Setup](3-pretrained-weights-and-data-setup)** — download checkpoints and configure `DEFAULT_PATHS` correctly.
3. **[Tutorial Notebooks Guide](4-tutorial-notebooks-guide)** — choose a notebook matching your task (embedding, annotation, KO/OE).
4. **[Dual-Stage Architecture Overview](5-dual-stage-architecture-overview)** — begin the Deep Dive into how the model actually works.
5. Then specialize: tokenization details in **[Tokenization Pipeline](6-tokenization-pipeline)**, Stage 2 internals in **[OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers)**, and applications like **[Virtual Gene Perturbation: KO and OE](17-virtual-gene-perturbation-ko-and-oe)**.

If you use BrainBeacon in your work, the canonical citation is the bioRxiv preprint *BrainBeacon: A cross-species foundation model for single-cell resolved brain spatial transcriptomics* (2025) [README.md](/README.md#L88-L96).
