

This page introduces the Helical repository: what it is, the problem it solves, how a typical workflow looks, and how the codebase is organized. It is written for developers who are new to both Helical and Bio Foundation Models. By the end, you will understand the library's purpose, recognize its core architectural pattern, and know exactly which documentation pages to read next. No prior knowledge of single-cell biology or deep learning frameworks is required beyond basic Python.

## What is Helical?

Helical builds the "Virtual AI Lab for Biological Discovery" — an open-source Python framework that provides access to state-of-the-art **Bio Foundation Models** across genomics, transcriptomics, and single-cell data modalities. Rather than requiring you to install, configure, and learn a different codebase for every published model, Helical simplifies the entire lifecycle of applying these models: model access, fine-tuning, and in-silico experimentation, all through a single Python interface [README](/README.md#L12-L25).

In practice, Helical lets you do three things with one consistent API: leverage the latest Bio Foundation Models through simple Python calls, run example notebooks for key downstream tasks (cell type annotation, perturbation prediction, reference mapping), and customize models and workflows for your own datasets and experiments [README](/README.md#L17-L22). The project is under active development, continuously adding new models, benchmarks, and utilities [README](/README.md#L22-L23).

![Helical Logo](https://github.com/helicalAI/helical/blob/release/docs/assets/logo_and_text_v2.png?raw=true)

The library is distributed as the `helical` package (currently version 3.1.13), requires Python 3.12, and is licensed under AGPLv3+ [pyproject.toml](/pyproject.toml#L5-L19). If you are wondering whether Helical fits your project: it is designed for computational biologists, researchers, and AI developers who work with foundation models like Geneformer or UCE on RNA and DNA data, and who value an up-to-date model library, a unified API, and efficient data processing [README](/README.md#L200-L208).

## The Core Pattern: Two Methods, Every Model

The single most important design decision in Helical is that **every model exposes the same two-step workflow**. All foundation models inherit from a common base class that mandates `process_data()` (turn your data into a model-ready dataset) and `get_embeddings()` (run the model and return embeddings as a NumPy array). This contract is enforced both as an abstract class, `HelicalBaseFoundationModel`, and as a runtime-checkable protocol, `BaseModelProtocol` [base_models.py](/helical/models/base_models.py#L22-L55).

This means the workflow you learn for one model transfers to all others. The canonical four-step pattern, verified in the official Geneformer example, is: configure the model → instantiate it → call `process_data()` on your data → call `get_embeddings()` [run_geneformer.py](/examples/run_models/run_geneformer.py#L11-L30):

```python
from helical.models.geneformer import Geneformer, GeneformerConfig
import anndata as ad

geneformer_config = GeneformerConfig(model_name="gf-12L-38M-i4096", batch_size=10)
geneformer = Geneformer(configurer=geneformer_config)

ann_data = ad.read_h5ad("anndata_file.h5ad")   # your data, AnnData format
dataset = geneformer.process_data(ann_data)     # Step 3: prepare
embeddings = geneformer.get_embeddings(dataset) # Step 4: embed
```

This snippet mirrors the documented usage example in the Geneformer model implementation itself [model.py](/helical/models/geneformer/model.py#L42-L54).

```mermaid
flowchart LR
    A[AnnData file<br/>.h5ad / HuggingFace dataset] --> B[Configure model<br/>e.g. GeneformerConfig]
    B --> C[Instantiate model<br/>downloads &amp; caches weights]
    C --> D["process_data(ann_data)<br/>validation + tokenization"]
    D --> E["get_embeddings(dataset)<br/>inference on GPU"]
    E --> F[NumPy embeddings<br/>for downstream tasks]
```

> [!TIP]
> Learn `process_data()` and `get_embeddings()` well and you have learned the entire library — swapping Geneformer for scGPT, UCE, or HyenaDNA changes only the config class and constructor, never the workflow shape.

## Architecture at a Glance

The package is organized in three layers: shared **constants and utilities** at the bottom (logging, model weight downloading/caching, gene ID mapping, attention backend selection), a **base model layer** in the middle that defines modality-specific contracts, and the **model implementations** on top, each in its own self-contained folder [base_models.py](/helical/models/base_models.py#L28-L55). The modality base classes add data validation on top of the core contract: `HelicalRNAModel` verifies gene name columns and integer raw counts [base_models.py](/helical/models/base_models.py#L58-L101), while `HelicalDNAModel` validates that sequences contain only valid DNA characters (A, C, T, G, N) [base_models.py](/helical/models/base_models.py#L146-L187).

```mermaid
flowchart TB
    subgraph User["Your code"]
        CFG["Config classes<br/>(e.g. GeneformerConfig)"]
        DATA["AnnData<br/>(.h5ad / HuggingFace)"]
    end

    subgraph Base["Base model layer — helical/models/base_models.py"]
        HBFM["HelicalBaseFoundationModel<br/>process_data() · get_embeddings()"]
        RNA["HelicalRNAModel<br/>gene + count validation"]
        DNA["HelicalDNAModel<br/>sequence validation"]
        FT["HelicalBaseFineTuningModel<br/>classification / regression heads"]
    end

    subgraph Models["Model implementations — one folder per model"]
        R1["RNA: Geneformer · scGPT · UCE<br/>TranscriptFormer · Tahoe-x1 · Helix-mRNA<br/>Mamba2-mRNA · C2S · Nicheformer · GenePT"]
        D1["DNA: HyenaDNA · Caduceus · Evo 2"]
    end

    subgraph Infra["Shared infrastructure — helical/utils &amp; constants"]
        U["downloader · mapping · attn_backend<br/>logger · converter"]
    end

    CFG --> HBFM
    DATA --> RNA
    HBFM --> RNA
    HBFM --> DNA
    RNA --> R1
    DNA --> D1
    FT --> R1
    R1 --> U
    D1 --> U
```

Fine-tuning follows the same disciplined pattern: a dedicated `HelicalBaseFineTuningModel` (a PyTorch module) accepts either a `"classification"` or `"regression"` task string — automatically mapped to `ClassificationHead` or `RegressionHead` — or a custom head inheriting from `HelicalBaseFineTuningHead`, and provides `save_model`/`load_model` for checkpoint persistence [base_models.py](/helical/models/base_models.py#L220-L297).

> [!TIP]
> Data validation happens before inference, not after: modality base classes fail fast with explicit errors (missing gene column, non-integer counts, invalid sequence characters), so most beginner mistakes surface as readable messages at `process_data()` time rather than as cryptic tensor errors deep inside the model.

## The Model Catalog

Helical's model portfolio spans two biological modalities. The **RNA models** operate on single-cell transcriptomic data (cells × genes matrices), while the **DNA models** operate on raw nucleotide sequences [README](/README.md#L153-L165). Recent additions include Tahoe-x1 for cell and gene embeddings with attention-weight interpretability [README](/README.md#L38-L39), Cell2Sentence-Scale models based on the Gemma language model architecture for embeddings and perturbation prediction [README](/README.md#L41-L42), new larger Geneformer versions [README](/README.md#L44-L45), and TranscriptFormer from CZI [README](/README.md#L48-L49).

| Model | Modality | What it offers |
| --- | --- | --- |
| Geneformer | RNA | Transformer-based gene embeddings from single-cell RNA-seq; versions v1.0, v2.0, v3.0 with varying layers, context size, and pretraining data [model.py](/helical/models/geneformer/model.py#L19-L38) |
| scGPT, UCE, TranscriptFormer, Nicheformer, GenePT | RNA | Established single-cell foundation models, each with its own preprocessing and model card |
| Tahoe-x1 | RNA | Cell **and** gene embeddings from raw counts, plus attention weight extraction for interpretability [README](/README.md#L38-L39) |
| Cell2Sentence (C2S) | RNA / LLM | Cell sentences as input on a Gemma architecture (2B and 27B, quantized variants); embeddings and perturbation prediction [README](/README.md#L41-L42) |
| Helix-mRNA | RNA (mRNA) | Helical's own mRNA foundation model: long sequence lengths, two-step pretraining, single-nucleotide resolution [README](/README.md#L51-L58) |
| Mamba2-mRNA | RNA (mRNA) | State-space (Mamba) architecture for mRNA sequences |
| HyenaDNA, Caduceus, Evo 2 | DNA | Sequence-level foundation models for genomics, from short-context probing to long-context architectures [README](/README.md#L162-L165) |

Choosing between these models is a decision in itself — context size, embedding resolution, input format, and hardware requirements all differ. That decision deserves its own guide, covered in the [Model Catalog and Selection Guide](4-model-catalog-and-selection-guide) page.

Each model lives in a predictable folder layout, which makes the codebase easy to navigate once you know one model. The Geneformer implementation, for example, contains `model.py` (the public class), `geneformer_config.py` (its configuration), a tokenizer module, utility helpers, a `fine_tuning_model.py`, and a README model card with licensing [model.py](/helical/models/geneformer/model.py#L1-L16). Every other model directory in `helical/models/` follows the same structure.

## Repository Layout

The repository separates the installable package from the learning material and the test infrastructure. The `helical/` directory is the package itself; `examples/` contains runnable scripts and notebooks; `ci/` holds per-model integration tests; and `docs/` powers the published documentation site [README](/README.md#L168-L176).

```text
helical/
├── helical/                      # The Python package
│   ├── models/
│   │   ├── base_models.py        # ← Unified contract (start reading here)
│   │   ├── fine_tune/            # Classification/Regression heads
│   │   ├── geneformer/           # One folder per model:
│   │   ├── scgpt/                #   model.py · *_config.py
│   │   ├── uce/                  #   tokenizer · utils
│   │   ├── hyena_dna/            #   fine_tuning_model.py
│   │   └── ...                   #   README (model card)
│   ├── utils/                    # downloader · mapping · attn_backend · logger
│   └── constants/                # enums · paths
├── examples/
│   ├── notebooks/                # 13 tutorials (Quick-Start first!)
│   ├── run_models/               # Inference scripts + hydra configs
│   └── fine_tune_models/         # Fine-tuning scripts per model
├── ci/tests/                     # Per-model test suites
├── docs/                         # MkDocs documentation source
└── pyproject.toml                # Package metadata & dependencies
```

Under the hood, Helical stands on the scientific Python and PyTorch ecosystems: `torch` 2.10 and HuggingFace `transformers` for model execution, `anndata`/`scanpy` for single-cell data structures, HuggingFace `datasets` for data interchange, and `hydra`/`omegaconf` for configuration handling [pyproject.toml](/pyproject.toml#L23-L55). Model weights are fetched and cached automatically by a shared downloader utility, and gene identifier mapping is handled centrally — both are invisible in day-to-day usage but explained in depth in the Deep Dive section. Installation specifics, including GPU and Flash Attention setup, are intentionally deferred to the dedicated [Installation and GPU Setup](3-installation-and-gpu-setup) page.

## Your Learning Path

This Overview gave you the mental model: Helical is a unified gateway to Bio Foundation Models, built around a two-method contract (`process_data` → `get_embeddings`) with modality-specific validation and per-model implementation folders [base_models.py](/helical/models/base_models.py#L22-L55). The natural next steps, in order, are:

1. **[Quick Start](2-quick-start)** — run your first model end-to-end in minutes and see the four-step pattern in action.
2. **[Installation and GPU Setup](3-installation-and-gpu-setup)** — set up Python 3.12, CUDA-enabled PyTorch, and optional extras like Flash Attention and mamba-ssm before serious work.
3. **[Model Catalog and Selection Guide](4-model-catalog-and-selection-guide)** — choose the right model for your data modality and task.
4. **[Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks)** — work through the 13 Colab-ready notebooks, starting with `Quick-Start-Tutorial.ipynb`, which the maintainers explicitly recommend as the entry point [README](/README.md#L176-L176).
5. **[Architecture Overview](6-architecture-overview)** — when you are ready to look under the hood at how the base model contract, data pipeline, and configuration system fit together.

When you eventually want to extend Helical with your own model, the Deep Dive section culminates in **[Adding a New Model](21-adding-a-new-model)**, which builds directly on the base class contract introduced here.