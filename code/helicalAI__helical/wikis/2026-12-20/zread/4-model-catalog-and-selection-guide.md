
![Helical Framework](https://github.com/helicalAI/helical/blob/release/docs/assets/logo_and_text_v2.png?raw=true)

# Model Catalog and Selection Guide

Helical is an open framework that gives you access to state-of-the-art Bio Foundation Models across genomics, transcriptomics, and single-cell data modalities through a simple Python interface. This page is your map to every model shipped with the package: what each model does, which biological data it consumes, how it is configured, and — most importantly — how to pick the right one for your task. All models follow the same configuration → process → embed lifecycle, so once you learn the pattern with one model, you know it for the entire catalog.

Sources: [README.md](/README.md#L21-L34), [mkdocs.yml](/mkdocs.yml#L7-L63)

## The Catalog at a Glance

Helical organizes its models by **input data modality** — the type of biological data you feed in. Every foundation model inherits from `HelicalBaseFoundationModel`, an abstract class that mandates two core methods: `process_data()` to transform your raw data into a model-ready dataset, and `get_embeddings()` to run the model and produce numerical vectors. Two specialized intermediate classes add modality-specific validation: `HelicalRNAModel` checks that your AnnData contains integer raw counts, and `HelicalDNAModel` verifies that DNA sequences only contain the characters A, C, T, G, N.

Sources: [base_models.py](/helical/models/base_models.py#L28-L56), [base_models.py](/helical/models/base_models.py#L58-L143), [base_models.py](/helical/models/base_models.py#L146-L187)

```mermaid
graph TD
    BFM["HelicalBaseFoundationModel<br/>process_data() + get_embeddings()"]
    BFM --> RNA["HelicalRNAModel<br/>validates raw counts in AnnData"]
    BFM --> DNA["HelicalDNAModel<br/>validates ACTGN sequences"]

    subgraph SC["Single-Cell RNA Models"]
        TAHOE["Tahoe-x1"]
        C2S["Cell2Sen-Scale"]
        GF["Geneformer"]
        SCGPT["scGPT"]
        UCE["UCE"]
        TF["TranscriptFormer"]
    end

    subgraph RNA["mRNA Sequence Models"]
        HX["Helix-mRNA"]
        M2["Mamba2-mRNA"]
    end

    subgraph DNA["DNA Sequence Models"]
        HY["HyenaDNA"]
        CAD["Caduceus"]
    end

    subgraph BOTH["DNA + RNA Sequence Models"]
        EVO["Evo 2"]
    end

    RNA --- TAHOE & C2S & GF & SCGPT & UCE & TF
    RNA --- HX & M2
    DNA --- HY & CAD
    DNA --- EVO
```

Sources: [base_models.py](/helical/models/base_models.py#L28-L56), [mkdocs.yml](/mkdocs.yml#L7-L61), [tahoe/model.py](/helical/models/tahoe/model.py#L13)

The official documentation groups the catalog into four sections: **Single-Cell Models** (Tahoe-X1, Cell2Sen-Scale, Geneformer, scGPT, UCE, TranscriptFormer), **RNA Sequence Models** (Helix-mRNA, Mamba2-mRNA), **DNA Sequence Models** (HyenaDNA, Caduceus), and **DNA and RNA Sequence models** (Evo 2). Most models also expose a dedicated fine-tuning variant for supervised downstream tasks.

Sources: [mkdocs.yml](/mkdocs.yml#L7-L61)

## Single-Cell RNA Foundation Models

These models take single-cell RNA-seq data as an **AnnData** object (a standard matrix format where rows are cells and columns are genes) and produce **embeddings** — fixed-length numerical vectors that summarize each cell (or each gene) so you can cluster, classify, or visualize your data. This is the largest family in the catalog:

| Model | Config Class | Available Variants | Fine-Tuning | Distinctive Capability |
|---|---|---|---|---|
| **Tahoe-x1** | `TahoeConfig` | `70m`, `1b`, `3b` sizes | No | Cell **and** gene embeddings, attention-weight extraction |
| **Cell2Sen-Scale** | `Cell2SenConfig` | `2B`, `27B` (with 4-bit quantization) | No | LLM-based cell-type prediction and perturbation response |
| **Geneformer** | `GeneformerConfig` | 14 checkpoints (10M → 316M params, incl. cancer & CellxGene variants) | Yes | Widest variant selection, `cls`/`cell`/`gene` embedding modes |
| **scGPT** | `scGPTConfig` | Single pretrained checkpoint | Yes | Classic transformer baseline with binning-seeded preprocessing |
| **UCE** | `UCEConfig` | `4layer_model`, `33l_8ep_1024t_1280` | Yes | 8 supported species (human, mouse, frog, zebrafish, and more) |
| **TranscriptFormer** | `TranscriptFormerConfig` | `tf_sapiens`, `tf_metazoa`, `tf_exemplar` | No | Cross-species inference and log-likelihood outputs |

Sources: [mkdocs.yml](/mkdocs.yml#L7-L34), [tahoe_config.py](/helical/models/tahoe/tahoe_config.py#L10-L29), [c2s/config.py](/helical/models/c2s/config.py#L36-L48), [geneformer_config.py](/helical/models/geneformer/geneformer_config.py#L14-L40), [scgpt_config.py](/helical/models/scgpt/scgpt_config.py#L4-L70), [uce_config.py](/helical/models/uce/uce_config.py#L7-L36), [transcriptformer_config.py](/helical/models/transcriptformer/transcriptformer_config.py#L7-L26)

A few practical notes for each family member: Tahoe-x1 uses Ensembl IDs to identify genes and currently supports only human data, but it is the only single-cell model that returns both cell and gene embeddings in one call, plus attention matrices for interpretability. Geneformer's naming scheme encodes its architecture (`gf-<layers>L-<params>M-i<context>`), so `gf-12L-38M-i4096` means 12 layers, 38 million parameters, and a 4096-token context window — the default and lightest option for beginners. UCE supports the broadest species coverage via precomputed protein (ESM2) gene embeddings, and Cell2Sen-Scale prompts a Gemma language model with your cell's most-expressed genes ("cell sentences"), which makes it the go-to choice for perturbation prediction.

Sources: [tahoe/model.py](/helical/models/tahoe/model.py#L57-L69), [geneformer_config.py](/helical/models/geneformer/geneformer_config.py#L14-L40), [uce_config.py](/helical/models/uce/uce_config.py#L7-L17), [c2s/config.py](/helical/models/c2s/config.py#L2-L12)

## DNA and mRNA Sequence Models

The second and third families operate on raw nucleotide **strings** instead of count matrices. DNA models consume A/C/T/G/N sequences, while mRNA models specialize in transcript sequences (A/C/U/G). Sequence models are the right choice when your unit of analysis is a stretch of nucleotides — a promoter, a transcript, a regulatory region — rather than a cell-by-gene matrix:

| Model | Family | Config Class | Variants | Max Context | Fine-Tuning |
|---|---|---|---|---|---|
| **HyenaDNA** | DNA | `HyenaDNAConfig` | `tiny-1k-seqlen`, `tiny-1k-seqlen-d256` | ~1k bp | Yes |
| **Caduceus** | DNA | `CaduceusConfig` | 6 variants (`ph`/`ps`, 4L/16L, 1k/131k seq, d118/d256) | 131,072 bp | Yes |
| **Evo 2** | DNA + RNA | `Evo2Config` | `evo2-7b`, `evo2-7b-base`, `evo2-1b-base` | 1,048,576 bp | No |
| **Helix-mRNA** | mRNA | `HelixmRNAConfig` | `helical-ai/Helix-mRNA` | 12,288 nt | Yes |
| **Mamba2-mRNA** | mRNA | `Mamba2mRNAConfig` | `helical-ai/mamba2-mRNA` | 8,192 nt | Yes |

Sources: [hyena_dna_config.py](/helical/models/hyena_dna/hyena_dna_config.py#L9-L15), [caduceus_config.py](/helical/models/caduceus/caduceus_config.py#L8-L18), [evo_2_config.py](/helical/models/evo_2/evo_2_config.py#L9-L12), [helix_mrna_config.py](/helical/models/helix_mrna/helix_mrna_config.py#L5-L28), [mamba2_mrna_config.py](/helical/models/mamba2_mrna/mamba2_mrna_config.py#L8-L22)

Context length is the key differentiator here. HyenaDNA suits short sequences and quick experiments; Caduceus scales to 131k bases for gene-level regions; Evo 2 dominates the long end with a 1M-base context and handles both DNA and RNA, but its 7-billion parameters demand serious GPU memory (its `batch_size` defaults to just 1). The two mRNA models from Helical use efficient state-space architectures — Caduceus, Helix-mRNA, and Mamba2-mRNA rely on the `mamba_ssm` package, which requires CUDA, so they only run on NVIDIA GPUs.

Sources: [caduceus_config.py](/helical/models/caduceus/caduceus_config.py#L20-L47), [evo_2_config.py](/helical/models/evo_2/evo_2_config.py#L13-L80), [mamba2_mrna_config.py](/helical/models/mamba2_mrna/mamba2_mrna_config.py#L8-L16)

## Experimental Models in the Codebase

Two additional models ship in the `helical.models` package without a dedicated entry in the rendered docs navigation: **GenePT** (`GenePTConfig`), which builds gene embeddings with an LLM backend (`gpt3.5`), and **Nicheformer** (`helical/models/nicheformer/`), which comes with a runnable example at `examples/run_nicheformer.py`. Treat these as preview features — useful to explore, but expect less documentation coverage than the first-tier models.

Sources: [genept_config.py](/helical/models/genept/genept_config.py#L9-L13), [pyproject.toml structure](/helical/models/nicheformer/nicheformer_config.py)

## The Unified Model Interface

Every foundation model in Helical — regardless of modality — follows the same three-step lifecycle: **configure** → **process** → **embed**. You instantiate a config object with your choices, pass it to the model class constructor (which downloads and loads the pretrained weights), feed your data through `process_data()`, and collect embeddings from `get_embeddings()`:

```mermaid
flowchart LR
    A["AnnData / sequence data"] --> B["process_data()"]
    B --> C["Dataset or DataLoader"]
    C --> D["get_embeddings()"]
    D --> E["numpy ndarray of embeddings"]
    style A fill:#e8f4fd
    style E fill:#e8fce8
```

Sources: [base_models.py](/helical/models/base_models.py#L22-L25), [base_models.py](/helical/models/base_models.py#L50-L56)

Here is the complete pattern, taken directly from the Tahoe-x1 example — and it looks nearly identical for every other model in the catalog:

```python
from helical.models.tahoe import Tahoe, TahoeConfig
import anndata as ad

# 1. Configure — pick model size and runtime options
tahoe_config = TahoeConfig(model_size="70m", batch_size=8)
tahoe = Tahoe(configurer=tahoe_config)

# 2. Process — AnnData in, model-ready batches out
ann_data = ad.read_h5ad("anndata_file.h5ad")
dataloader = tahoe.process_data(ann_data)

# 3. Embed — one vector per cell
embeddings = tahoe.get_embeddings(dataloader)
print("Tahoe embeddings shape:", embeddings.shape)
```

Sources: [tahoe/model.py](/helical/models/tahoe/model.py#L14-L45)

> [!TIP]
> Several models let you request **gene-level** embeddings instead of cell-level ones — via `emb_mode="gene"` in Geneformer, scGPT, Tahoe, and TranscriptFormer, or `return_gene_embeddings=True` for Tahoe. This choice affects output shape and memory usage, so decide it in the config *before* calling `process_data()`, not after.

For fine-tuning models, the same pattern extends with a fine-tuning head: `HelicalBaseFineTuningModel` accepts either the string `"classification"` or `"regression"` plus an `output_size`, or a custom head inheriting from `HelicalBaseFineTuningHead`. Seven of the catalog's models (Geneformer, scGPT, UCE, HyenaDNA, Caduceus, Helix-mRNA, Mamba2-mRNA) ship with fine-tuning classes and ready-made scripts under `examples/fine_tune_models/`.

Sources: [base_models.py](/helical/models/base_models.py#L220-L256), [mkdocs.yml](/mkdocs.yml#L16-L56), [models/__init__.py](/helical/models/__init__.py#L14)

## Choosing the Right Model

Start your selection with the modality of your data, then narrow by task requirements. The flowchart below encodes the most common beginner decisions:

```mermaid
flowchart TD
    A["What data do you have?"] --> B["Single-cell RNA-seq<br/>(AnnData count matrix)"]
    A --> C["DNA sequences<br/>(nucleotide strings)"]
    A --> D["mRNA sequences"]
    A --> E["Genomic-scale DNA + RNA"]
    B --> B1{"Perturbation prediction<br/>or LLM reasoning?"}
    B1 -- "Yes" --> CS["Cell2Sen-Scale"]
    B1 -- "No" --> B2{"Cross-species<br/>analysis?"}
    B2 -- "Yes" --> TFM["TranscriptFormer or UCE"]
    B2 -- "Human only" --> B3{"Need gene embeddings<br/>+ attention?"}
    B3 -- "Yes" --> TX["Tahoe-x1"]
    B3 -- "No" --> GF["Geneformer or scGPT"]
    C --> C1{"Sequences > 1k bp?"}
    C1 -- "Yes" --> CAD["Caduceus"]
    C1 -- "No" --> HY["HyenaDNA"]
    D --> HX["Helix-mRNA"]
    E --> EV["Evo 2"]
```

Sources: [mkdocs.yml](/mkdocs.yml#L7-L61), [tahoe/model.py](/helical/models/tahoe/model.py#L57-L69), [c2s/config.py](/helical/models/c2s/config.py#L14-L24)

If you are still deciding between two single-cell candidates, this criteria table summarizes the trade-offs:

| Criterion | Best Default | Why |
|---|---|---|
| First experiment / fastest setup | Geneformer (`gf-12L-38M-i4096`) | Small default checkpoint, richest embedding options |
| Cross-species | UCE (8 species) or TranscriptFormer | Species-specific gene embeddings / metazoa vocabulary |
| Gene-level interpretability | Tahoe-x1 | Native gene embeddings + attention extraction |
| Perturbation prediction | Cell2Sen-Scale | Prompt-based LLM generation with quantization option |
| Largest model budget | Tahoe-x1 `3b` or Cell2Sen `27B` | Scalable sizes with same interface |
| Fine-tuning support | Geneformer, scGPT, UCE | Mature fine-tuning classes and example scripts |

Sources: [geneformer_config.py](/helical/models/geneformer/geneformer_config.py#L14-L40), [tahoe_config.py](/helical/models/tahoe/tahoe_config.py#L10-L29), [c2s/config.py](/helical/models/c2s/config.py#L36-L48), [mkdocs.yml](/mkdocs.yml#L16-L56)

> [!TIP]
> Watch the **attention-extraction trade-off**: models like Geneformer and Tahoe-x1 require `output_attentions=True` (or `attn_impl="torch"`) at *construction* time, which forces eager attention and disables the faster flash-attention path. Extracting attention matrices is an interpretability feature — leave it off unless you need it.

## Configuration Essentials

Each model ships with its own config class, but they share a common core of parameters that behave identically across the catalog. Learn these five and you can configure any model:

| Parameter | Where Available | Default | What It Controls |
|---|---|---|---|
| `batch_size` | Every config | 1–24 (per model) | Number of samples per inference batch — raise for throughput, lower to avoid GPU out-of-memory |
| `device` | Every config | `"cpu"` | Where the model runs; `"cuda"`, `"cuda:0"`, etc. for GPUs |
| `model_name` / `model_size` | Most configs | Smallest variant | Which pretrained checkpoint to download from Hugging Face |
| `emb_mode` | Geneformer, scGPT, Tahoe, UCE, TranscriptFormer, GenePT | `"cell"` | Whether `get_embeddings()` returns cell-level or gene-level vectors |
| `nproc` | Geneformer, Helix-mRNA, Caduceus, Mamba2-mRNA | 1 | CPU worker processes for data preprocessing |

Sources: [geneformer_config.py](/helical/models/geneformer/geneformer_config.py#L24-L39), [scgpt_config.py](/helical/models/scgpt/scgpt_config.py#L21-L43), [tahoe_config.py](/helical/models/tahoe/tahoe_config.py#L16-L29), [uce_config.py](/helical/models/uce/uce_config.py#L30-L60), [transcriptformer_config.py](/helical/models/transcriptformer/transcriptformer_config.py#L7-L26)

Model-specific parameters cover the rest: Caduceus adds `pooling_strategy` (`mean`/`max`/`last`/`first`) to collapse sequence positions into one embedding, Cell2Sen exposes `organism`, `max_genes`, and `perturbation_column` for its prompt pipeline, TranscriptFormer accepts `gene_col_name` (default `"ensembl_id"`) and `clip_counts` for preprocessing control, and UCE takes a `species` argument selecting the matching gene-protein-embedding file.

Sources: [caduceus_config.py](/helical/models/caduceus/caduceus_config.py#L16-L18), [c2s/config.py](/helical/models/c2s/config.py#L14-L48), [transcriptformer_config.py](/helical/models/transcriptformer/transcriptformer_config.py#L21-L26), [uce_config.py](/helical/models/uce/uce_config.py#L32-L36)

## Installation Prerequisites per Model

Most models work with a plain `pip install helical`, but a few need optional extras due to their custom kernels or size. Check this table before your first run:

| Model | Extra Requirement | Notes |
|---|---|---|
| Caduceus, Helix-mRNA, Mamba2-mRNA | `pip install helical[mamba-ssm]` | `mamba_ssm`/`causal_conv1d` require a CUDA GPU |
| Tahoe-x1 | `pip install helical[tahoe]` | Additional dependency set for the Tahoe transformer |
| Evo 2 | Special instructions | Follow the Evo-2 model card in `helical/models/evo_2/` |
| Flash-attention models (Geneformer, Tahoe, etc.) | `pip install flash-attn --no-build-isolation` | PyTorch CUDA version must match system CUDA |

Sources: [README.md](/README.md#L55-L150)

If you prefer not to compile CUDA kernels from source, the repository pins prebuilt accelerator wheels (mamba-ssm, causal-conv1d, flash-attn) in `requirements_cuda.txt` for Linux x86_64 setups. Detailed GPU setup steps live in the dedicated installation page.

Sources: [README.md](/README.md#L100-L150)

## Where to Go Next

You now know every model in the catalog and how to choose between them. The recommended reading progression from here:

1. **See the pattern in action** — follow a runnable end-to-end walkthrough in [Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks).
2. **Understand the interface you just met** — the config → process → embed contract is formalized in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy) and [Model Configuration System](9-model-configuration-system).
3. **Go deep on your chosen family** — single-cell foundations in [Single-Cell RNA Foundation Models](14-single-cell-rna-foundation-models), sequence models in [DNA Sequence Models](15-dna-sequence-models) and [State-Space and mRNA Models](16-state-space-and-mrna-models), and LLM-backed models like Cell2Sen in [LLM-Backed Cell Models](17-llm-backed-cell-models).
4. **When you're ready to train** — the head-based fine-tuning pattern is covered in [Fine-Tuning Heads](11-fine-tuning-heads) and [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading).
