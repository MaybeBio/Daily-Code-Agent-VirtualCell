

Cell embedding is the task of converting raw single-cell gene expression data into fixed-length numerical vectors that capture each cell's biological identity. These vectors are the foundation for clustering, visualization, cell-type annotation, and similarity search. This page walks you through the complete embedding workflow in nanomirrors — from raw `AnnData` input to a saved `.npy` file of embeddings — using the two entry points the library provides: a **minimal Python API** and a **production-ready CLI script**.

![nanomirrors](https://github.com/windmirrorai/nanomirrors/blob/main/assets/nanomirrors.png?raw=true)

Sources: [README.md](README.md#L20-L29)

## Workflow at a Glance

Regardless of which entry point you choose, every embedding run passes through the same five conceptual stages. The Python API exposes them in the most compressed form; the CLI script adds production concerns like device selection, mixed precision, and batching.

```mermaid
flowchart TD
    A["1. Input data<br/>.h5ad / AnnData<br/>(cells × genes)"] --> B["2. Gene identifier normalization<br/>add_gene_symbol_and_ensembl<br/>(mygene API)"]
    B --> C["3. Batching<br/>CellDataset + DataLoader<br/>yields {'exprs': ...}"]
    C --> D["4. Model-specific tokenization<br/>AutoInputEncoder.encode"]
    D --> E["5. Inference<br/>AutoModel.encode_cell / encode_gene"]
    E --> F["Post-processing<br/>L2 normalization → save .npy"]
```

The key design principle is **separation of model-agnostic plumbing** (stages 1–3 and post-processing, which are identical for every model) **from model-specific tokenization and inference** (stages 4–5), which differ fundamentally between scGPT, Geneformer, and State. The `Auto` facades are the bridge: you pick a model with a single string, and the framework wires up the correct implementation for both stages.

Sources: [tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L41-L134), [example.py](example.py#L1-L20)

## The Minimal Python Path

The fastest way to understand the workflow is the official tutorial example — ten meaningful lines that produce both cell and gene embeddings:

```python
# scGPT cell embedding example
import numpy as np
from nanomirrors.auto import AutoModel, AutoInputEncoder

genes = ['DUX4L30', 'USP17L16P', 'RPL7P23', 'ZZZ3', 'ZSCAN9', 'VN1R104P']
exprs = np.array([[1.0, 0.0, 23.0, 6.0, 5.0, 4.0], [0.0, 0.0, 3.0, 7.0, 2.0, 1.0]])

model_name = "scGPT_human" # or "Geneformer-V2-104M", "Geneformer-V1-10M"

model = AutoModel.from_pretrained(model_name)
model.eval()

input_encoder = AutoInputEncoder.from_pretrained(model_name, gene_names=genes)
inputs = input_encoder.encode({"exprs": exprs})

cell_embeddings = model.encode_cell(**inputs)  # (N, D)
gene_embeddings = model.encode_gene(**inputs)  # (N, G, D)
```

Notice the three phases. **Setup** (lines 10–11): `AutoModel.from_pretrained` builds the model and downloads pretrained weights from the Hugging Face Hub; `model.eval()` disables training-mode behaviors like dropout. **Tokenization** (lines 13–14): the input encoder is created *with your gene names*, so it can align your expression columns against the model's vocabulary. **Inference** (lines 16–17): the encoded inputs are unpacked directly into the model's embedding methods. Swapping `"scGPT_human"` for `"Geneformer-V2-104M"` changes nothing else in the script — that is the "one API, many models" contract.

Sources: [example.py](example.py#L1-L20), [README.md](README.md#L57-L78)

### What Each Call Does

The example hides a lot of machinery behind four calls. This table is your API cheat sheet for the embedding workflow:

| Call | Purpose | Returns |
|---|---|---|
| `AutoModel.from_pretrained(model_name)` | Resolves and instantiates the model class, downloading pretrained weights from Hugging Face Hub | `nn.Module` (e.g., `scGPTModel`) |
| `AutoInputEncoder.from_pretrained(model_name, gene_names=...)` | Resolves the model's input encoder and loads its vocabulary/tokenizer assets | Encoder bound to your gene list |
| `input_encoder.encode({"exprs": ...})` | Converts raw expression into model-specific tensors (token IDs, processed values, padding masks) | Dict of tensors |
| `model.encode_cell(**inputs)` | Forward pass, then extracts one embedding per cell | Tensor of shape `[B, D]` |
| `model.encode_gene(**inputs)` | Forward pass, returns every token's hidden state | Tensor of shape `[B, T, D]` |

Sources: [example.py](example.py#L10-L17), [auto/modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L5-L9), [auto/input_encoding_auto.py](src/nanomirrors/auto/input_encoding_auto.py#L4-L8)

## Behind the Facades: How One String Selects a Model

As a beginner, you do not need the registry internals (that is covered in [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution)), but a one-level-deep mental model will save you debugging time. Each checkpoint name maps to a *model family*, and each family declares the exact module and class names for its config, input encoder, and model. For the embedding task, `resolve_class` resolves the plain family classes — `scGPTInputEncoder`, `GeneformerInputEncoder`, `StateInputEncoder` — without any task-specific wrapper.

```mermaid
flowchart LR
    subgraph Model side
        A["AutoModel.from_pretrained<br/>('scGPT_human')"] --> B["resolve_class<br/>checkpoint → family 'scgpt'<br/>→ class 'scGPTModel'"]
        B --> C["models/scgpt/<br/>modeling_scgpt.py"]
        C --> D["HF Hub download<br/>paradoxdan/nano-scGPT"]
    end
    subgraph Encoder side
        E["AutoInputEncoder.from_pretrained<br/>('scGPT_human', gene_names=...)"] --> F["resolve_class<br/>→ 'scGPTInputEncoder'"]
        F --> G["models/scgpt/<br/>input_encoding_scgpt.py"]
        G --> H["HF Hub download<br/>wanglab/scGPT-human vocab.json"]
    end
```

Two pretrained assets are fetched per model, and they live in different places: the **weights** come from the model's checkpoint repository (for scGPT, `paradoxdan/nano-scGPT` as safetensors), while the **vocabulary** is downloaded by the input encoder's tokenizer (for scGPT, `wanglab/scGPT-human`). The encoder uses the vocabulary to do two critical jobs: it filters your gene list down to genes the model actually knows, and it converts gene symbols into vocabulary token IDs.

> [!TIP]
> **Gene order matters positionally, not alphabetically.** The tokenizer pairs `exprs` columns with `gene_names` strictly by index — column *i* of the matrix belongs to gene *i* of the list. If your `AnnData` object reorders its columns after you pass `gene_names`, embeddings will be silently computed from misaligned data. Always pass `adata.var[gene_format].tolist()` from the same object you iterate.

Sources: [auto/registry.py](src/nanomirrors/auto/registry.py#L18-L30), [auto/registry.py](src/nanomirrors/auto/registry.py#L72-L98), [models/scgpt/modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222), [models/scgpt/input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L134-L148)

## The Production CLI Path: `tasks/embedding.py`

For real datasets (millions of cells), use the CLI script, which wraps the same facades in a robust inference loop. The embedding-relevant files in the repository are:

```
src/nanomirrors/
├── auto/                        # Unified API layer
│   ├── modeling_auto.py         #   AutoModel.from_pretrained
│   ├── input_encoding_auto.py   #   AutoInputEncoder.from_pretrained
│   └── registry.py              #   checkpoint → family → class resolution
├── data/
│   ├── dataset.py               # CellDataset: AnnData → {"exprs": ...}
│   └── utils.py                 # gene symbol ↔ Ensembl normalization
├── models/
│   ├── scgpt/                   # scGPT family (model + input encoder)
│   ├── geneformer/              # Geneformer family
│   └── state/                   # State family
└── tasks/
    └── embedding.py             # ★ end-to-end CLI embedding script
```

The three invocation patterns from the README cover local files, remote URLs, and the built-in demo dataset (a Tabula Sapiens lung sample that downloads automatically):

```bash
# Demo data, downloaded automatically
python tasks/embedding.py \
    --model scGPT_human \
    --output embeddings.npy

# A local .h5ad file
python tasks/embedding.py \
    --model Geneformer-V2-104M \
    --input <path to local .h5ad> \
    --output <path to save embeddings>

# A remote .h5ad file
python tasks/embedding.py \
    --model scGPT_human \
    --input_url <URL to a remote .h5ad> \
    --output <path to save embeddings>
```

Sources: [tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L1-L26), [README.md](README.md#L80-L101)

### CLI Parameters

| Flag | Type / Default | Purpose |
|---|---|---|
| `--input` | `str`, optional | Path to a local `.h5ad` file |
| `--input_url` | `str`, default cellxgene URL | Remote file to download; ignored when `--input` is given |
| `--output` | `str`, default `embeddings.npy` | Where the embedding matrix is saved |
| `--batch_size` | `int`, default `32` | Cells processed per forward pass |
| `--model` | `str`, default `scGPT_human` | Checkpoint identifier (see model table below) |
| `--mode` | `cell` or `gene`, default `cell` | Whether to produce per-cell or per-gene embeddings |

Sources: [tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L29-L39)

### Stage 1 — Load and Normalize the Data

The script accepts a local file, a remote URL, or falls back to its bundled cellxgene demo dataset. It then performs a step the minimal example skipped: **gene identifier normalization**. Real-world `.h5ad` files may store genes as symbols (`TP53`), Ensembl IDs (`ENSG00000141510`), or inconsistently either — but different models expect different formats. The `add_gene_symbol_and_ensembl` utility inspects `adata.var`, detects what exists, and fills in the missing representation by querying the MyGene.info service. The organism is read from `adata.uns["organism"]` (defaulting to `"human"`).

Sources: [tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L44-L60), [data/utils.py](src/nanomirrors/data/utils.py#L4-L42), [data/utils.py](src/nanomirrors/data/utils.py#L44-L89)

### Stage 2 — Batch with `CellDataset`

The normalized `AnnData` object is wrapped in `CellDataset`, a thin PyTorch `Dataset` whose `__getitem__` returns a single cell as `{"exprs": <float32 numpy array>}`, converting sparse matrices to dense on the fly. A standard `DataLoader` then assembles batches (`--batch_size`, no shuffling — embedding order must match input order). Worker count is derived from available CPU affinity so the data pipeline keeps the GPU fed.

Sources: [data/dataset.py](src/nanomirrors/data/dataset.py#L22-L36), [tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L67-L76)

### Stage 3 — Model and Encoder Setup

The script selects the best available device — CUDA, then Apple MPS, then CPU — moves the model there, and applies `torch.compile` on CUDA for faster inference. It then picks the correct gene format per model via a lookup (`gene_symbol` for scGPT/State, `gene_ensembl` for Geneformer) and builds the input encoder from those columns — this is exactly the positional-alignment pattern from the Python path. Finally, it configures automatic mixed precision: bfloat16 when supported (CPU or bf16-capable CUDA), float16 otherwise, with autocast enabled only on CUDA.

Sources: [tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L80-L109), [tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L90-L92)

### Stage 4 — Inference and Post-Processing

The inference loop is where the two workflow halves meet. For each batch: encode it with the input encoder, move every tensor to the device, then call `model.encode_cell` or `model.encode_gene` depending on `--mode`. All of this runs under `torch.no_grad()` — no gradients are computed because there is no training. After the loop, all batch embeddings are concatenated and **L2-normalized along the embedding dimension**, so every vector has unit length and cosine similarity reduces to a dot product. The result is saved as a NumPy array.

> [!TIP]
> **The CLI normalizes embeddings; the minimal example does not.** `tasks/embedding.py` divides every embedding by its L2 norm before saving, but `example.py` returns raw model outputs. If you compare vectors produced by the two paths, either apply normalization yourself or use cosine-based metrics — otherwise distances will not be comparable.

Sources: [tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L106-L129)

## What You Get: Output Contract

The two modes answer different biological questions and have different shapes. For a batch of `B` cells:

| Mode | Method | Output shape | Meaning |
|---|---|---|---|
| `cell` | `model.encode_cell(**inputs)` | `[B, D]` | One `D`-dimensional vector per cell. Implemented as the hidden state of the first (CLS) token after the transformer forward pass — a learned summary of the whole cell. |
| `gene` | `model.encode_gene(**inputs)` | `[B, T, D]` | The full hidden-state sequence — one embedding per gene *token* per cell, where `T` is the tokenized sequence length. Useful for studying per-gene representations. |

For scGPT specifically, the transformer's forward pass sums a learned gene-token embedding with a continuous-value embedding of the binned expression level, runs it through the transformer blocks while respecting the padding mask, and `encode_cell` slices out position 0 — the CLS token — as the cell-level summary.

Sources: [models/scgpt/modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L166-L200), [models/scgpt/modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L202-L209)

## Choosing a Model

The checkpoint identifier is the single string that drives the whole workflow, so choose it deliberately. Geneformer variants are Ensembl-ID-based; scGPT and State are gene-symbol-based:

| Model | Identifier | Gene format expected | Embedding | Perturbation Response Prediction |
|---|---|---|:---:|:---:|
| **scGPT** | `"scGPT_human"` | `gene_symbol` | ✅ | ✅ |
| **Geneformer V2** | `"Geneformer-V2-104M"` | `gene_ensembl` | ✅ | ✅ |
| **Geneformer V1** | `"Geneformer-V1-10M"` | `gene_ensembl` | ✅ | ✅ |
| **State** | `"State"` | `gene_symbol` | — | ✅ |

State is registered in the checkpoint registry, but per the project's model matrix it does not yet support embedding inference — it is currently targeted at the perturbation response prediction task. If you request a model/component combination the registry does not support, `resolve_class` raises a `ValueError` listing the supported checkpoints, so misconfiguration fails fast and loudly.

Sources: [README.md](README.md#L101-L101), [README.md](README.md#L198-L212), [auto/registry.py](src/nanomirrors/auto/registry.py#L24-L30), [tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L21-L26)

## Where to Go Next

You have now run the complete loop from raw expression matrix to normalized embedding file. Recommended progression from here:

- **Apply it end-to-end yourself**: revisit [Quick Start](2-quick-start) and reproduce both the Python and CLI paths with your own data.
- **Bring your own `.h5ad` safely**: read [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions) and [Gene Identifier Normalization](16-gene-identifier-normalization) to understand exactly what columns and metadata the pipeline expects.
- **Go one level deeper on the API**: [Architecture Overview](6-architecture-overview), [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution), and [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer) explain the resolution machinery introduced informally above.
- **Take the next task step**: the natural sequel is [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow), which reuses the same facades with task-specific model heads — followed by the full [CLI Commands Reference](5-cli-commands-reference) for every command-line surface.
