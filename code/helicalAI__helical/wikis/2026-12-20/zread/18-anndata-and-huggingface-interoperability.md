

Helical sits at the intersection of two data ecosystems: the **scientific Python world**, where single-cell data lives in `AnnData` objects (the standard of scanpy/anndata), and the **HuggingFace world**, where models, tokenizers, and datasets are distributed through the Hub and the `datasets` library. This page documents the bridge between the two — how HuggingFace-hosted datasets are materialized into `AnnData` objects for model consumption, and how `AnnData` is transformed back into HuggingFace `Dataset` objects for tokenization, persistence, and batched inference. Everything here revolves around one public utility ([`get_anndata_from_hf_dataset`](/helical/utils/converter.py#L11-L59)) and one canonical model-side pattern (the `process_data → create_dataset → get_embeddings` pipeline), both of which are verified against the release branch.

Sources: [converter.py](/helical/utils/converter.py#L1-L60), [__init__.py](/helical/utils/__init__.py#L1)

## Why Two Formats?

The two formats serve different masters. `AnnData` is what bioinformaticians produce: it carries a sparse expression matrix (`X`), per-cell metadata (`obs`), and per-gene metadata (`var`) in a single object that scanpy pipelines understand. HuggingFace `Dataset` is what the inference and training machinery consumes: it is Arrow-backed, memory-mappable, trivially batchable, and persistable to disk via `save_to_disk`. Helical's architecture accepts `AnnData` as the universal *input* contract (every `process_data` method takes an `AnnData`), while models like Geneformer internally convert to HuggingFace `Dataset` as the *processing* representation — a direct consequence of adopting the upstream HuggingFace Geneformer implementation, which the model docstring explicitly acknowledges.

Sources: [model.py](/helical/models/geneformer/model.py#L71-L77), [model.py](/helical/models/geneformer/model.py#L148-L154)

```mermaid
flowchart LR
    subgraph HUB["HuggingFace Hub"]
        D1["helical-ai/yolksac_human<br/>(HF Dataset)"]
    end
    subgraph BRIDGE["Interop Layer"]
        C1["get_anndata_from_hf_dataset<br/>(helical/utils/converter.py)"]
        C2["TranscriptomeTokenizer<br/>.tokenize_anndata + .create_dataset"]
    end
    subgraph SCIPY["Scientific Python"]
        A1["AnnData<br/>X: csr_matrix · obs · var_names"]
    end
    subgraph MODEL["Helical Model API"]
        P["model.process_data(adata)<br/>returns HF Dataset"]
        E["model.get_embeddings(dataset)<br/>returns np.array"]
    end
    D1 -- "HF → AnnData" --> C1 --> A1
    A1 -- "AnnData → HF" --> C2 --> P --> E
    A1 -. "shortcut: read_h5ad" .-> P
```

Read the diagram as two directed conversions: the **downward bridge** (`get_anndata_from_hf_dataset`) pulls a Hub dataset into `AnnData` so any Helical RNA model can process it; the **upward bridge** (`process_data`) pushes `AnnData` through tokenization into a HuggingFace `Dataset` that `get_embeddings` iterates over. The dotted path shows the practical shortcut — the same Hub content is also downloadable as a plain `.h5ad` file, bypassing the conversion entirely.

Sources: [converter.py](/helical/utils/converter.py#L11-L59), [model.py](/helical/models/geneformer/model.py#L202-L211), [download_all.py](/ci/download_all.py#L132-L135)

## Direction 1: HuggingFace Dataset → AnnData

The public entry point is `get_anndata_from_hf_dataset`, defined in `helical/utils/converter.py` and re-exported at the package level, so users import it as `from helical.utils import get_anndata_from_hf_dataset`. The function is schema-driven: it interprets a HuggingFace `Dataset` under a fixed convention of special columns and treats *everything else* as cell metadata. This convention is what makes any Hub-hosted single-cell dataset immediately usable with Helical models.

Sources: [converter.py](/helical/utils/converter.py#L11-L30), [__init__.py](/helical/utils/__init__.py#L1-L4)

### The Expected Dataset Schema

The converter recognizes three reserved feature names — `raw_counts`, `rows`, and `size` — and excludes them from metadata extraction (`excluded_features` at line 32). All remaining columns are copied verbatim into a pandas DataFrame that becomes `adata.obs`. The reserved columns encode a **sparse columnar representation** of the expression matrix, and the gene identities travel in a fourth, less obvious place: the `id` attribute of the `raw_counts` *feature metadata*, holding all gene names as one comma-separated string.

| HF Dataset element | Role in the source dataset | Destination in AnnData |
|---|---|---|
| `raw_counts` (column) | Non-zero expression values per cell | Non-zero values of `X` |
| `rows` (column) | Column indices of the non-zero values | Column indices of `X` |
| `size` (first row only) | Total gene count, i.e., matrix width | `X.shape[1]` |
| Every other column | Cell-level metadata | `adata.obs` columns |
| `features["raw_counts"].id` | Gene names, comma-separated string | `var_names` and `var["gene_name"]` |

Sources: [converter.py](/helical/utils/converter.py#L31-L39), [converter.py](/helical/utils/converter.py#L50-L57)

### Sparse Reconstruction Mechanics

The conversion is a direct, allocation-efficient reconstruction of a sparse matrix. A `scipy.sparse.lil_matrix` is allocated with shape `(len(dataset), dataset[0]["size"])`, and then — rather than looping row by row — the entire columnar payload is assigned in bulk: `lil.data = np.array(dataset["raw_counts"], dtype="object")` and `lil.rows = np.array(dataset["rows"], dtype="object")`. Because the LIL format stores each row's values and column indices as parallel lists, wholesale replacement of these two arrays is a mathematically valid way to populate the matrix, and a subsequent `.tocsr()` yields the CSR matrix that `AnnData` prefers. Finally, gene names are validated for dimensional consistency (count mismatch raises `ValueError` after logging), upper-cased, and installed as both `var_names` and a `gene_name` column in `var`.

> [!TIP]
> The `lil.data` / `lil.rows` bulk assignment works only because LIL stores per-row parallel lists — mutating `.data` and `.rows` directly after construction is an O(nnz) shortcut that skips the row-by-row `__setitem__` path entirely. If you ever write a converter for a *different* sparse format (e.g., COO), this trick does not transfer.

Sources: [converter.py](/helical/utils/converter.py#L41-L47), [converter.py](/helical/utils/converter.py#L49-L59)

### Consuming the Reference Dataset

The canonical pairing for this converter is the `helical-ai/yolksac_human` dataset published on the HuggingFace Hub. Load it with `datasets.load_dataset`, pass the result straight into the converter, and you hold a fully-formed `AnnData` with raw counts, gene symbols, and cell annotations — ready for any model's `process_data`. The CI bootstrap script confirms the dataset's dual identity: the same content is also fetched as a `.h5ad` file (`17_04_24_YolkSacRaw_F158_WE_annots.h5ad`) for environments where `read_h5ad` is simpler than `load_dataset`.

```python
from datasets import load_dataset
from helical.utils import get_anndata_from_hf_dataset
import anndata as ad

# Path A: via the HuggingFace Hub + converter
ds = load_dataset("helical-ai/yolksac_human", split="train")
ann_data = get_anndata_from_hf_dataset(ds)

# Path B: the equivalent shortcut used by CI
ann_data = ad.read_h5ad("yolksac_human.h5ad")
```

Sources: [download_all.py](/ci/download_all.py#L132-L135), [converter.py](/helical/utils/converter.py#L11-L59)

## Direction 2: AnnData → HuggingFace Dataset

The reverse direction is owned by the model implementations, with Geneformer as the reference case. `Geneformer.process_data(adata)` is explicitly typed to return `datasets.Dataset` — the docstring states "The tokenized dataset in the form of a Huggingface Dataset object." Internally it orchestrates three steps: validity checks and Ensembl ID preparation (delegated to the mapping utilities covered in [Gene ID Mapping and Validation](19-gene-id-mapping-and-validation)), cell tokenization, and dataset assembly. Note the persistence hook at the end: passing `output_path` triggers `tokenized_dataset.save_to_disk(...)` with a `.dataset` suffix, producing an on-disk artifact loadable later via `datasets.load_from_disk`.

Sources: [model.py](/helical/models/geneformer/model.py#L148-L211), [model.py](/helical/models/geneformer/model.py#L182-L183), [model.py](/helical/models/geneformer/model.py#L206-L208)

### Inside the Tokenizer Pipeline

The `TranscriptomeTokenizer` (adapted from the upstream Geneformer repository) performs the AnnData-to-token work in memory-managed chunks. The method `tokenize_anndata` processes cells in batches of `chunk_size` (default 512): it filters vocabulary genes, applies median-normalization against per-gene scaling factors, computes rank-value encodings per cell, and honors an optional `filter_pass` column in `obs` to skip cells. Computed per-cell counts (`n_counts`) are derived from the data itself if not pre-computed, including a dedicated guard for AnnData `ArrayView` objects whose `.sum()` returns a degraded shape. The token lists plus any `custom_attr_name_dict`-designated metadata columns then flow into `create_dataset`.

Sources: [geneformer_tokenizer.py](/helical/models/geneformer/geneformer_tokenizer.py#L487-L576), [geneformer_tokenizer.py](/helical/models/geneformer/geneformer_tokenizer.py#L542-L567), [geneformer_tokenizer.py](/helical/models/geneformer/geneformer_tokenizer.py#L203-L258)

### The Produced Dataset Schema

`create_dataset` is where the HuggingFace object is born. It truncates each token sequence to `model_input_size` (reserving two slots when `<cls>`/`<eos>` special tokens are enabled, per the `special_token` configuration), then builds a plain Python dictionary of parallel lists and materializes it either via `Dataset.from_dict` or — for memory-constrained runs — via `Dataset.from_generator` with `num_proc` parallelism controlled by the tokenizer's `nproc` setting.

| HF Dataset column | Content | Origin in AnnData |
|---|---|---|
| `input_ids` | Rank-encoded gene token IDs, truncated to context length (with optional CLS/EOS) | Ranked, normalized expression values of `adata.X` |
| `length` | Post-truncation token count per cell | Derived during truncation |
| `input_ids_uncropped` (optional) | Pre-truncation token sequence | — |
| `length_uncropped` (optional) | Pre-truncation token count | — |
| Custom columns | Metadata renamed per `custom_attr_name_dict` (e.g., `cell_type`) | `adata.obs` columns |

Sources: [geneformer_tokenizer.py](/helical/models/geneformer/geneformer_tokenizer.py#L578-L642), [geneformer_tokenizer.py](/helical/models/geneformer/geneformer_tokenizer.py#L599-L627), [geneformer_tokenizer.py](/helical/models/geneformer/geneformer_tokenizer.py#L629-L641)

The resulting `Dataset` is the *lingua franca* of the downstream API: `Geneformer.get_embeddings(dataset)` iterates it in `forward_batch_size` batches and returns numpy embeddings, and the fine-tuning heads consume the same object. In other words, the HF Dataset is not merely a storage format — it is the in-memory contract between `process_data` and every consumer that follows.

Sources: [model.py](/helical/models/geneformer/model.py#L213-L267), [model.py](/helical/models/geneformer/model.py#L179-L183)

## Format Comparison: When Each Format Wins

| Dimension | AnnData | HuggingFace Dataset |
|---|---|---|
| Ecosystem | scanpy / scientific Python | HF Hub, `transformers`, `datasets` |
| Matrix storage | Sparse CSR `X` + rich `obs`/`var` metadata | Arrow columnar; per-cell lists (sparse or tokenized) |
| Identity carrier | `var_names` / `var` columns | Feature metadata (`features["raw_counts"].id`) or vocabulary mapping |
| Persistence | `.h5ad` file | `save_to_disk` → `.dataset` directory, `load_from_disk` |
| Role in Helical | Universal **input** contract for `process_data` | Internal processing/batching representation; `process_data` return value |

Sources: [converter.py](/helical/utils/converter.py#L41-L57), [model.py](/helical/models/geneformer/model.py#L154-L183), [geneformer_tokenizer.py](/helical/models/geneformer/geneformer_tokenizer.py#L403-L437)

> [!TIP]
> When authoring your own HuggingFace dataset for use with `get_anndata_from_hf_dataset`, remember that gene names are *not* a column — they live in the `Features` object of the `raw_counts` feature (`dataset.features["raw_counts"].id`), comma-separated. Forgetting this produces a dataset the converter cannot name, since it validates gene-name count against matrix width and raises otherwise.

## Putting It Together

A complete round trip — Hub dataset to embeddings — collapses into three calls once the interop layer is understood: load the dataset, convert it to `AnnData`, and hand it to a model. The example below mirrors the verified Geneformer API surface.

```python
from datasets import load_dataset
from helical.utils import get_anndata_from_hf_dataset
from helical.models.geneformer import Geneformer, GeneformerConfig

# 1. HuggingFace Dataset → AnnData (converter.py)
ann_data = get_anndata_from_hf_dataset(load_dataset("helical-ai/yolksac_human", split="train"))

# 2. AnnData → HuggingFace Dataset (model.process_data)
config = GeneformerConfig(model_name="gf-12L-38M-i4096", batch_size=10)
geneformer = Geneformer(config)
dataset = geneformer.process_data(ann_data)   # returns HF Dataset; optionally save_to_disk via output_path

# 3. HuggingFace Dataset → embeddings (model.get_embeddings)
embeddings = geneformer.get_embeddings(dataset)
```

Sources: [converter.py](/helical/utils/converter.py#L11-L59), [model.py](/helical/models/geneformer/model.py#L40-L64), [model.py](/helical/models/geneformer/model.py#L148-L211)

## Where to Go Next

The conversion utilities deliberately stay thin: they move data between formats without deciding anything about *gene identity correctness*. That responsibility lives in the mapping layer — `ensure_ensembl_ids` and the BioMart-backed symbol-to-Ensembl translation invoked inside `process_data` — which is documented in [Gene ID Mapping and Validation](19-gene-id-mapping-and-validation). For the surrounding lifecycle of how `AnnData` flows through validation, tokenization, and embedding extraction across *all* models, see [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings); for the base model contract that standardizes `process_data`/`get_embeddings` signatures, see [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy). To see the round trip executed live, the [Quick Start](2-quick-start) and [Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks) walk through `yolksac_human`-based workflows end to end.
