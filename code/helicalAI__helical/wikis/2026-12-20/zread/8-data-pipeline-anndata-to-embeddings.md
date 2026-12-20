

Every model in Helical — regardless of whether it consumes single-cell RNA counts, DNA sequences, or mRNA transcripts — exposes the same two-step data pipeline: transform your input into a model-ready Hugging Face `Dataset`, then run inference to produce embeddings as NumPy arrays. This page dissects that pipeline stage by stage, showing where AnnData enters, what transformations occur, and how the final `ndarray` of embeddings emerges. It is the connective tissue between the [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy) and the concrete model families documented later.

Sources: [base_models.py](helical/models/base_models.py#L22-L25)

## The Two-Step Contract: `process_data` and `get_embeddings`

The entire pipeline is anchored by a runtime-checkable protocol that every Helical model satisfies:

```python
@runtime_checkable
class BaseModelProtocol(Protocol):
    def process_data(self, x: AnnData) -> Dataset: ...
    def get_embeddings(self, dataset: Dataset) -> ndarray: ...
```

The abstract `HelicalBaseFoundationModel` enforces these as mandatory abstract methods, so no model can enter the library without implementing both halves. The deliberate split into two calls — rather than one `embed(adata)` method — is the central design decision of this pipeline: the expensive, model-specific transformation (tokenization, normalization, truncation) happens exactly once in `process_data`, and the resulting `Dataset` can then be fed repeatedly into `get_embeddings`, fine-tuning loops, or downstream classifiers without reprocessing.

Sources: [base_models.py](helical/models/base_models.py#L22-L55), [geneformer/model.py](helical/models/geneformer/model.py#L42-L64)

## End-to-End Flow

The diagram below traces the canonical journey from an AnnData object on disk to a NumPy embedding matrix. Intermediate classes contribute specific stages: shared validators guard the input, mapping utilities harmonize gene identifiers, a model-specific tokenizer performs the core transformation, and a batched inference loop produces the output.

```mermaid
flowchart LR
    A[AnnData .h5ad] --> B["Validation<br/>ensure_rna_data_validity"]
    B --> C["Gene ID Harmonization<br/>ensure_ensembl_ids"]
    C --> D["Tokenization<br/>normalize → rank → crop"]
    D --> E["HF Dataset<br/>input_ids + metadata"]
    E --> F["get_embeddings<br/>batched forward pass"]
    F --> G["ndarray<br/>cell embeddings"]
```

This is not pseudo-code — it is the exact call sequence in `Geneformer.process_data`, and structurally identical across RNA models.
Sources: [geneformer/model.py](helical/models/geneformer/model.py#L148-L211), [base_models.py](helical/models/base_models.py#L28-L55)

## Stage 1: Input Validation Before Anything Moves

Before any transformation, the shared `HelicalRNAModel` base class runs `ensure_rna_data_validity`, which enforces two preconditions. First, the specified gene name column (defaulting to `"index"`) must exist in `adata.var` — a missing column raises a `KeyError` immediately rather than failing deep inside tokenization. Second, when `use_raw_counts=True`, it sums `adata.X` per cell into `adata.obs["total_counts"]` and verifies every total is an integer, catching normalized or log-transformed matrices that would silently corrupt rank-encoding models.

Sequence models apply the analogous `get_valid_dna_sequence` check from `HelicalDNAModel`, rejecting any sequence containing characters outside the `ACTGN` alphabet. This "fail-fast at the boundary" pattern means a data problem surfaces with a clear message in `process_data`, never as a cryptic tensor shape error in `get_embeddings`.

Sources: [base_models.py](helical/models/base_models.py#L58-L101), [base_models.py](helical/models/base_models.py#L146-L187)

## Stage 2: Gene ID Harmonization

RNA foundation models like Geneformer key their vocabulary on **Ensembl IDs**, so the pipeline must guarantee every gene in your AnnData carries a valid, in-vocabulary identifier. Geneformer's `process_data` orchestrates this in two steps: if the input column is not already `ensembl_id`, `ensure_ensembl_ids` maps symbols (or bare index values) to Ensembl IDs — passing through identifiers that are already Ensembl-keyed rather than round-tripping them, which would drop genes with no symbol; then `require_vocabulary_overlap` checks membership against the model's token dictionary so that, for example, well-formed mouse IDs fail loudly instead of silently tokenizing to nothing.

At tokenization time, `sum_ensembl_ids` performs the final cleanup: duplicate Ensembl IDs (a consequence of genome duplication events) have their count vectors collapsed by summation, and genes absent from the vocabulary are filtered out entirely before normalization begins.

Sources: [geneformer/model.py](helical/models/geneformer/model.py#L184-L200), [geneformer_tokenizer.py](helical/models/geneformer/geneformer_tokenizer.py#L85-L120), [mapping.py](helical/utils/mapping.py#L106-L133)

> [!TIP]
> The Ensembl mapping layer queries BioMart with `lru_cache` and exponential-backoff retries (5 attempts, doubling delays), because Ensembl's outage page returns HTTP 200 with an HTML body — the code validates the TSV header and `[success]` completion stamp rather than trusting the status code. If your AnnData already contains an `ensembl_id` column, pass `gene_names="ensembl_id"` to skip the network entirely.

Sources: [mapping.py](helical/utils/mapping.py#L17-L73)

## Stage 3: Tokenization — The Rank-Value Encoding

This is the heart of the RNA pipeline and the step with the least intuition transfer from NLP. Inside `tokenize_anndata`, each cell's gene expression vector undergoes a four-part transformation:

1. **Vocabulary filtering** — only genes present in the model's token dictionary are kept, via the `genelist_dict` lookup.
2. **Normalization** — raw counts are scaled by a compound factor: `(X / total_counts) × target_sum / gene_median`, where `target_sum` is 10,000 and `gene_median` comes from a pretrained normalization file (the non-zero median expression of each gene across the 30M-cell Genecorpus). This makes expression values comparable across cells and genes.
3. **Ranking** — the median-scaled values are sorted descending per cell, and each expressed gene is replaced by its **rank token** (its position in the cell's expression ordering), not its numeric value. Undetected genes are masked out by the nonzero filter.
4. **Context assembly** — for models with special tokens, the rank sequence is cropped to `model_input_size - 2` and wrapped as `[<cls>] + ranks + [<eos>]` before packaging.

The result of one cell is therefore not a bag of counts but an ordered list of token IDs encoding *which* genes are expressed and in *what relative order of abundance*.
Sources: [geneformer_tokenizer.py](helical/models/geneformer/geneformer_tokenizer.py#L487-L576), [geneformer_tokenizer.py](helical/models/geneformer/geneformer_tokenizer.py#L540-L576), [geneformer_tokenizer.py](helical/models/geneformer/geneformer_tokenizer.py#L611-L618)

## Stage 4: Dataset Packaging

The tokenized cells are assembled into a Hugging Face `Dataset` — the universal interchange format of this pipeline — containing `input_ids` and `length` columns, plus any cell metadata you requested through `custom_attr_name_dict` (e.g., carrying `cell_type` labels through for later fine-tuning supervision). Geneformer optionally persists this artifact to disk as a `.dataset` directory when you supply `output_path`, which is the recommended workflow for large corpora: tokenize once, then load the Dataset directly for repeated inference runs.

Sources: [geneformer_tokenizer.py](helical/models/geneformer/geneformer_tokenizer.py#L578-L642), [geneformer/model.py](helical/models/geneformer/model.py#L202-L211)

## The Sequence-Model Variant: Same Contract, Different Input

DNA models implement the identical two-step contract, but the entry point diverges: `HyenaDNA.process_data` accepts a `list[str]` of sequences (or a DataFrame with a `Sequence` column) instead of AnnData, reflecting that sequence models have no gene vocabulary to harmonize. The transformation is delegated to a Hugging Face tokenizer with `padding="max_length"` and truncation, where `max_length` is computed as the longest sequence plus 2 to reserve room for special tokens — a detail that prevents silent off-by-one truncation at sequence boundaries.

| Aspect | RNA models (Geneformer, scGPT) | DNA models (HyenaDNA, Caduceus) |
|---|---|---|
| `process_data` input | `AnnData` | `list[str]` or `DataFrame` |
| Core transformation | Median-scale → rank-value encoding | Character-level HF tokenization |
| Identifier harmonization | Symbol → Ensembl mapping + vocab check | Alphabet validation only (`ACTGN`) |
| Padding strategy | Crop to `model_input_size` (with CLS/EOS reservation) | Pad to longest sequence + 2 |
| Metadata carried through | `custom_attr_name_dict` from `adata.obs` | None |

Sources: [hyena_dna/model.py](helical/models/hyena_dna/model.py#L81-L123), [base_models.py](helical/models/base_models.py#L146-L187)

## Stage 5: `get_embeddings` — Dataset to ndarray

The second contract method consumes the `Dataset` and returns NumPy arrays. All implementations share the same skeleton: wrap the Dataset in a `DataLoader` with the configured `batch_size`, iterate under inference guards (`torch.inference_mode` / `model.eval()`), move batches to the configured device, run the forward pass, and stack the per-batch outputs with `np.vstack`. The model is loaded in eval mode at construction and never mutates during this loop, so the pipeline is deterministic per batch.

What distinguishes implementations is the **embedding reduction strategy**, selected by the `emb_mode` config option:

| `emb_mode` | What is returned | Mechanism |
|---|---|---|
| `"cls"` | One vector per cell from the `<cls>` token position | Slice embedding at index 0 |
| `"cell"` (default) | Mean of all non-CLS token embeddings | Mean across dim 1, excluding position 0 |
| `"gene"` | Per-gene embeddings as `pd.Series` (gene name → vector) | Pair each position's embedding with its token's Ensembl ID |

Geneformer adds a layer-selection dimension via `emb_layer` (default `-1`, the final hidden state), validated against the model's actual layer count at construction, with a warning if you select a non-final layer. scGPT additionally seeds NumPy and torch from `binning_seed` before every `get_embeddings` call, because its binning-based preprocessing involves stochastic sampling — an important reproducibility guarantee when embeddings feed downstream classifiers.

Sources: [geneformer/model.py](helical/models/geneformer/model.py#L213-L267), [hyena_dna/model.py](helical/models/hyena_dna/model.py#L125-L154), [scgpt/model.py](helical/models/scgpt/model.py#L281-L318), [scgpt/model.py](helical/models/scgpt/model.py#L127-L150), [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L27-L34)

## How the Pieces Interact

The class diagram below shows the runtime collaboration for an RNA model. Note that your code touches only three objects; everything else is orchestrated internally.

```mermaid
classDiagram
    class BaseModelProtocol {
        <<protocol>>
        +process_data(AnnData) Dataset
        +get_embeddings(Dataset) ndarray
    }
    class HelicalBaseFoundationModel {
        <<abstract>>
        +process_data()*
        +get_embeddings()*
    }
    class HelicalRNAModel {
        +ensure_rna_data_validity(adata, gene_names, use_raw_counts)
    }
    class Geneformer {
        +process_data(adata, gene_names, output_path, use_raw_counts) Dataset
        +get_embeddings(dataset) ndarray
    }
    class TranscriptomeTokenizer {
        +tokenize_anndata(adata) tuple
        +create_dataset(cells, metadata) Dataset
    }
    class ensure_ensembl_ids() {
        <<mapping utility>>
    }
    BaseModelProtocol <|.. HelicalBaseFoundationModel
    HelicalBaseFoundationModel <|-- HelicalRNAModel
    HelicalRNAModel <|-- Geneformer
    Geneformer *-- TranscriptomeTokenizer : owns
    Geneformer ..> ensure_ensembl_ids : calls in process_data
    TranscriptomeTokenizer ..> Dataset : produces
```

Sources: [base_models.py](helical/models/base_models.py#L22-L58), [geneformer/model.py](helical/models/geneformer/model.py#L19-L148)

## Where the Pipeline Connects

The pipeline you just traced is deliberately decoupled from its surroundings, and the seams are worth knowing. Configuration parameters (`batch_size`, `emb_mode`, `input_size`) flow in through model config classes at construction — detailed in [Model Configuration System](9-model-configuration-system); the vocabulary and normalization files consumed by the tokenizer are fetched by the downloader during model init — covered in [Weight Downloading and Caching](10-weight-downloading-and-caching); the gene ID harmonization stage is examined in depth in [Gene ID Mapping and Validation](19-gene-id-mapping-and-validation); and round-tripping between this pipeline's `Dataset` format and native AnnData is the subject of [AnnData and HuggingFace Interoperability](18-anndata-and-huggingface-interoperability).

To see the pipeline end-to-end in runnable form, the `Geneformer` docstring example is the shortest path: instantiate a config, construct the model, call `process_data` on an AnnData file, and print `embeddings.shape`.
Sources: [geneformer/model.py](helical/models/geneformer/model.py#L40-L64)

**Suggested next reading**: continue the *Unified Model Interface* track with [Model Configuration System](9-model-configuration-system) to understand how pipeline parameters are resolved, then [Weight Downloading and Caching](10-weight-downloading-and-caching) for what happens before `process_data` can run.