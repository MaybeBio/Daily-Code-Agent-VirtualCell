

This page documents the six foundation models in the Helical framework that operate directly on single-cell RNA-seq count matrices: **Geneformer**, **scGPT**, **UCE**, **Nicheformer**, **Transcriptformer**, and **Tahoe-x1**. Every model in this family shares the same architectural contract — it accepts an `AnnData` object, tokenizes or otherwise prepares the cell × gene expression matrix, and emits cell (and optionally gene) embeddings — while differing fundamentally in tokenization scheme, pre-training objective, species coverage, and supported embedding granularity. This page explains how each implementation realizes that contract and where the differences matter for your data.

This family is one of four model implementation groups in the catalog. The DNA sequence models ([DNA Sequence Models](15-dna-sequence-models)), the state-space/mRNA models ([State-Space and mRNA Models](16-state-space-and-mrna-models)), and the LLM-backed cell models ([LLM-Backed Cell Models](17-llm-backed-cell-models)) follow their own contracts and are documented separately.

Sources: [model.py](helical/models/geneformer/model.py#L26-L75), [model.py](helical/models/scgpt/model.py#L24-L63), [model.py](helical/models/uce/model.py#L27-L62), [model.py](helical/models/nicheformer/model.py#L13-L52), [model.py](helical/models/transcriptformer/model.py#L32-L66), [model.py](helical/models/tahoe/model.py#L18-L73)

## The Shared Contract: `HelicalRNAModel`

All six models inherit from `HelicalRNAModel`, which itself extends the abstract `HelicalBaseFoundationModel`. The base class declares two abstract methods — `process_data` and `get_embeddings` — plus a lightweight `BaseModelProtocol` for static type checking, meaning any RNA model in the repository is guaranteed to expose the same two-stage API regardless of its internals. The RNA-specific base class adds one critical safety net: `ensure_rna_data_validity`, which verifies that the requested gene-name column exists in `adata.var` and that `adata.X` contains integer raw counts when `use_raw_counts=True` (summing counts into `adata.obs["total_counts"]` to check integrality).

This validation matters because each model's downstream tokenizer makes silent assumptions about its input. Geneformer and Tahoe index genes by Ensembl ID; scGPT and UCE look genes up by symbol. Passing the wrong identifier system would otherwise fail deep inside tokenization rather than at the boundary, so the base class forces the error to surface early with an explicit `KeyError` or `ValueError`.

Sources: [base_models.py](helical/models/base_models.py#L21-L72), [base_models.py](helical/models/base_models.py#L74-L116)

## Family Architecture

The six implementations share an identical four-stage lifecycle — configuration, weight download, data processing, embedding extraction — but diverge at the tokenization stage, which is where each model's biological prior is encoded:

```mermaid
flowchart TD
    A["AnnData (cell × gene counts)"] --> V["ensure_rna_data_validity<br/>(base class check)"]
    V --> M{"Gene ID mapping"}
    M -->|Ensembl-keyed| G["Geneformer<br/>TranscriptomeTokenizer<br/>(rank-value encoding)"]
    M -->|Ensembl-keyed| T["Tahoe-x1<br/>vocab filter → DataLoader"]
    M -->|Symbol-keyed| S["scGPT<br/>binning + DataCollator"]
    M -->|Symbol-keyed| U["UCE<br/>ESM2 protein embeddings"]
    M -->|Ensembl-keyed| N["Nicheformer<br/>vocab filter + context tokens"]
    M -->|Ensembl-keyed| TF["Transcriptformer<br/>hydra/OmegaConf pipeline"]
    G --> E["get_embeddings<br/>(mean-pool → np.ndarray)"]
    S --> E
    U --> E
    N --> E
    T --> E
    TF --> E
```

The colored paths above collapse into one operational pattern: instantiate a `*Config`, construct the model (weights download automatically via `Downloader`), call `process_data(adata)`, then call `get_embeddings(dataset)`. The intermediate object returned by `process_data` varies — a HuggingFace `Dataset` for Geneformer and Nicheformer, a custom `UCEDataset` for UCE, and a PyTorch `DataLoader` for Tahoe — but it is always accepted directly by the same model instance's `get_embeddings`.

Sources: [base_models.py](helical/models/base_models.py#L21-L24), [model.py](helical/models/geneformer/model.py#L77-L125), [model.py](helical/models/tahoe/model.py#L117-L190)

## Geneformer

Geneformer is a transformer-based masked language model built on HuggingFace's `BertForMaskedLM`, with genes ranked by expression value per cell rather than represented as raw counts. The Helical implementation exposes **three model generations and nine checkpoints** through a single `GeneformerConfig(model_name=...)` parameter, with names encoding layer count, training-set size, and context length (e.g., `gf-12L-38M-i4096` = 12 layers, 38M-cell corpus, 4096-token input). Deprecated v1-era names are auto-remapped with a warning so older notebooks keep working.

Two configuration decisions shape the output. First, `emb_mode` selects `"cls"` (CLS-token embedding, v2+ only), `"cell"` (mean-pooled over non-CLS tokens, the default), or `"gene"` (per-gene-token embeddings returned with their Ensembl IDs). Second, `emb_layer` selects which transformer layer to quantize — `-1` (the last layer) is the default, and the constructor explicitly warns when you choose a non-final layer since this changes both zero-shot embeddings and fine-tuning behavior. For attention inspection, `output_attentions=True` must be set at construction time because it forces eager attention (flash-attention backends cannot emit attention matrices).

At the data boundary, Geneformer's vocabulary is Ensembl-keyed, so `process_data` routes symbols through `ensure_ensembl_ids` mapping and then `require_vocabulary_overlap` verifies that Ensembl-indexed input actually intersects the vocabulary — well-formed IDs from another species would otherwise tokenize to nothing silently.

Sources: [model.py](helical/models/geneformer/model.py#L83-L125), [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L15-L49), [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L106-L142), [model.py](helical/models/geneformer/model.py#L177-L200)

> [!TIP]
> Geneformer's `model_name` is the single lever controlling tokenizer behavior: the config's internal `model_map` derives `input_size` (2048 vs 4096), `special_token` availability, and embedding width (256–1152) from the checkpoint name, so switching checkpoints silently changes your output dimensionality.

## scGPT

scGPT loads the **continuous pre-training checkpoint** (`scGPT_CP/best_model.pt`) from the original bowang-lab repository, which performs best on zero-shot embedding tasks. Unlike the other models here, scGPT does not normalize counts — it applies value **binning** (discretizing expression into a fixed vocabulary of expression values, seeded via `binning_seed` for reproducibility) inside a `DataCollator` at DataLoader construction time, with `keep_first_n_tokens=1` protecting the CLS token and `MAX_LENGTH=1200` capping sequence length.

The `scGPTConfig` exposes the full original-architecture parameter set — 12 layers, 8 heads, 512-dim embeddings by default — so you can reshape the network before loading weights (useful for fine-tuning experiments, though mismatched weights will fail to load). Setting `accelerator=True` wraps the model in a HuggingFace `Accelerator` for device management.

`get_embeddings` is the most configurable in the family: beyond `emb_mode`, it accepts per-call `output_attentions` (returning per-sample attention maps of shape `(n_heads, seq_len, seq_len)` from a selectable `attn_layer`), and `output_genes` (returning the gene lists aligned with gene-level embeddings). Note the constructor fixes seeds before every embedding run specifically so binning is deterministic across calls.

Sources: [model.py](helical/models/scgpt/model.py#L24-L89), [model.py](helical/models/scgpt/model.py#L91-L160), [scgpt_config.py](helical/models/scgpt/scgpt_config.py#L17-L100)

## UCE

UCE (Universal Cell Embedding) is architecturally the most distinctive member of the family: it represents each gene by an **ESM2 protein-language-model embedding** rather than a learned token, which is what enables its signature capability — **cross-species generalization** across eight organisms (human, mouse, frog, zebrafish, mouse lemur, pig, and two macaque species), selectable via the `species` config parameter. Each species ships its own `gene_symbol_to_embedding_ESM2.pt` lookup table, downloaded on demand.

Two checkpoints are available through `model_name`: the 4-layer reference model (`4layer_model`, default) and the larger 33-layer model (`33l_8ep_1024t_1280`, 1280-dim output). At `process_data` time, UCE filters the AnnData to genes that exist in the species' protein-embedding table via `load_gene_embeddings_adata`, computes chromosomal token positions for each gene, and packages everything into a `UCEDataset` — optionally pre-filtering genes by minimum cell count (`filter_genes_min_cell`). Because genes are looked up by **symbol** in the protein-embedding table, `process_data` routes Ensembl-indexed input through `ensure_gene_symbols` first; an Ensembl-indexed AnnData would otherwise match nothing.

Sources: [model.py](helical/models/uce/model.py#L27-L93), [model.py](helical/models/uce/model.py#L96-L200), [uce_config.py](helical/models/uce/uce_config.py#L5-L16), [uce_config.py](helical/models/uce/uce_config.py#L18-L58)

## Nicheformer

Nicheformer is the family's **spatial-omics** entry: a 49M-parameter, 12-layer MLM encoder (512 hidden dim, 16 heads) pre-trained on both dissociated and spatial technologies (MERFISH, CosMx, Xenium, 10x, CITE-seq, Smart-seq v4), producing 512-dimensional cell embeddings via mean-pooling. Its differentiator is **context conditioning** — the tokenizer reads optional `adata.obs` columns (`modality`: dissociated/spatial, `specie`: human/mouse, `assay`: technology string) and prepends corresponding context tokens, so the same gene expression matrix embeds differently depending on how it was measured. Missing metadata columns are silently ignored.

Configuration is minimal compared to siblings: `model_name` points to the HuggingFace repo (`theislab/Nicheformer`), `layer` selects the embedding layer, `with_context` toggles whether context tokens participate in the mean-pool, and `technology_mean` optionally supplies per-gene technology means for extra normalization inside the tokenizer. Data processing filters the AnnData to the Nicheformer vocabulary, mapping symbols to Ensembl IDs through a static BioMart table when needed and raising a `ValueError` if zero genes survive the intersection.

Sources: [model.py](helical/models/nicheformer/model.py#L13-L76), [model.py](helical/models/nicheformer/model.py#L78-L185), [nicheformer_config.py](helical/models/nicheformer/nicheformer_config.py#L14-L50)

## TranscriptFormer

TranscriptFormer, from CZI, is a **cross-species likelihood-based** model with three checkpoints: `tf_sapiens` (human), `tf_metazoa` (17 species spanning drosophila to spongilla), and `tf_exemplar` (a 5-species subset). Its gene representation combines Ensembl-ID vocabs with **ESM2-derived embeddings per species** (shipped as `.h5` vocab files), and out-of-distribution species can be added at runtime through "embedding surgery" (`change_embedding_layer`) via `pretrained_embedding` or `pretrained_embedding_species` — a mechanism none of the other models offer.

TranscriptFormer is the only model in the family configured through **Hydra/OmegaConf**: `TranscriptFormerConfig` builds a partial config that the constructor merges with the checkpoint's cached `config.json`, so checkpoint-defined architecture parameters always win over user config unless explicitly overridden. `process_data` accepts either a list of AnnData objects or a list of file paths, and `clip_counts` (default 30) bounds expression values while `filter_outliers` and `min_expressed_genes` provide cell-level QC hooks. Its `get_embeddings` can also return per-gene log-likelihoods (`output_keys=["gene_llh", "llh"]`), making it the family's choice for likelihood-based anomaly detection or cell-state scoring rather than pure embedding retrieval.

Sources: [model.py](helical/models/transcriptformer/model.py#L32-L170), [transcriptformer_config.py](helical/models/transcriptformer/transcriptformer_config.py#L14-L84), [transcriptformer_config.py](helical/models/transcriptformer/transcriptformer_config.py#L86-L176)

## Tahoe-x1

Tahoe-x1, from Tahoe Therapeutics, is the newest and largest family member, loaded directly from HuggingFace (`tahoebio/Tahoe-x1`) via `TXModel.from_hf` rather than the file-based `Downloader` used by siblings. Three sizes are declared — `70m` (12 layers, 512-dim, currently available), `1b` (24 layers, 1024-dim), and `3b` (36 layers, 1536-dim) — selected by `model_size`. It defaults to **Flash Attention** (`attn_impl="flash"`); switching to `"torch"` enables attention-weight extraction at a memory and speed cost, enforced because flash kernels cannot materialize attention matrices.

Tahoe breaks from the family's `Dataset`-returning convention: `process_data` returns a ready-to-use PyTorch `DataLoader` (with configurable `num_workers` and `prefetch_factor` for throughput), and `get_embeddings` accepts `return_gene_embeddings=True` to return both cell embeddings and per-cell gene-level embeddings as a list of pandas Series in a single call. Its data path mirrors Geneformer's: Ensembl-ID mapping via `ensure_ensembl_ids`, vocabulary-overlap validation via `require_vocabulary_overlap`, then filtering to in-vocabulary genes with an explicit match-count log line.

Sources: [model.py](helical/models/tahoe/model.py#L18-L115), [model.py](helical/models/tahoe/model.py#L117-L190), [tahoe_config.py](helical/models/tahoe/tahoe_config.py#L12-L74)

> [!TIP]
> Tahoe's `process_data` → `get_embeddings` round-trip returns a tuple when either `return_gene_embeddings` or `output_attentions` is set — destructure accordingly (`cell, gene = tahoe.get_embeddings(dl, return_gene_embeddings=True)`), or you will silently receive a tuple instead of an array.

## Cross-Model Comparison

The table below consolidates the operational differences that determine model selection within this family:

| Dimension | Geneformer | scGPT | UCE | Nicheformer | TranscriptFormer | Tahoe-x1 |
|---|---|---|---|---|---|---|
| Gene key | Ensembl ID | Gene symbol | Gene symbol | Ensembl ID | Ensembl ID | Ensembl ID |
| Backbone | BERT MLM (`BertForMaskedLM`) | Custom transformer | 4L/33L transformer | 12L MLM (49M) | Hydra-instantiated | 12L–36L (70M–3B) |
| Species | Human | Human | 8 species | Human + mouse | 1–17 species | Human |
| Embedding modes | cls / cell / gene | cls / cell / gene | cell | cell (mean-pooled) | gene / cell + likelihoods | cell / gene |
| Attention output | At construction (`output_attentions`) | Per call (`output_attentions`) | — | Per call | — | `attn_impl="torch"` |
| `process_data` returns | HF `Dataset` | HF-compatible `Dataset` | `UCEDataset` | HF `Dataset` | AnnDataset | `DataLoader` |
| Config style | Flat kwargs + model_map | Flat kwargs (original params) | Flat kwargs + species map | Minimal (4 params) | OmegaConf merge | Flat kwargs + HF repo |
| Cross-checkpoint switching | 9 checkpoints, auto-rename | Single (CP) | 2 checkpoints | Single | 3 checkpoints | 3 sizes (1 available) |

Sources: [geneformer_config.py](helical/models/geneformer/geneformer_config.py#L20-L49), [scgpt_config.py](helical/models/scgpt/scgpt_config.py#L17-L52), [uce_config.py](helical/models/uce/uce_config.py#L18-L58), [nicheformer_config.py](helical/models/nicheformer/nicheformer_config.py#L14-L50), [transcriptformer_config.py](helical/models/transcriptformer/transcriptformer_config.py#L14-L40), [tahoe_config.py](helical/models/tahoe/tahoe_config.py#L12-L46)

## Gene Identifier Handling: The Central Pitfall

The single most consequential difference between these models is **which gene identifier system each one keys on**, because the base-class validation will not catch it — a symbol-indexed AnnData passes `ensure_rna_data_validity` for Geneformer, and the failure only appears at tokenization. The framework resolves this with four helpers in `helical/utils/mapping.py`, and every `process_data` in this family applies exactly the right one:

- **`ensure_ensembl_ids`** (Geneformer, Tahoe): populates `adata.var["ensembl_id"]` from the caller's identifier system. If the input is already Ensembl-keyed, IDs are taken directly rather than round-tripped through symbols — Geneformer's vocabulary contains genes with no gene symbol at all (e.g., `ENSG00000159239`), which a symbol round-trip would silently drop.
- **`require_vocabulary_overlap`** (Geneformer, Tahoe): replaces the old shape-based check; since Ensembl input is now accepted directly, vocabulary *membership* — not matrix shape — is what proves the identifiers are usable.
- **`ensure_gene_symbols`** (UCE): routes Ensembl-indexed input to symbols, because UCE's protein-embedding tables are symbol-keyed.
- **`map_gene_symbols_to_ensembl_ids`** (Nicheformer): maps symbols through a static BioMart table, drops unmapped genes, and errors out only if *every* gene fails to map.

The practical rule: check your `adata.var_names` before choosing `gene_names`. If they are Ensembl IDs (`ENSG…`), pass `gene_names="ensembl_id"` to Geneformer/Tahoe/Nicheformer to skip mapping entirely; if they are HGNC symbols, the defaults will map or match automatically.

Sources: [model.py](helical/models/geneformer/model.py#L177-L200), [model.py](helical/models/tahoe/model.py#L150-L165), [model.py](helical/models/uce/model.py#L121-L127), [model.py](helical/models/nicheformer/model.py#L112-L130)

## Choosing Within the Family

A pragmatic selection path grounded in the implementation differences above: start with **Geneformer** if you need the broadest checkpoint landscape (three generations, cancer-tuned variants) and fine-tuning support; choose **UCE** for cross-species work grounded in protein similarity; choose **Nicheformer** if your data is spatial or you want technology-context conditioning; choose **TranscriptFormer** for wide metazoan coverage or likelihood-based scoring; choose **Tahoe-x1** for the largest scale (3B parameters) and throughput-oriented data loading; choose **scGPT** when you need the binning-based representation or fine-grained per-call attention introspection.

Every model in this family supports fine-tuning through the shared heads framework described in [Fine-Tuning Heads](11-fine-tuning-heads) and composed per model in [Fine-Tuning Model Composition](12-fine-tuning-model-composition); the underlying `process_data` → `get_embeddings` data flow is detailed in [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings), and gene mapping internals in [Gene ID Mapping and Validation](19-gene-id-mapping-and-validation). To see any of these models end-to-end, the run scripts under `examples/run_models/` (e.g., `run_geneformer.py`, `run_scgpt.py`, `run_tahoe.py`) are the shortest executable reference, and the notebooks in [Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks) pair each model with a worked dataset.
