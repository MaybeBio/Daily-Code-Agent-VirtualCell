

While most foundation models in helical treat single-cell transcriptomics as a token-vocabulary problem, the **LLM-backed cell models** family takes a fundamentally different route: it reuses language-model machinery — either by *serializing cells into natural language*, by *borrowing text embeddings of genes*, or by *porting an LLM training stack onto transcriptomic tokens*. This page documents the three implementations in `helical/models/` that follow this philosophy: **Cell2Sen** (`c2s`), **GenePT** (`genept`), and **Tahoe-x1** (`tahoe`). All three satisfy the same `process_data` → `get_embeddings` contract described in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy) and are configured through the pattern covered in [Model Configuration System](9-model-configuration-system) — the difference lies entirely in *how* the language model is wired to the expression matrix.

Sources: [base_models.py](helical/models/base_models.py#L22-L26), [model.py](helical/models/c2s/model.py#L1-L11)

## The Three Integration Strategies

The term "LLM-backed" covers three distinct architectural relationships between the language model and the transcriptomic data, and understanding this taxonomy is the key to choosing between the implementations:

```mermaid
flowchart TB
    subgraph S1["Strategy 1 — Text-native: Cell2Sen"]
        A1["AnnData counts"] -->|"normalize + rank"| B1["Cell Sentence<br/>(space-separated gene names)"]
        B1 -->|"prompt template"| C1["Gemma 2 LLM<br/>(2B / 27B)"]
        C1 -->|"hidden-state pooling"| D1["Cell Embedding"]
        C1 -->|"text generation"| E1["Perturbed Cell Sentence"]
    end
    subgraph S2["Strategy 2 — Text-derived: GenePT"]
        A2["AnnData counts"] -->|"HVG + normalize"| B2["Expression Matrix"]
        G2["GPT-3.5 gene embeddings<br/>(precomputed JSON)"] -->|"matmul Σ expr × emb"| C2
        B2 --> C2["Cell Embedding"]
    end
    subgraph S3["Strategy 3 — LLM-foundry port: Tahoe-x1"]
        A3["AnnData counts"] -->|"Ensembl mapping"| B3["Gene ID Tokens"]
        B3 -->|"GeneEncoder +<br/>ContinuousValueEncoder"| C3["MPT-style Transformer<br/>(minimal_llm_foundry)"]
        C3 -->|"CLS / mean-pool"| D3["Cell & Gene Embeddings"]
    end
```

Cell2Sen loads a genuine decoder-only causal LM (`AutoModelForCausalLM`) and interacts with it through prompts, making it the only implementation that can *generate* new content (perturbed cell profiles as text). GenePT never runs an LLM at inference time at all — it consumes a static table of OpenAI GPT-3.5 text embeddings keyed by gene symbol, so inference reduces to a weighted matrix product. Tahoe-x1 is the deepest port: it vendors a trimmed copy of MosaicML's LLM Foundry stack under `tahoe_x1/minimal_llm_foundry/` and trains that decoder stack on gene-token sequences, keeping the LLM engineering (flash attention, parameter init registries, MPT-style modeling) while replacing the vocabulary with genes.

Sources: [model.py](helical/models/c2s/model.py#L1-L11), [model.py](helical/models/genept/model.py#L1-L42), [modeling_mpt.py](helical/models/tahoe/tahoe_x1/minimal_llm_foundry/modeling_mpt.py#L1-L2), [c2s.md](docs/model_cards/c2s.md#L40-L45)

## Cell2Sen: Gene Expression as Natural Language

### Model Architecture and Loading

`Cell2Sen` extends `HelicalBaseFoundationModel` directly and instantiates the C2S-Scale fine-tuned Gemma checkpoints — `vandijklab/C2S-Scale-Gemma-2-2B` (default) or `vandijklab/C2S-Scale-Gemma-2-27B` — via `AutoModelForCausalLM.from_pretrained` with Hugging Face auto-loading. The constructor resolves three inference-critical concerns in one pass: the attention implementation (`flash_attention_2` only when CUDA is configured, SDPA otherwise), the tensor dtype (`bfloat16` or `float32`, with an automatic CPU fallback because bfloat16 is unsupported on CPU), and optional 4-bit NF4 quantization via `BitsAndBytesConfig` with double quantization. The 2B variant is practical on modest hardware, while the 27B variant realistically requires quantization or multi-GPU setups.

```mermaid
flowchart LR
    A["AnnData"] --> B["normalize_total(1e4)<br/>+ log1p(base=10)"]
    B --> C["Sort genes by expression<br/>(descending), optional max_genes cut"]
    C --> D["Cell Sentence:<br/>'GENE1 GENE2 GENE3 ...'"]
    D --> E["Embedding prompt<br/>or Perturbation prompt"]
    E --> F["Gemma 2 forward pass"]
    F --> G["mean_pool / last_token<br/>aggregation"]
    G --> H["Cell embedding (B, hidden_size)"]
    F -.->|"output_attentions=True"| I["Token → gene attention maps"]
```

Sources: [model.py](helical/models/c2s/model.py#L54-L112), [config.py](helical/models/c2s/config.py#L84-L103), [base_models.py](helical/models/base_models.py#L28-L55)

### The Cell Sentence Pipeline

`process_data` performs the serialization step that makes this model work: it copy-normalizes the input with `scanpy` (`normalize_total` to 10,000 counts, then log1p in base 10 — the paper's scheme that enables accurate expression reconstruction), then for each cell extracts non-zero genes, sorts them in **descending order of expression**, and joins their names into a space-separated string — the "cell sentence". Organism identity is resolved defensively from the config, `adata.uns['organism']`, per-cell `obs` columns, or the `species` analogues, defaulting to `"unknown"`. When `return_fit=True`, an online per-rank mean of expression values is accumulated across all cells and fitted with a `LinearRegression` in log-rank space, yielding `slope`/`intercept`/`r_squared` parameters that map between expression values and gene ranks. The output is a Hugging Face `Dataset` — not a tensor DataLoader — carrying columns `cell_sentence`, `fit_parameters`, `organism`, and `perturbations`, reflecting the model's text-first worldview.

Sources: [model.py](helical/models/c2s/model.py#L204-L341)

### Embeddings, Prompts, and Attention

`get_embeddings` renders each cell sentence into the built-in `EMBEDDING_PROMPT` (which instructs the model to predict the cell type) or a custom `embedding_prompt_template`, tokenizes without truncation, and runs a single forward pass with `output_hidden_states=True`. Because Gemma is a causal LM producing one hidden state per token, the per-cell vector is formed by **aggregation**: `mean_pool` averages all non-padding token hidden states, while `last_token` takes the hidden state at the final non-padding position — the position where the model would predict the next token. When `output_attentions=True` is requested, the model temporarily switches to the `eager` attention implementation (SDPA and FlashAttention cannot return attention maps), uses the tokenizer's `offset_mapping` to map each token back to the gene whose character span it overlaps, and aggregates token-level attention to gene-level via an einsum-based word-attention reduction — returning, per sample, an array of shape `(num_heads, num_genes, num_genes)` plus the gene-name list needed to interpret it. This mirrors the attention-extraction API of Geneformer but performs the token↔gene alignment through character offsets instead of a fixed vocabulary index.

> [!TIP]
> Attentions in Cell2Sen are **gene-level, not token-level**: `_gene_ids_from_offsets` assigns each token the index of the gene whose character span it overlaps, and `_aggregate_token_to_word_attention` averages sub-word tokens back into genes. When interpreting `attn_list` outputs, index rows/columns by the returned `gene_names_list`, never by tokenizer IDs.

Sources: [model.py](helical/models/c2s/model.py#L117-L200), [model.py](helical/models/c2s/model.py#L343-L489), [config.py](helical/models/c2s/config.py#L6-L10)

### Generative Perturbation Prediction

What no other helical model offers is `get_perturbations`: it fills the `PERTURBATION_PROMPT` template with the control cell sentence and the perturbation description (taken from the dataset's `perturbation_column` or an explicit `perturbations_list` override), then calls `model.generate` with greedy decoding and up to `max_new_tokens` (default 200; roughly 4 tokens per gene). The prompt tokens are sliced off before decoding, so the return value contains only the generated "Perturbed Cell Sentence" text. Under quantization, the method temporarily disables `torch._dynamo` compilation, since torch.compile is incompatible with bitsandbytes quantized weights during generation. The returned dataset gains a `perturbed_cell_sentence` column, enabling perturbation-response studies in expression space via the `return_fit` rank↔expression mapping.

Sources: [model.py](helical/models/c2s/model.py#L491-L599), [config.py](helical/models/c2s/config.py#L11-L16)

### Cell2Sen Configuration Reference

| Parameter | Default | Purpose / Notes |
|---|---|---|
| `model_size` | `"2B"` | `"2B"` or `"27B"`; selects the C2S-Scale-Gemma-2 checkpoint |
| `batch_size` | `16` | Batch size for embedding and generation passes |
| `organism` | `None` | Falls back to `adata.uns` / `adata.obs` detection at runtime |
| `perturbation_column` | `None` | `obs` column holding perturbation labels |
| `max_new_tokens` | `200` | Generation cap; one gene ≈ 4 tokens |
| `max_genes` | `None` | Truncates each sentence to top-N expressed genes |
| `aggregation_type` | `"mean_pool"` | `"mean_pool"` or `"last_token"` hidden-state pooling |
| `embedding_prompt_template` | `None` | Custom prompt; defaults to built-in cell-type prompt |
| `return_fit` | `False` | Fit linear rank↔expression model, return parameters |
| `dtype` | `"bfloat16"` | `"bfloat16"` or `"float32"`; auto-downgrades on CPU |
| `use_quantization` | `False` | 4-bit NF4 bitsandbytes quantization with double quant |
| `use_flash_attn` | `False` | FlashAttention-2 on CUDA; SDPA otherwise |
| `device` | `"cpu"` | `"cpu"` or `"cuda"` |
| `seed` | `42` | Reproducibility seed |

Sources: [config.py](helical/models/c2s/config.py#L17-L82), [config.py](helical/models/c2s/config.py#L84-L139)

## GenePT: Precomputed Text Embeddings

### Design: Inference Without a Language Model

`GenePT` extends `HelicalRNAModel` and is the lightest of the three — there is no GPU-loaded model at all. At construction, the `Downloader` fetches a single artifact, `genept/genept_embeddings/genept_embeddings.json`, a table of **OpenAI GPT-3.5 text embeddings keyed by uppercase gene symbol** (each entry carries a 512-dimensional `embeddings` vector, matching the `embsize: 512` entry in the config's `model_map`). All LLM "reasoning" was paid for at table-creation time; inference is pure linear algebra.

Sources: [model.py](helical/models/genept/model.py#L20-L42), [genept_config.py](helical/models/genept/genept_config.py#L54-L68)

### Processing and Symbol-Keyed Lookup

`process_data` follows the standard RNA-model validation path (`ensure_rna_data_validity` for string gene names and integer counts) and then applies `seurat_v3` highly-variable-gene selection, `normalize_total` to 1e4, and log1p — subsetting the object to the HVG set. The critical idiosyncrasy is identifier direction: while models like Geneformer and Tahoe are keyed on **Ensembl IDs**, GenePT's table is keyed on **gene symbols**, so `ensure_gene_symbols` maps Ensembl IDs *to* symbols and drops genes without a symbol mapping (human only). The code comments explicitly document a historical bug where the mapping guard was inverted, making this a deliberate and load-bearing design point rather than incidental plumbing.

> [!TIP]
> GenePT reverses the identifier convention of every other RNA model in helical: its embedding table is symbol-keyed, so pass Ensembl IDs and let `ensure_gene_symbols` convert them — or feed symbols directly. If your `adata.var` index contains Ensembl IDs, the lookup must translate to symbols before matching against the JSON table, and unmatched genes are silently dropped with a logged count.

Sources: [model.py](helical/models/genept/model.py#L44-L100), [model.py](helical/models/genept/model.py#L62-L74)

### Cell Embedding as a Weighted Sum of Gene Vectors

The embedding step is a single matrix product: `get_text_embeddings` looks up each HVG's embedding by uppercased symbol, collects the matched genes, and computes `torch.matmul(X[:, matched_genes], weights)` — i.e., each cell's embedding is the expression-weighted sum of its genes' GPT-3.5 text vectors. `get_embeddings` then L2-normalizes rows for cosine-geometry downstream use. Because matched genes are dropped from the lookup, the returned matrix dimensionality (512) is fixed, but the effective gene set per AnnData depends on overlap with the table — the log line "Couldn't find N genes in embeddings" is your coverage indicator.

Sources: [model.py](helical/models/genept/model.py#L101-L159)

### GenePT Configuration Reference

| Parameter | Default | Purpose / Notes |
|---|---|---|
| `model_name` | `"gpt3.5"` | Only `"gpt3.5"` is mapped (`input_size: 4096`, `embsize: 512`) |
| `batch_size` | `24` | Batch size (unused by the pure-tensor embedding path) |
| `emb_layer` | `-1` | Embedding layer selector (kept for interface parity) |
| `emb_mode` | `"cell"` | `"cls"`, `"cell"`, or `"gene"` |
| `device` | `"cpu"` | Accepted for API parity; no weights are loaded |
| `accelerator` | `False` | Accelerator flag for interface parity |
| `nproc` | `1` | Processing worker count |
| `custom_attr_name_dict` | `None` | Extra `obs` attributes carried into the dataset |

Sources: [genept_config.py](helical/models/genept/genept_config.py#L17-L68), [genept_config.py](helical/models/genept/genept_config.py#L69-L85)

## Tahoe-x1: An LLM Training Stack Ported to Transcriptomics

### Self-Contained LLM Foundry Port

`Tahoe` extends `HelicalRNAModel` and wraps `TXModel`, a self-contained extraction of the Tahoe-x1 codebase from Tahoe Therapeutics. The `tahoe_x1/minimal_llm_foundry/` subtree is licensed from **MosaicML LLM Foundry** and carries the MPT-style modeling machinery — flash-attention padding utilities, grouped-query attention, dMoE feed-forwards, parameter-init registries — while `tahoe_x1/model/` hosts the transcriptomic head modules. This makes Tahoe-x1 the only model in the family whose *training-time* architecture is LLM engineering applied directly to gene tokens: the model is loaded in one call via `TXModel.from_hf(repo_id="tahoebio/Tahoe-x1", model_size=..., attn_impl=...)`, moved to device, and set to eval mode.

```mermaid
flowchart TB
    A["AnnData"] --> B["ensure_ensembl_ids<br/>+ vocabulary overlap check"]
    B --> C["loader_from_adata<br/>(collator + gene tokenizer)"]
    C --> D["GeneEncoder<br/>(vocab → d_model)"]
    C --> E["ContinuousValueEncoder<br/>(expression values → d_model)"]
    F["flag_encoder (2-token embedding)"] --> G
    D --> G["Sum of token + value + flag embeddings"]
    E --> G
    G --> H["TXEncoder × n_layers<br/>(TXBlock: GQA + flash attn + GLU)"]
    H --> I["cell_emb_style:<br/>cls / avg-pool / w-pool"]
    H --> J["ExprDecoder / MVCDecoder<br/>(training-time heads)"]
    I --> K["Cell embeddings"]
    H -.->|"return_gene_embeddings=True"| L["Per-cell gene embeddings<br/>(list of pandas Series)"]
```

Sources: [model.py](helical/models/tahoe/model.py#L77-L108), [model.py](helical/models/tahoe/tahoe_x1/model/model.py#L1-L36), [modeling_mpt.py](helical/models/tahoe/tahoe_x1/minimal_llm_foundry/modeling_mpt.py#L1-L2)

### Architecture Internals of TXModel

Unlike Cell2Sen's prompt-based interface, `TXModel` builds its own encoder stack: a `GeneEncoder` embedding table over the gene vocabulary (with padding index), a `ContinuousValueEncoder` projecting raw expression values into `d_model` (only the continuous input style is supported — no expression binning), a two-entry `flag_encoder` marking generated/masked positions, and `n_layers` `TXBlock`s assembled into a `TXEncoder` with optional pre-norm. Training-oriented heads — `ExprDecoder` for expression prediction and an optional `MVCDecoder` (masked value collision, scGPT-style) and `ChemEncoder` for drug fingerprints — are constructed from config but are inert during helical's inference flow. Cell embeddings honor the `cell_emb_style` setting (`cls`, `avg-pool`, `w-pool`), and `return_gene_embeddings=True` switches `from_hf` into a mode that keeps per-token outputs so gene-level embeddings can be surfaced as a list of pandas Series keyed by Ensembl ID.

Sources: [model.py](helical/models/tahoe/tahoe_x1/model/model.py#L87-L159), [model.py](helical/models/tahoe/tahoe_x1/model/model.py#L180-L200)

### Data Path: Vocabulary Overlap and the Collator

`process_data` enforces the Ensembl-ID convention: identifiers are normalized via `ensure_ensembl_ids`, then `require_vocabulary_overlap` validates membership against the model's `GeneVocab` before genes are mapped to integer vocabulary IDs (`id_in_vocab ≥ 0`) and the AnnData is subset to matched genes. The final hand-off is `loader_from_adata`, which wraps the data in a PyTorch `DataLoader` with the model's collator config, `batch_size`, `max_length` (default 2048), `num_workers`, and `prefetch_factor`. The streaming DataLoader design (vs. Cell2Sen's Hugging Face `Dataset`) reflects the LLM-foundry heritage, where sequence packing and padding control are data-collator concerns.

Sources: [model.py](helical/models/tahoe/model.py#L110-L189), [model_card](docs/model_cards/tahoe.md#L81-L94)

### Attention Extraction Trade-off

Tahoe defaults to `attn_impl='flash'` for speed and memory efficiency, but FlashAttention cannot emit attention matrices; requesting `output_attentions=True` therefore requires constructing the model with `attn_impl='torch'`, accepting slower, more memory-hungry inference in exchange for attention tensors shaped `(n_batches, batch_size, n_heads, seq_len, seq_len)`, selectable per layer via `attn_layer`. This is the same flash-vs-eager tension documented for helical generally in [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration), but here the choice is fixed at construction time rather than swapped at call time as in Cell2Sen.

Sources: [model.py](helical/models/tahoe/model.py#L53-L75), [model.py](helical/models/tahoe/model.py#L191-L200), [tahoe.md](docs/model_cards/tahoe.md#L96-L128)

### Tahoe Configuration Reference

| Parameter | Default | Purpose / Notes |
|---|---|---|
| `model_size` | `"70m"` | `"70m"` (12L, d=512), `"1b"` (24L, d=1024), `"3b"` (36L, d=1536) |
| `batch_size` | `8` | Inference batch size |
| `emb_mode` | `"cell"` | `"cell"` mean-pooled cells or `"gene"` per-gene tokens |
| `device` | `"cpu"` | `"cpu"` or `"cuda"` |
| `attn_impl` | `"flash"` | `"flash"` fast / `"torch"` required for attention output |
| `max_length` | `2048` | Maximum tokenized sequence length |
| `num_workers` | `8` | DataLoader workers |
| `prefetch_factor` | `48` | Batches prefetched per worker |
| `hf_repo_id` | `"tahoebio/Tahoe-x1"` | Hugging Face repository override |

Sources: [tahoe_config.py](helical/models/tahoe/tahoe_config.py#L19-L56), [tahoe_config.py](helical/models/tahoe/tahoe_config.py#L58-L99)

## Cross-Model Comparison

| Dimension | Cell2Sen | GenePT | Tahoe-x1 |
|---|---|---|---|
| LLM relationship | Runs Gemma 2 at inference (prompts + generation) | Static GPT-3.5 embedding table, no runtime LLM | MosaicML LLM Foundry decoder port, gene-token vocabulary |
| Base class | `HelicalBaseFoundationModel` | `HelicalRNAModel` | `HelicalRNAModel` |
| Inference artifact | `vandijklab/C2S-Scale-Gemma-2-{2B,27B}` | `genept_embeddings.json` (downloaded once) | `tahoebio/Tahoe-x1` via `TXModel.from_hf` |
| Gene identifier | Gene **symbols** in text sentences | Gene **symbols** (Ensembl mapped to symbols) | **Ensembl IDs** against `GeneVocab` |
| Intermediate data object | HF `Dataset` of cell sentences | Validated, HVG-subset `AnnData` | PyTorch `DataLoader` (collator-based) |
| Embedding formation | Hidden-state `mean_pool`/`last_token` | `expr · gene_embeddings`, L2-normalized | `cls`/`avg-pool`/`w-pool` over transformer output |
| Generative capability | Yes — perturbed cell sentences via `generate` | No | No |
| Attention extraction | `output_attentions=True`, eager fallback at call time, gene-level maps | Not supported | `attn_impl='torch'` fixed at construction, token-level maps |
| Quantization support | 4-bit NF4 bitsandbytes | N/A | Not exposed |
| Human-only | No (human/mouse via organism detection) | Yes (symbol-keyed human table) | Yes (Ensembl/human vocabulary) |

Sources: [model.py](helical/models/c2s/model.py#L54-L112), [model.py](helical/models/genept/model.py#L20-L42), [model.py](helical/models/tahoe/model.py#L77-L108), [model_card](docs/model_cards/c2s.md#L40-L45)

## Practical Usage Patterns

The canonical end-to-end flows differ by intermediate object, and advanced users should treat the returned dataset/dataloader as an opaque handle rather than re-processing it manually:

```python
# Cell2Sen: text-first flow with generation
from helical.models.c2s import Cell2Sen, Cell2SenConfig
config = Cell2SenConfig(batch_size=16, perturbation_column='perturbation')
cell2sen = Cell2Sen(configurer=config)
dataset = cell2sen.process_data(adata)
embeddings, attn_maps, gene_names = cell2sen.get_embeddings(dataset, output_attentions=True)
perturbed_dataset, sentences = cell2sen.get_perturbations(dataset)
```

```python
# Tahoe-x1: collator flow with dual embeddings
from helical.models.tahoe import Tahoe, TahoeConfig
tahoe = Tahoe(configurer=TahoeConfig(model_size="70m", batch_size=8, device="cuda"))
dataloader = tahoe.process_data(adata)
cell_embs, gene_embs = tahoe.get_embeddings(dataloader, return_gene_embeddings=True)
```

GenePT requires only the two-call flow (`process_data` → `get_embeddings`) with no device or weight management. Full runnable scripts exist in `examples/run_models/run_c2s.py`, `run_tahoe.py`, and the tutorial notebooks [Cell2Sen-Tutorial.ipynb](examples/notebooks/Cell2Sen-Tutorial.ipynb) and [Tahoe-x1-Tutorial.ipynb](examples/notebooks/Tahoe-x1-Tutorial.ipynb) catalogued in [Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks). Note that none of these three models currently attaches a fine-tuning head; for head-based fine-tuning, see [Fine-Tuning Heads](11-fine-tuning-heads) and the models that support it in [Single-Cell RNA Foundation Models](14-single-cell-rna-foundation-models).

Sources: [c2s.md](docs/model_cards/c2s.md#L73-L97), [tahoe.md](docs/model_cards/tahoe.md#L41-L78), [model.py](helical/models/genept/model.py#L44-L159)

## Choosing Between Them

Selection reduces to three questions. If your task is **perturbation-response modeling or anything benefiting from generative text output**, Cell2Sen is the only candidate — budget for Gemma memory (use `model_size="2B"` with `use_quantization=True` for constrained hardware). If you need **fast, dependency-light cell embeddings with semantic gene-to-text grounding**, GenePT offers near-instant inference since the LLM cost is precomputed, at the price of no fine-tuning path and human-symbol-only coverage. If you want **LLM-grade architecture engineering applied natively to transcriptomic tokens** — flash attention, GQA, scalable 70M→3B variants — Tahoe-x1 delivers transformer-scale capability with the standard Ensembl-ID workflow, and is the family's natural bridge to the rest of the catalog described in [Model Catalog and Selection Guide](4-model-catalog-and-selection-guide). All three feed directly into the downstream workflows covered in [Downstream Task Applications](23-downstream-task-applications).
