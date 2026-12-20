

This page documents the two inference-side pipelines that turn a trained BrainBeacon model into usable representations: the **cell embedding pipeline** (`brainbeacon/pipeline/cell_embedding.py`), which produces one vector per cell, and the **gene embedding pipeline** (`brainbeacon/pipeline/gene_embedding.py`), which extracts per-gene token attention and embeddings via forward hooks. Both pipelines consume the token artifacts produced by the tokenization stage and the checkpoints described in the architecture pages — here we focus on how embeddings are actually extracted, pooled, validated, and handed to downstream applications.

Sources: [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1-L200), [gene_embedding.py](/brainbeacon/pipeline/gene_embedding.py#L1-L85)

## Where Embedding Extraction Sits in the Architecture

Upstream pages covered how tokens are built and how the model was trained ([Tokenization Pipeline](6-tokenization-pipeline), [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers), [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives)). The embedding pipelines are the *inference-only* consumer of that stack: they wrap the pretrained `BrainBeacon` model in an `nn.Module` (`BrainBeaconCellCluster`) whose `forward` is a thin delegation to `pretrain_model.encode(...)`, with the source layer controlled by the `emb_layer` config key (`"last"`, `"input"`, or an integer layer index).

```mermaid
flowchart LR
    AD["AnnData input"] --> TOK["Tokenization<br/>(disk joblib or in-memory)"]
    GD["gene_dict.h5ad"] --> TOK
    TOK --> DS["Token dataset<br/>(ZeroshotJoblibDataset / InMemoryTokenDataset)"]
    DS --> ENC["BrainBeaconCellCluster<br/>pretrain_model.encode(output_layer=emb_layer)"]
    CK["Stage1 checkpoint"] --> ENC
    ESM["ESM2 embedding map"] --> ENC
    ENC --> POOL["masked_weighted_pooling<br/>(pool_skip_tokens, weight_mode)"]
    POOL --> OUT1["cell embeddings<br/>adata.obsm['bb_emb']"]
    ENC -. "forward hooks" .-> HOOK["gene_embedding module<br/>per-gene attention + embeddings"]
    HOOK --> OUT2["gene-level result NPZ<br/>(gene_names, coverage, attention)"]
```

The dashed path is the key architectural distinction between the two pipelines: cell embeddings come from the *pooled* encoder output, while gene embeddings are captured *before* pooling, at the individual token position of each gene, using hooks registered on encoder layers.

Sources: [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L203-L251), [gene_embedding.py](/brainbeacon/pipeline/gene_embedding.py#L1-L35)

## Cell Embedding Pipeline: One Contract, Two Execution Modes

The public entry point is `run_stage1_pipeline`, which accepts an `AnnData`, a gene dictionary path, a Stage1 checkpoint, and a config dict, and always returns the input `AnnData` enriched with `adata.obsm["bb_emb"]`. Internally it dispatches on `stage1_mode`, a string that must be `"disk"` or `"memory"` — anything else raises a `ValueError` immediately.

| Aspect | `stage1_mode="disk"` | `stage1_mode="memory"` |
|---|---|---|
| Tokenization | `run_tokenization` → `tokenization_h5ad` writes `tokens-*/` joblib bundles | `tokenize_adata_in_memory` (no files written) |
| Dataset class | `ZeroshotJoblibDataset` (lazy per-sample joblib loads, sequences truncated to 1000) | `InMemoryTokenDataset` (tensors built once in `__init__`, `max_len=context_length`) |
| Inference function | `run_stage1_inference` | `run_bb_inference_fast` |
| Batch size | Forced to 1 | `batch_size` (default 64) with `pin_memory` and multi-worker loading |
| Order handling | Raises `ValueError` on any `obs_names` mismatch | Reorders embeddings to match `obs_names` when counts match |
| Best for | Very large tissues, resumable runs | Interactive analysis and notebooks |

Both modes share the same caching convention: if `save_embedding_path` already exists and `force_tokenize` is false, Stage1 inference is skipped entirely and embeddings are reloaded from the `.npz` archive. The memory mode additionally logs stage timings and clears CUDA cache after completion.

Sources: [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1244-L1393), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1119-L1185), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L866-L917)

## Inside the Inference Loop: Encode → Pool → Align

Whichever mode you pick, the core loop in `CellEmbeddingPipeline.infer` (or its fast in-memory twin inside `run_bb_inference_fast`) follows the same four steps:

```mermaid
flowchart TD
    A["run_stage1_pipeline(adata, gene_dict, ckpt, config)"] --> B{"stage1_mode?"}
    B -->|"disk"| C["run_tokenization<br/>tokens-0000/*.job bundles"]
    B -->|"memory"| D["tokenize_adata_in_memory<br/>(HVG selection, density, deviation)"]
    C --> E["CellEmbeddingPipeline.run<br/>ZeroshotJoblibDataset"]
    D --> F["InMemoryTokenDataset + DataLoader"]
    E --> G["encode: gather ESM rows by token id<br/>build sequence_mask"]
    F --> G
    G --> H["masked_weighted_pooling over gene positions<br/>(skip first pool_skip_tokens aux slots)"]
    H --> I{"Embedding order check vs obs_names"}
    I -->|"memory"| J["reorder to obs_names"]
    I -->|"disk + mismatch"| K["raise ValueError, no save"]
    J --> L["np.savez_compressed + adata.obsm['bb_emb']"]
    K --> L
```

**1. Token batch assembly.** Each dataset yields seven aligned arrays per cell: `real_indices`, `attention_mask`, `connect_comp`, `rna_type`, `cell_raw_index`, `neighbor_gene_distribution`, and `exp`. The pipeline derives a `sequence_mask` from the real-token positions (`(~attention_mask).long()` in the fast path) and gathers ESM2 protein-language-model vectors for every token id in one `index_select` against the preloaded ESM map, reshaping to `(batch, seq_len, esm_dim)`.

**2. Encoding.** The batch is passed through `BrainBeaconCellCluster`, which returns token-level hidden states from the configured `emb_layer` — `"last"` selects the final encoder layer output, making this the hook point if you want earlier-layer representations.

**3. Pooling.** Token states are reduced to one cell vector by `masked_weighted_pooling`, which supports five `weight_mode` schemes: `"expression"` (default — weights each token by its normalized expression, optionally `log1pnorm`-scaled, plus a fixed `cd_weight` cell-density term), `"none"` (plain masked mean), and rank-based `"linear"`, `"expdecay"`, `"softmax"`. The first `pool_skip_tokens` positions (auxiliary slots) are excluded before pooling. The full weighting mathematics, and how to tune them, belong to [Pooling and Readout Strategies](14-pooling-and-readout-strategies); here it suffices to know that `weight_mode`, `cd_weight`, `expr_mode`, `weight_decay`, and `temperature` are all read from the inference config with safe defaults.

**4. Alignment and persistence.** The returned object is a list of `(cell_id, embedding)` tuples. `run_bb_inference_fast` verifies the ids against `adata.obs_names` and permutes the embedding matrix into obs order (a hard error if a cell id is missing); `run_stage1_inference` is stricter and aborts on the first positional mismatch. Final results are written via `np.savez_compressed(path, embeddings=...)` and stored in `obsm["bb_emb"]` — the exact slot that Stage2 and the label-transfer pipelines consume.

Sources: [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L657-L790), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L919-L1117), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1188-L1242), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L141-L200)

> [!TIP]
> Attention extraction rides the same loop: passing `return_attention=True` to `run`/`infer` registers hooks only on the requested layers, averages or maxes over heads (`attention_reduce="mean_head"` by default), and downcasts to `float16` — a full `(1000 × 1000)` attention map costs ~2 MB per sample instead of gigabytes when all layers and heads are kept.

## Checkpoint Loading and Embedding-Table Post-Processing

`CellEmbeddingPipeline.initialize_model` loads the checkpoint with two possible strictness levels. With `strict_load=True`, `load_state_dict` runs in strict mode and two post-load transforms are applied; with the default non-strict path, any parameter whose name exists but whose shape differs from the live model is *skipped with an explicit warning* (name and both shapes printed) rather than crashing — useful when loading checkpoints trained with slightly different vocabulary sizes.

After weights land, three optional embedding-table surgeries run, all gated by config:

- **Homo-mean override** (`homo_mean_targets` containing `"gene_id"` or `"esm"`): rows of the gene-ID embedding table (and/or the fixed ESM map) belonging to the same homology group are replaced by their group mean, regularizing genes that lack species-specific training signal.
- **`comp_center`**: selected native tables are mean-centered row-wise — supported targets are `"gid"`, `"homo"`, `"rna"`, `"pos"`, `"dev"`, and `"esm"` (the ESM variant also handles all-zero rows safely). Legacy key `"gene_id"` is normalized to `"gid"` during config normalization.
- **ESM map transforms** (`apply_homo_mean_to_esm_map`): the same centering/override logic applied to the external ESM lookup before any batch gathers rows from it.

Sources: [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L360-L399), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L514-L592), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L25-L93)

## Gene Embedding Pipeline: Hook-Based Per-Gene Extraction

The gene pipeline answers a different question: instead of one vector per cell, it asks *what does the model know about each gene token* — both its contextual embedding and the attention it exchanges with other tokens. The module is explicitly designed around **forward hooks on encoder layers** and reuses the cell pipeline's building blocks (`CellEmbeddingPipeline`, `normalize_brainbeacon_model_config`, `run_tokenization`) rather than reimplementing them. Notably, it also reuses disk tokenization — it imports `run_tokenization` and declares the same seven required token file prefixes, so a cell-embedding run and a gene-analysis run can share the same token cache directory.

Because gene-level outputs are consumed by interpretability workflows, the module is validation-heavy. Every option string is checked against a fixed whitelist before any model work happens, and token bundles are fingerprinted with a manifest (`token_manifest.json`), a tokenization lock file (`.tokenization.lock`), and explicit schema names/versions (`brainbeacon_gene_tokens` v2, `brainbeacon_gene_analysis_result` v2).

| Option | Allowed values | Role |
|---|---|---|
| `mode` | `attention`, `embedding`, `both` | What to extract per gene token |
| `attention_layers` | `"last"`, `"all"`, or comma-separated ints (negative indexing supported, duplicates rejected) | Which encoder layers to hook |
| `attention_average` | `population`, `coobserved`, `both` | How per-head attention is averaged across cells |
| `output_axis` | `compact`, `full` | Dimensionality of the returned gene matrix |
| `out_dtype` | `float16`, `float32` | Storage dtype of results |
| `hvg_source` / `hvg_flavor` | `raw`/`x_log`; `seurat_v3`, `seurat`, `cell_ranger` | Which highly-variable-gene set defines the gene universe |
| `max_cells`, `memory_limit_gib` | positive int / float | Sample-size and memory guards |

Layer selection is resolved by `resolve_attention_layers`: `"last"` maps to `(nlayers - 1,)`, `"all"` to `range(nlayers)`, and explicit indices accept Python-style negatives (e.g., `-1` on a 12-layer model resolves to layer 11), with an `IndexError`-style `ValueError` for out-of-range requests. The required config keys are pinned (`dim_model`, `nheads`, `nlayers`, `n_aux`, `strict_load`, `use_dev_abs`) so a mis-specified checkpoint config fails fast.

Sources: [gene_embedding.py](/brainbeacon/pipeline/gene_embedding.py#L37-L84), [gene_embedding.py](/brainbeacon/pipeline/gene_embedding.py#L88-L151), [gene_embedding.py](/brainbeacon/pipeline/gene_embedding.py#L154-L200), [gene_embedding.py](/brainbeacon/pipeline/gene_embedding.py#L28-L35)

> [!TIP]
> The `AUX_TOKEN_OFFSET = 20` constant mirrors the Stage1 token layout (20 auxiliary slots before real gene tokens). Gene-level results therefore index gene tokens with an explicit offset rather than assuming position 0 is the first gene — keep this in mind if you align gene-embedding rows against token files yourself.

### Gene-Level Output Schema

The result archive carries a fixed key set (`RESULT_COMMON_NPZ_KEYS`): `gene_names`, `original_gene_indices`, `gene_token_ids`, `labels`, `cell_counts`, `gene_counts`, `gene_coverage`, and `valid_mask`. The coverage fields record how many cells expressed each gene and how often each gene token appeared, which is what makes population-level attention statistics (`population` vs. `coobserved` averaging) reproducible across runs. Legacy token bundles from before this schema can be admitted with `allow_unverified_legacy_tokens=True` — otherwise unverified tokens are rejected.

Sources: [gene_embedding.py](/brainbeacon/pipeline/gene_embedding.py#L55-L84), [gene_embedding.py](/brainbeacon/pipeline/gene_embedding.py#L154-L200)

## Configuration Reference for Embedding Extraction

The keys below control exactly what `run_stage1_pipeline` and friends compute at inference time. All are read through `.get()` with defaults, so an omitted key never crashes an inference run.

| Key | Default | Effect |
|---|---|---|
| `emb_layer` | `"last"` | Encoder layer whose output feeds pooling (`"input"`, `"last"`, or int) |
| `pool_skip_tokens` | `2` | Leading auxiliary positions excluded from pooling |
| `weight_mode` | `"expression"` | Pooling scheme: `expression`, `none`, `linear`, `expdecay`, `softmax` |
| `cd_weight` | `0.02` | Cell-density weight in expression mode (forced to `0.0` when `use_cell_density=False`) |
| `expr_mode` | `None` | Set to `"log1pnorm"` for log-scaled expression weights |
| `weight_decay` / `temperature` | `0.998` / `300` | Rank-decay and softmax sharpness for rank-based modes |
| `strict_load` | `False` | Checkpoint load strictness (shape mismatches skipped with warnings otherwise) |
| `homo_mean_targets` / `comp_center` / `comp_mean_bias` | empty | Post-load embedding-table transforms (see above) |
| `use_hvg` / `n_hvg` / `use_dev_abs` / `hvg_log1p` | `True` / `5000` / `True` / `False` | Tokenization-time feature switches forwarded by the pipeline |
| `force_tokenize` | `True` | Clear and rebuild `tokens-*` bundles even if present |

Sources: [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L25-L93), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L734-L758), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1003-L1075), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1300-L1315)

> [!TIP]
> The two modes disagree deliberately on order checking: memory mode *reorders* embeddings to `obs_names` (safe for notebooks where shuffle/ slicing may have occurred), while disk mode *fails fast* on any mismatch — so a silent cell misalignment in disk mode is impossible by construction.

## Output Contracts and Downstream Handoff

Both pipelines converge on the same downstream contract: a `numpy` array of shape `(n_cells, dim_model)` in `adata.obsm["bb_emb"]`, optionally mirrored as a compressed `.npz` with an `embeddings` key. Before Stage2 consumption, `apply_stage2_input_mode` can optionally post-process these vectors (`center`, `l2`, or `center_l2`) while preserving the originals in `obsm["bb_emb_raw"]` — and when spatial coordinates are absent or the data is snRNA-seq, `run_stage2_pipeline` automatically disables spatial patch sampling. From here, the natural continuations are label transfer ([Cell Label Transfer Methods](15-cell-label-transfer-methods), [Cross-Species Annotation Workflows](16-cross-species-annotation-workflows)), virtual perturbation ([Virtual Gene Perturbation: KO and OE](17-virtual-gene-perturbation-ko-and-oe)), and the composite Stage1→Stage2 orchestrator (`run_brainbeacon_pipeline`), which chains both stages per dataset — the documented public API for this module is registered in the docs autosummary alongside it.

Sources: [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1106-L1117), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1415-L1499), [cell_embedding.py](/brainbeacon/pipeline/cell_embedding.py#L1986-L2007), [cell_embedding.md](/docs/api/cell_embedding.md#L1-L11)

## Where to Go Next

For deeper study of what happens inside the pooled vector, continue with [Pooling and Readout Strategies](14-pooling-and-readout-strategies), which expands the weighting schemes summarized above. If you arrived here from the Stage 2 pages ([Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling)), the Stage2 half of `run_brainbeacon_pipeline` is detailed in [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives). To see these pipelines applied end-to-end, the [Tutorial Notebooks Guide](4-tutorial-notebooks-guide) maps notebooks such as `02_cell_embeddings.ipynb` to the downstream application pages, and the [Configuration System Reference](19-configuration-system-reference) explains how the `config_train` dicts consumed by these functions are assembled from the stage config files.