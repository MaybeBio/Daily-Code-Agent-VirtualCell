

The Tokenization Pipeline is the entry gate to Stage 1 (intra-cell) modeling in BrainBeacon: it converts an `AnnData` gene-expression matrix into fixed-length, multi-channel integer token sequences that the BBCellFormer stack can consume. The entire pipeline lives in `brainbeacon/tokenizer.py` (~1,662 lines), with its vocabulary constants and behavioral flags defined in `brainbeacon/configs/config.py` and `brainbeacon/configs/stage1_config.py`. This page explains the token ID space, the five logical processing stages, the two execution modes (disk-based vs in-memory), and the exact output contract. The mathematical detail of the spatial features and the masking strategy are covered by their dedicated pages and only summarized here.

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L890-L897), [tokenizer.py](brainbeacon/tokenizer.py#L1088-L1132)

## Pipeline at a Glance

Tokenization is best understood as five sequential stages — preprocessing, vocabulary alignment, spatial context computation, core value tokenization, and output assembly — with two branch points (assay type and execution mode) that change behavior but not the core mechanics. Both entry points, `tokenization_h5ad` (disk) and `tokenize_adata_in_memory` (memory), share the same core functions (`standardize_adata_obs`, `tokenize_data`), so the token semantics are identical regardless of mode. The flowchart below names the actual functions you will meet in the source file; each stage is unpacked in the sections that follow.

```mermaid
flowchart TD
    A["AnnData input<br/>(raw counts, spatial coords, obs metadata)"] --> B["Assay normalization<br/>normalize_assay_name"]
    B --> C{"Assay = snRNA?"}
    C -- "yes" --> D["Disable density token,<br/>gene-niche bins, imputation"]
    C -- "no" --> E["Optional spatial imputation<br/>(STEREO only)"]
    D --> F["QC filters<br/>min_genes / min_cells"]
    E --> F
    F --> G["HVG selection<br/>seurat_v3 flavor"]
    G --> H{"var.index are<br/>Ensembl IDs?"}
    H -- "no" --> H2["ensure_ensembl_ids<br/>local CSV → BioMart → MyGene.info"]
    H2 --> I
    H -- "yes" --> I["Align to gene_dict.h5ad<br/>intersect + reorder + drop zero-mean genes"]
    I --> J["standardize_adata_obs<br/>density token + integer species/assay IDs"]
    J --> K{"gene_niche enabled?"}
    K -- "yes" --> L["Deviation bins<br/>compute_deviation_bin_rapid(_v2)"]
    K -- "no" --> M["deviation_bin = all zeros"]
    L --> N["Core tokenization<br/>tokenize_data → _sub_tokenize_data"]
    M --> N
    N --> O["Prefix tokens<br/>_prepend_prefix_tokens: density → assay → species"]
    O --> P["Disk path: tokens parquet → .job bundles<br/>masking applied at bundle write"]
    O --> Q["In-memory path: 7-key NumPy dict<br/>no masking, padding + attention mask"]
```

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L890-L1068), [tokenizer.py](brainbeacon/tokenizer.py#L1070-L1295)

## Token Vocabulary: The ID Space

BrainBeacon uses a **single shared integer ID space** for cell-level metadata tokens and gene tokens, which keeps the model's embedding tables compact and lets a sequence mix categorical and expression content. Gene token IDs are produced by adding the `AUX_TOKEN` offset (20) to the per-gene `gene_id` stored in `gene_dict.h5ad` — so IDs 0–19 are reserved for padding and auxiliary information. Three embedding-table sizes are configured from this space: `n_tokens = 92076` (gene vocabulary), `n_connect_comp = 46714` (homology groups), and `n_rna_type = 33` (gene types).

| Token range | Family | Assigned values | Where defined |
|---|---|---|---|
| 0 | Empty / masked slot | Overwritten by the masking pipeline or converted to padding downstream | [tokenizer.py](brainbeacon/tokenizer.py#L1407-L1431) |
| 1 | Padding token | `PADDING_TOKEN = 1` | [tokenizer.py](brainbeacon/tokenizer.py#L1133) |
| 3–6 | Species: human, mouse, macaque, marmoset | `species_dict` | [config.py](brainbeacon/configs/config.py#L1-L6) |
| 7–12 | Assay: MERFISH, Xenium, STARmap, SlideSeqV2, STEREO, snRNA | `technology_dict` | [config.py](brainbeacon/configs/config.py#L8-L23) |
| 15–19 | Cell-density bins 0–4 | `cell_density_bin_dict` | [config.py](brainbeacon/configs/config.py#L24-L30) |
| ≥ 20 | Gene tokens | `gene_id + AUX_TOKEN (20)` | [tokenizer.py](brainbeacon/tokenizer.py#L743) |

When the density token is disabled (e.g., non-spatial assays), the pipeline substitutes a fixed `DUMMY_DENSITY_TOKEN` equal to bin 2 (17) so that the sequence layout stays aligned across cells. The final assembled sequence therefore reads as a prefix of metadata tokens followed by a gene body sorted by expression — schematically:

```mermaid
flowchart LR
    subgraph Prefix["Cell-level prefix (metadata tokens)"]
        direction LR
        D["density token<br/>15–19"] --> AS["assay token<br/>7–12"] --> SP["species token<br/>3–6"]
    end
    subgraph Body["Gene body — up to MAX_LENGTH = 1000 gene slots"]
        direction LR
        G1["gene token ≥ 20<br/>(highest expression)"] --> G2["gene token ≥ 20"] --> G3["gene token ≥ 20"] --> GE["gene token ≥ 20<br/>(…or zero padding)"]
    end
    Prefix --> Body
```

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L702-L758), [tokenizer.py](brainbeacon/tokenizer.py#L1326-L1372), [tokenizer.py](brainbeacon/tokenizer.py#L35), [stage1_config.py](brainbeacon/configs/stage1_config.py#L1-L36), [config.py](brainbeacon/configs/config.py#L1-L32)

## Entry Points and Execution Modes

Three public functions expose the pipeline, and choosing between them determines where artifacts land and whether masking is applied. Both main entry points accept the same core arguments (`adata`, `gene_dict_path`, `species`, `assay`), but their defaults differ subtly — note that `use_dev_abs` defaults to `True` in the disk path and `False` in the in-memory path, and HVG counts default to 2000 vs 1000 respectively.

| Function | Input | Output | Masking | Prefix tokens | Typical use |
|---|---|---|---|---|---|
| `tokenization_h5ad` | AnnData + `gene_dict_path` | `tokens-XXXX` parquet directories → batched `.job` bundles | Applied at bundle-write time (`masking_p`) | Prepended inside `_write_job_bundle` | Pretraining corpus preparation |
| `tokenize_adata_in_memory` | AnnData + `gene_dict_path` | Dict of NumPy arrays (7 keys) | None — 0→padding(1) + `attention_mask` only | Prepended directly | Inference / embedding extraction |
| `process_parquet` | Token parquet file | Batched `.job` files | Via `_write_job_bundle` | Via `_write_job_bundle` | Offline corpus conversion |

The in-memory path is explicitly labeled as the inference route: its comment states *"Inference path: no masking, only convert 0 → padding token and build attention mask"* — padded slots get token 1 and `attention_mask` is `True` exactly at those positions. The disk path processes cells in 10,000-cell chunks, writes one parquet directory per chunk, and the bundle writer converts each parquet into per-channel `.job` files sized to `batch_size`.

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L890-L893), [tokenizer.py](brainbeacon/tokenizer.py#L1070-L1086), [tokenizer.py](brainbeacon/tokenizer.py#L1265-L1280), [tokenizer.py](brainbeacon/tokenizer.py#L997-L1001), [tokenizer.py](brainbeacon/tokenizer.py#L1590-L1636)

## Stage 1: Assay Normalization, QC, and HVG Selection

Everything begins with **assay canonicalization**: `normalize_assay_name` strips case, hyphens, underscores and spaces, then resolves free-form labels through `assay_alias_map` (e.g., `slideseq → slideseqv2`, `stereoseq → stereo`, `scrna → snrna`). The normalized assay drives three downstream behaviors. First, snRNA-seq is a non-spatial special case: `cell_density`, `gene_niche`, and `spatial_imputation` are force-disabled, and `x`/`y` coordinates are filled with zeros. Second, STEREO data may optionally pass through `spatial_expression_imputation`, a KNN-weighted blend of expression-PCA similarity and spatial proximity (50 neighbors by default). Third, QC applies `sc.pp.filter_cells` / `sc.pp.filter_genes` with `min_genes=3` / `min_cells=3` defaults.

HVG selection runs on a **temporary copy** that is normalized to 10,000 counts per cell, using the `seurat_v3` flavor with `n_top_genes = n_hvg`; the original `adata` is then subset to the selected genes so raw counts are preserved for tokenization. A legacy `hvg_log1p` flag exists in the in-memory path for older datasets.

| Parameter | Default (disk path) | Default (in-memory path) | Role |
|---|---|---|---|
| `n_hvg` | 2000 | 1000 | Number of highly variable genes |
| `min_genes` / `min_cells` | 3 / 3 | 3 / 3 | QC thresholds |
| `use_hvg` | True | True | Enable HVG subsetting |
| `cell_density` | True | True | Density token computation |
| `gene_niche` | True | True | Deviation-bin computation |
| `spatial_imputation` | False | False | STEREO expression imputation |
| `use_mean_norm` | True | True | Per-assay mean normalization |
| `radius_map` | — | `"pretrain"` | Density radius map selection |
| `use_dev_abs` | True | False | Absolute-deviation mode |

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L160-L175), [tokenizer.py](brainbeacon/tokenizer.py#L62-L83), [tokenizer.py](brainbeacon/tokenizer.py#L904-L927), [tokenizer.py](brainbeacon/tokenizer.py#L1140-L1162), [tokenizer.py](brainbeacon/tokenizer.py#L276-L367)

## Stage 2: Gene Dictionary Alignment and Mean Normalization

The pipeline enforces a hard **Ensembl ID contract**: unless every `adata.var.index` entry starts with `"ENS"`, tokenization raises a `ValueError`. The companion helper `ensure_ensembl_ids` performs symbol→Ensembl conversion with a three-tier fallback — local CSV under `prior_knowledge/id_mapping/`, then BioMart, then MyGene.info — so the check can be satisfied offline or online.

Alignment then proceeds against `gene_dict.h5ad` (shipped under `prior_knowledge/`). The loader `load_gene_dict_and_mean` validates required `var` columns (`gene_id`, `homo_connect_id`, `gene_type_id`) and extracts a **per-assay mean-expression vector** selected via `mean_var_column_by_assay` (e.g., `mean_merfish`, `mean_xenium`, `mean_stereo`; snRNA maps to `mean_stereo`). Setting `use_mean_norm=False` short-circuits this and substitutes a vector of ones. The alignment function `align_adata_and_mean_matrix` performs three operations: it intersects `adata` genes with the dictionary, reorders both the expression matrix and the mean vector into dictionary order, and **silently drops any gene whose mean vector contains zero** — a guard that prevents divide-by-zero in the mean normalization of Stage 4.

Finally, `standardize_adata_obs` standardizes the observation frame: it fills default `slice`/`region`/`brain_region` columns, derives `x`/`y` from `obsm["spatial"]` (zeros for snRNA), computes the density token (next section), prunes all unlisted `obs` columns, and stamps each cell with its integer species and assay tokens from `species_dict` / `technology_dict`.

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L956-L961), [tokenizer.py](brainbeacon/tokenizer.py#L369-L440), [tokenizer.py](brainbeacon/tokenizer.py#L202-L246), [tokenizer.py](brainbeacon/tokenizer.py#L443-L487), [tokenizer.py](brainbeacon/tokenizer.py#L806-L887)

## Stage 3: Spatial Context Tokens (Density and Deviation)

Two spatial signals are computed *before* core tokenization and travel with each cell. The **density token** summarizes local cell crowding: coordinates are first converted to micrometers via `convert_spatial_to_um` (with MERFISH resolution auto-estimated from nearest-neighbor distances against an expected 20 μm spacing), then a `BallTree` counts neighbors within a platform-specific radius per slice, and the log-transformed counts are min-max binned into 5 bins mapped to tokens 15–19. Two radius maps exist — `platform_radius_map` (`"pretrain"`) and `platform_radius_map_recommended` (`"recommended"`) — selected by the `radius_map` argument.

The **deviation bins** (gene-niche channel) capture how much each gene's expression departs from the local neighborhood. Cells are grouped by `slice_brain_area` (built from `brain_region` + `brain_region_main`, which are set to `slice` + `slice` in absolute-deviation mode, or `slice` + `cell_label` otherwise), a KNN graph with `n_neighbors=50` is built in physical space, and deviation is computed as the difference between each cell and its neighborhood mean (absolute value in the `v2` variant), then quantile-binned **per gene** into 5 bins; positions where both cell and neighborhood are effectively zero receive bin 0 ("no signal"). The full mathematical treatment, platform resolution constants, and radius recommendations are covered in the dedicated spatial-features page — the tokenization pipeline's responsibility is limited to computing and carrying these two channels.

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L249-L273), [tokenizer.py](brainbeacon/tokenizer.py#L587-L699), [tokenizer.py](brainbeacon/tokenizer.py#L847-L875), [tokenizer.py](brainbeacon/tokenizer.py#L966-L995)

## Stage 4: Core Value Tokenization

This is the heart of the pipeline. `tokenize_data` applies three value transforms before any ID assignment: `np.nan_to_num` fills missing values with zeros, `sf_normalize` scales each cell to 10,000 total counts, and the result is **divided elementwise by the per-assay mean vector** (`out = x / mean_matrix`). Only then does the numba-JIT-compiled `_sub_tokenize_data` operate per cell:

1. Select the non-zero genes (empty cells are skipped, producing all-zero rows).
2. **Sort genes in descending order of mean-normalized expression.**
3. Truncate to `max_seq_len = MAX_LENGTH = 1000` gene slots.
4. Emit five aligned channels in the same sorted order, into fixed-length zero-padded arrays.

```mermaid
flowchart TD
    A["Raw cell expression<br/>(sparse or dense row)"] --> B["np.nan_to_num<br/>fill NaN with 0"]
    B --> C["sf_normalize<br/>scale row to 10,000 total counts"]
    C --> D["Mean-normalize<br/>out = x / per-assay mean_matrix"]
    D --> E["Select non-zero genes"]
    E --> F["Sort descending by<br/>mean-normalized expression"]
    F --> G["Truncate to MAX_LENGTH = 1000<br/>gene slots"]
    G --> H["Emit 5 aligned channels<br/>(gene IDs, homology, RNA type,<br/>deviation bins, expression)"]
```

The five channels are the pipeline's core output. Note that the first three are integer *token* streams derived from dictionary lookups, while the deviation channel is already binned upstream and the expression channel preserves float magnitudes that integer IDs alone would discard.

| Channel | In-memory key | Content | Dtype |
|---|---|---|---|
| Gene token stream | `real_indices` | `gene_id + AUX_TOKEN(20)`; 0 → padding (1) | int32 |
| Homology channel | `connect_comp` | `homo_connect_id + 1` (0 reserved) | int32 |
| Gene-type channel | `rna_type` | `gene_type_id + 1` (0 reserved) | int32 |
| Deviation channel | `neighbor_gene_dist` | 0 = no signal, 1–5 = quantile bins | int32 |
| Expression channel | `exp` | Mean-normalized expression, same sort order | float32 |

> [!TIP]
> The gene-body ranking is computed on **mean-normalized** expression, not raw counts. Because the divisor is a per-assay corpus mean (`mean_merfish`, `mean_xenium`, …), the same cell can fill a different top-1000 gene set under different assay contexts — this is deliberate cross-assay calibration, not a bug.

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L761-L786), [tokenizer.py](brainbeacon/tokenizer.py#L702-L758), [tokenizer.py](brainbeacon/tokenizer.py#L100-L117)

## Stage 5: Prefix Tokens and Output Assembly

`_prepend_prefix_tokens` finishes sequence assembly. Each channel is first trimmed to `single_context_length` (set equal to `context_length = 1000` at module load), then cell-level tokens are concatenated at position 0 in a fixed order — **density token first, then assay token, then species token** — each gated by its config flag (`species = True`, `assay = True` in `stage1_config`). The auxiliary channels receive zeros at prefix positions so that feature lookups never misattribute metadata slots to genes.

The two execution modes then diverge in output assembly. The disk path writes per-batch parquet directories (`tokens-XXXX`) with the column contract `X`, `X_connect_comp`, `X_rna_type`, `X_deviation_bin`, `X_exp` plus obs columns; `_write_job_bundle` (called directly by `tokenization_h5ad` or later by `process_parquet`) prepends prefixes, applies masking, and dumps ten per-channel `.job` files (`masked_indices`, `mask`, `real_indices`, `attention_mask`, `connect_comp`, `rna_type`, `cell_raw_index`, `cell_labels`, `neighbor_gene_distribution`, `exp`), each pre-batched to `batch_size`. The in-memory path skips masking entirely and returns a seven-key dictionary. Masking itself is BERT-style: real gene tokens (ID ≥ `n_aux`) are kept with probability `1 − p`, and masked slots are replaced 10% of the time with a random gene token and 10% of the time with the original token; feature channels are kept consistent through gene-token→feature **lookup tables** built by `_build_global_feature_lookups`. The masking design is detailed on the pretraining-dataset page.

> [!TIP]
> Masking is **baked into artifacts at bundle-write time** — `_write_job_bundle` calls `_mask_indices_numpy` with `stage1_config["masking_p"]` — while `tokenize_adata_in_memory` never masks. Changing the mask rate therefore requires regenerating bundles from the stored parquet files; it cannot be adjusted at training time.

| Returned key (in-memory path) | Meaning |
|---|---|
| `real_indices` | Gene tokens + prefix tokens, padding = 1 |
| `attention_mask` | `True` at padded slots |
| `connect_comp` | Homology-group tokens aligned to the gene body |
| `rna_type` | Gene-type tokens aligned to the gene body |
| `neighbor_gene_dist` | Deviation bins aligned to the gene body |
| `exp` | Mean-normalized expression aligned to the gene body |
| `cell_raw_index` | Original `obs` index for traceability |

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L1326-L1372), [tokenizer.py](brainbeacon/tokenizer.py#L1457-L1543), [tokenizer.py](brainbeacon/tokenizer.py#L1622-L1636), [tokenizer.py](brainbeacon/tokenizer.py#L1265-L1295), [tokenizer.py](brainbeacon/tokenizer.py#L1385-L1398), [tokenizer.py](brainbeacon/tokenizer.py#L1407-L1431)

## Key Configuration Reference

The tokenization behavior is controlled by constants spread across two config modules. The table below consolidates every parameter that changes pipeline output; note that `masking_p` is currently set to `0.0`, meaning pretraining bundles are written with unmasked gene streams.

| Parameter | Value | Effect |
|---|---|---|
| `MAX_LENGTH` / `context_length` | 1000 | Gene-body window size per cell |
| `AUX_TOKEN` / `n_aux` | 20 | Offset separating auxiliary IDs from gene tokens |
| `n_tokens` | 92076 | Gene vocabulary size (embedding table rows) |
| `n_connect_comp` | 46714 | Homology-group vocabulary size |
| `n_rna_type` | 33 | Gene-type vocabulary size |
| `masking_p` | 0.0 | BERT-style mask rate applied at bundle write |
| `species` / `assay` | True / True | Enable species and assay prefix tokens |
| `use_cell_density` / `use_gene_deviation` | True / True | Enable spatial token channels |
| `radius_map` | `"pretrain"` | Which platform radius map the density token uses |
| `use_mean_norm` | True | Per-assay mean normalization before tokenization |

Sources: [config.py](brainbeacon/configs/config.py#L1-L32), [stage1_config.py](brainbeacon/configs/stage1_config.py#L1-L66), [tokenizer.py](brainbeacon/tokenizer.py#L853-L864)

## Implementation Notes

Several behaviors are easy to misread when integrating with this pipeline. The **padding semantics** are two-layered: tokenization emits 0 for unfilled slots, and the downstream conversion maps 0 → 1 (`PADDING_TOKEN`) with `attention_mask` marked `True` at those positions — so a raw 0 in an artifact means "slot to be resolved", while 1 always means padding. The **zero-mean gene drop** in `align_adata_and_mean_matrix` is silent (unless `fill_miss_mean=True`, which falls back to an all-ones mean), so gene counts can shrink during alignment without an error. Chunking is fixed at 10,000 cells for both paths, which bounds peak memory during batch tokenization. Finally, watch the naming: the deviation channel is stored in `obsm["deviation_bin"]` internally but surfaces as `neighbor_gene_distribution` in `.job` artifacts and `X_deviation_bin` in parquet — while `compute_deviation_bin_rapid_v2` also uses `obsm["neighbor_gene_distribution"]` for the raw neighborhood-expression matrix when `store_neighbor_gene_distribution=True`. These are related but distinct quantities.

| # | Behavior | Where |
|---|---|---|
| 1 | Ensembl IDs hard-enforced; run `ensure_ensembl_ids` first | [tokenizer.py](brainbeacon/tokenizer.py#L956-L961) |
| 2 | Zero-mean genes silently removed during alignment | [tokenizer.py](brainbeacon/tokenizer.py#L476-L485) |
| 3 | All-zero cells produce padded rows (skipped inside the JIT kernel) | [tokenizer.py](brainbeacon/tokenizer.py#L728-L730) |
| 4 | snRNA disables all spatial tokens; `x`/`y` zero-filled | [tokenizer.py](brainbeacon/tokenizer.py#L904-L907) |
| 5 | 0 → 1 padding conversion; `attention_mask` True at pads | [tokenizer.py](brainbeacon/tokenizer.py#L1275-L1277) |
| 6 | 10,000-cell chunking in both execution paths | [tokenizer.py](brainbeacon/tokenizer.py#L997-L1001) |

Sources: [tokenizer.py](brainbeacon/tokenizer.py#L1133), [tokenizer.py](brainbeacon/tokenizer.py#L1407-L1431), [tokenizer.py](brainbeacon/tokenizer.py#L1538-L1542)

## Where to Go Next

With the token contract established, the natural progression through the Deep Dive catalog is: the mathematical detail of the two spatial channels in [Spatial Token Features: Density and Deviation](7-spatial-token-features-density-and-deviation), the contents of `gene_dict.h5ad` — homology groups, gene types, and ESM2 embeddings — in [Prior Knowledge: Homology and ESM2 Embeddings](8-prior-knowledge-homology-and-esm2-embeddings), and how the tokenized bundles are consumed during pretraining in [Pretraining Dataset and Masking Strategy](9-pretraining-dataset-and-masking-strategy). For the model side of the boundary, continue to [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers); for hands-on setup before running the pipeline, see [Pretrained Weights and Data Setup](3-pretrained-weights-and-data-setup).