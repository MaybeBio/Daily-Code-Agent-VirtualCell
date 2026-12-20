

BrainBeacon decomposes spatial transcriptomics modeling into two cooperating Transformers: a **Stage 1 intra-cell model** that learns gene-level dependencies inside a single cell, and a **Stage 2 inter-cell model** that propagates information across spatially adjacent cells in a tissue section. This page establishes the architectural vocabulary, the data flow between stages, and the exact code surfaces you will encounter in the Deep Dive chapters. All claims here are traced to the repository, so you can treat this page as the verified map for the chapters that follow.

![BrainBeacon dual-stage architecture overview](https://github.com/ChengmingZhang-CAS/BrainBeacon/blob/main/docs/_static/overview.png?raw=true)

*The official overview figure: pretraining corpus (BrainST-144M), tokenization, dual-stage architecture, and downstream applications.*

Sources: [README.md](README.md#L11-L22), [docs/_static/overview.png](docs/_static/overview.png)

## Why Two Transformers?

The design follows a granularity argument. Genes within one cell exhibit *transcriptional* structure (ranked expression, homology families, RNA types), while cells within a tissue exhibit *spatial* structure (neighborhoods, niches, layers). A single Transformer over "genes × cells" would be quadratic in both; BrainBeacon instead factorizes the problem — one Transformer compresses each cell into a fixed embedding, and a second Transformer reasons over those embeddings arranged in spatial patches. Stage 1 is trained on the BrainST-144M cross-species corpus (human, mouse, macaque, marmoset across MERFISH, STARmap, SlideseqV2, Xenium), then its cell embeddings feed Stage 2.

```mermaid
flowchart LR
    subgraph CELL["One cell"]
        G["Genes"] -->|"ranked expression"| T["Gene tokens (≤1000)"]
        S["Local neighborhood"] --> D["Density token + deviation bins"]
    end
    T --> ST1
    D --> ST1
    subgraph ST1["Stage 1: intra-cell"]
        E["Cell embedding (bb_emb)"]
    end
    E -->|"per-cell features"| ST2
    RAW["Raw expression counts"] -.->|"reconstruction target"| ST2
    subgraph ST2["Stage 2: inter-cell"]
        P["Spatial patch of cells"]
    end
```

Sources: [README.md](README.md#L11-L22), [brainbeacon/configs/stage1_config.py](brainbeacon/configs/stage1_config.py#L67-L88)

## Stage 1 — Intra-Cell Transformer (BrainBeacon)

Stage 1 lives in `brainbeacon/brain_beacon.py` as the `BrainBeacon` module. Each cell is serialized into at most 1000 tokens (`context_length: 1000`) drawn from a vocabulary of 92,076 gene IDs, 46,714 homology (connectivity-component) groups, 33 RNA types, and 20 auxiliary tokens; a density token is inserted at a fixed position (`density_token_idx=2`) to carry local cell-density bins computed with platform-specific radii (e.g., Xenium 10, MERFISH 150). The `GeneEmbedding` block sums three lookups — gene ID, homology group, RNA type — and `encode()` additionally adds a projected ESM2 protein embedding (5120 → 1024), a gene-deviation embedding from a 6-bin neighbor projection, and a learnable positional embedding over the expression rank.

Sources: [brainbeacon/brain_beacon.py](brainbeacon/brain_beacon.py#L240-L307), [brainbeacon/brain_beacon.py](brainbeacon/brain_beacon.py#L489-L518), [brainbeacon/configs/stage1_config.py](brainbeacon/configs/stage1_config.py#L2-L23), [brainbeacon/tokenizer.py](brainbeacon/tokenizer.py#L35-L61)

The backbone is a standard `nn.TransformerEncoder` — 16 layers, model dimension 1024, 16 heads, feedforward 1024 — followed by a linear classifier head over `n_tokens + n_aux`. Training is **masked gene prediction**: the streaming `PretrainJoblibDataset` yields pre-tokenized shards (`masked_indices`, `mask`, `real_indices`, homology/RNA-type IDs, deviation distributions), the deviation input is neutralized at masked (MGP target) positions, predictions are zeroed at padding, and cross-entropy is applied only where `mask == 0`. The released checkpoint for this stage is `stage1_fix_step_800000.pt`. The `encode()` method also accepts an `output_layer` selector (`'last'`, `'input'`, or an encoder-layer index, mirroring `emb_layer` in the config), which is how downstream consumers choose the readout for cell embeddings.

Sources: [brainbeacon/brain_beacon.py](brainbeacon/brain_beacon.py#L44-L125), [brainbeacon/brain_beacon.py](brainbeacon/brain_beacon.py#L294-L303), [brainbeacon/brain_beacon.py](brainbeacon/brain_beacon.py#L533-L628), [brainbeacon/configs/stage1_config.py](brainbeacon/configs/stage1_config.py#L48-L64), [README.md](README.md#L62-L77)

## Stage 2 — Inter-Cell Transformer (OmicsFormer)

Stage 2 is `OmicsFormer` in `brainbeacon/bbcellformer/model/cellformer.py`, explicitly adapted from CellPLM and assembled from five swappable parts: an `OmicsEmbeddingLayer` (gene-embedding table, coordinate-based PE, covariate injection), a mask builder, an encoder via `setup_encoder`, a `LatentModel`, and a decoder plus `Objectives`. The shipped configuration (`stage2_config`) selects the **flowformer** encoder (4 layers, hidden 1024), a **VAE** latent (λ = 5.0, latent dim 512), and an **NB-MLP decoder** with a negative-binomial objective over 19,374 output genes.

Sources: [brainbeacon/bbcellformer/model/cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L18-L95), [brainbeacon/configs/stage2_config.py](brainbeacon/configs/stage2_config.py#L1-L30)

Inter-cell learning is supervised through **hidden spatial masking**. With `mask_type: 'hidden'`, the forward pass projects Stage 1's `bb_emb` to the encoder width, injects sinusoidal positional encodings computed from cell coordinates (`use_hidden_pe`, `pe_type: 'sin'`), and only then applies the mask: `mask_node_rate: 0.75` hides 75% of cells, `mask_feature_rate: 0.25` perturbs features, and `drop_node_rate: 0.3` randomly prunes nodes for regularization. Because slides routinely exceed memory limits, sampling is *spatial*: `build_spatial_patch_mask` draws random center cells, retrieves their k-nearest spatial neighbors (`knn_k: 10`), fills a batch of up to `max_batch_size: 2000` cells, and marks centers with `input_mask = 1` so the reconstruction loss is computed on centers while neighbors serve purely as context (`center_ratio: 0.5`; evaluation uses `eval_knn_k: 5`). The released Stage 2 checkpoint is `stage2_ep280_200.pt`.

Sources: [brainbeacon/bbcellformer/model/cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L131-L171), [brainbeacon/bbcellformer/utils/mask.py](brainbeacon/bbcellformer/utils/mask.py#L114-L198), [brainbeacon/bbcellformer/utils/mask.py](brainbeacon/bbcellformer/utils/mask.py#L201-L269), [brainbeacon/configs/stage2_config.py](brainbeacon/configs/stage2_config.py#L15-L56), [README.md](README.md#L62-L77)

## The bb_emb Bridge: Coupling, Not Composition

The two stages are **tightly coupled at the feature level**. In hidden-mask mode, `OmicsFormer.__init__` disables its own gene-embedding table (`self.embedder.feat_enc.bb_gene_emb = None`), meaning Stage 2's encoder input *is* Stage 1's cell embedding — the raw-expression branch (`stage2_input_mode: 'raw'`) contributes the reconstruction target, not the encoder input. A legacy `'input'` mask path still exists in `forward()`, blending encoder output with `bb_emb` at a fixed `bb_weight = 0.5`, which is useful to know when reading older configs or the CellPLM lineage.

> [!TIP]
> When swapping checkpoints, treat the pair as atomic: Stage 2's encoder consumes Stage 1's embedding geometry (1024-dim `bb_emb` projected via `linear_bb`), so a mismatched Stage 1 checkpoint silently degrades inter-cell learning rather than crashing.

Sources: [brainbeacon/bbcellformer/model/cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L31-L47), [brainbeacon/bbcellformer/model/cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L131-L171), [brainbeacon/configs/stage2_config.py](brainbeacon/configs/stage2_config.py#L45-L46)

## End-to-End Data Flow

The following diagram consolidates the verified control flow from tokenized input to Stage 2 reconstruction. Note that Stage 2's latent pathway is layered: encoder output passes through `PreLatentNorm`, then the VAE layer produces both the latent cell state and a KL-style latent loss that is added to the decoder's negative-binomial loss (`loss = latent_loss + objective(out, x)`).

```mermaid
flowchart TB
    subgraph S1["Stage 1 — BrainBeacon (intra-cell)"]
        TOK["Tokenized cell<br/>gene IDs · homology · RNA type<br/>≤1000 tokens + density token"] --> EMB["Embedding sum:<br/>gene + homo + rna<br/>+ ESM2 (5120→1024)<br/>+ deviation + rank PE"]
        EMB --> ENC1["TransformerEncoder<br/>16L · d1024 · 16 heads"]
        ENC1 --> HEAD["MLP head → vocab<br/>masked gene CE loss"]
        ENC1 --> POOL["bb_emb readout<br/>layer-selectable"]
    end
    subgraph S2["Stage 2 — OmicsFormer (inter-cell)"]
        IN["bb_emb → linear → sin PE → LayerNorm"]
        IN --> HM["HiddenMaskBuilder<br/>spatial patch: kNN k=10<br/>75% cells hidden · ≤2000 cells"]
        HM --> ENC2["Flowformer<br/>4L · d1024"]
        ENC2 --> VAE["PreLatentNorm → VAE<br/>z = 512"]
        VAE --> DEC["NB-MLP decoder<br/>2L → 19,374 genes"]
        DEC --> LOSS["NB recon loss<br/>+ latent loss · centers only"]
    end
    POOL --> IN
    XSEQ["Raw expression x_seq"] -.-> LOSS
```

Sources: [brainbeacon/brain_beacon.py](brainbeacon/brain_beacon.py#L489-L530), [brainbeacon/bbcellformer/model/cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L131-L171), [brainbeacon/configs/stage2_config.py](brainbeacon/configs/stage2_config.py#L1-L30)

## Stage-by-Stage Comparison

The table condenses the two stages into their load-bearing differences — use it as a mental index before diving into per-stage chapters.

| Dimension | Stage 1 — Intra-Cell | Stage 2 — Inter-Cell |
|---|---|---|
| Implementation | `BrainBeacon` in `brainbeacon/brain_beacon.py` | `OmicsFormer` in `bbcellformer/model/cellformer.py` (CellPLM-derived) |
| Modeling scope | Genes within one cell | Cells within a spatial patch |
| Backbone | `nn.TransformerEncoder`, 16L, d=1024, 16 heads | Flowformer, 4L, d=1024 |
| Input features | Gene/homology/RNA-type IDs + ESM2 + deviation + rank PE | `bb_emb` (Stage 1) + sinusoidal coordinate PE |
| Context budget | 1,000 tokens per cell | 2,000 cells per batch (50,000-cell slide cap) |
| Objective | Masked gene prediction (cross-entropy) | NB reconstruction + VAE latent loss |
| Masking | Token-level (`masking_p`) | Node/feature-level, spatial patches (`mask_node_rate` 0.75, `knn_k` 10) |
| Checkpoint | `stage1_fix_step_800000.pt` | `stage2_ep280_200.pt` |

Sources: [brainbeacon/configs/stage1_config.py](brainbeacon/configs/stage1_config.py#L2-L64), [brainbeacon/configs/stage2_config.py](brainbeacon/configs/stage2_config.py#L1-L56), [brainbeacon/brain_beacon.py](brainbeacon/brain_beacon.py#L284-L303)

## Configuration Surfaces and Component Map

Both stages are configured through plain Python dicts — `stage1_config` and `stage2_config` — rather than the YAML/JSON files you may also notice in `configs/` (those serve inference examples and ablations). Key knobs are contrasted below, followed by a map from architectural concept to file so you can navigate the codebase without archaeology.

| Concept axis | `stage1_config` | `stage2_config` |
|---|---|---|
| Capacity | `dim_model` 1024, `nlayers` 16, `nheads` 16 | `enc_hid` 1024, `enc_layers` 4 |
| Positional signal | Learnable rank PE (`learnable_pe`) | `pe_type: 'sin'` over coordinates, `use_hidden_pe` |
| Prior knowledge | `use_esm_emb`, `use_homo_emb`, `use_rna_type_emb` (ESM2 dim 5120) | None (inherits via `bb_emb`) |
| Corruption strategy | `masking_p` on tokens | `mask_type: 'hidden'`, node/feature/drop rates, `mask_beta` |
| Regularization extras | Dropout 0.1 | `dae`, `batch_flip`, `lamda` 5.0 |
| Output | Classifier over `n_tokens + n_aux` | VAE 512 → NB-MLP → `out_dim` 19,374 |

| Component | Location | Role |
|---|---|---|
| `BrainBeacon`, `GeneEmbedding` | [brainbeacon/brain_beacon.py](brainbeacon/brain_beacon.py#L155-L530) | Stage 1 model and embedding sum |
| `PretrainJoblibDataset`, `train_one_epoch` | [brainbeacon/brain_beacon.py](brainbeacon/brain_beacon.py#L44-L628) | Stage 1 data streaming and MLM loop |
| `HierarchicalDistributedSampler` | [brainbeacon/sampler.py](brainbeacon/sampler.py#L7-L63) | Weighted label-balanced distributed sampling |
| `OmicsFormer` | [bbcellformer/model/cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L18-L181) | Stage 2 assembly and forward |
| `OmicsEmbeddingLayer` | [bbcellformer/embedder/omics_bb.py](brainbeacon/bbcellformer/embedder/omics_bb.py#L49-L96) | Expression/feature embedding + PE |
| Spatial masking | [bbcellformer/utils/mask.py](brainbeacon/bbcellformer/utils/mask.py#L201-L269) | Patch sampling, center `input_mask` |
| Embedding pipeline | [bbcellformer/pipeline/cell_embedding.py](brainbeacon/bbcellformer/pipeline/cell_embedding.py#L18-L94) | Zero-shot cell embedding inference |
| Tokenizer constants | [brainbeacon/tokenizer.py](brainbeacon/tokenizer.py#L25-L61) | Density radii, aux tokens, platform maps |

Sources: [brainbeacon/configs/stage1_config.py](brainbeacon/configs/stage1_config.py#L2-L64), [brainbeacon/configs/stage2_config.py](brainbeacon/configs/stage2_config.py#L1-L70)

## Where to Go Next

> [!TIP]
> Only center cells carry `input_mask = 1` in spatial patches — neighbors contribute context but no loss. If you later fine-tune, preserve this asymmetry or you will train the model to reconstruct cells it was never meant to see.

The natural reading order mirrors the data flow. For Stage 1 mechanics, continue with [Tokenization Pipeline](6-tokenization-pipeline), then the spatial signals in [Spatial Token Features: Density and Deviation](7-spatial-token-features-density-and-deviation) and [Prior Knowledge: Homology and ESM2 Embeddings](8-prior-knowledge-homology-and-esm2-embeddings), and the corpus details in [Pretraining Dataset and Masking Strategy](9-pretraining-dataset-and-masking-strategy). For Stage 2 mechanics, read [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers), [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives), and [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling). When you are ready to consume the models rather than train them, jump to [Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines) and [Pooling and Readout Strategies](14-pooling-and-readout-strategies).
