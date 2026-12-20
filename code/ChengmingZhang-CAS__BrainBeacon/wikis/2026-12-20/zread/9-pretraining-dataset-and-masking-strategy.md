

This page explains how BrainBeacon's Stage 1 molecular encoder is pretrained: the composition and storage format of the spatial transcriptomics corpus, the hierarchical sampling scheme that balances platform and species exposure, the schema of the pre-masked training shards, and the masked language modeling (MLM) objective that consumes them. All claims below are verified against `stage1_config.py`, `brain_beacon.py`, `sampler.py`, `configs/config.py`, and the masking utilities in `bbcellformer/utils/`. For upstream token mechanics, first read [Tokenization Pipeline](6-tokenization-pipeline) and [Spatial Token Features: Density and Deviation](7-spatial-token-features-density-and-deviation), since the fields loaded here are the direct outputs of that tokenizer.

Sources: [stage1_config.py](/brainbeacon/configs/stage1_config.py#L1-L66), [brain_beacon.py](/brainbeacon/brain_beacon.py#L14-L16)

## The Pretraining Corpus: 20 Spatial Transcriptomics Shards

The Stage 1 corpus is declared as a flat list of 20 data directories in `train_path`, spanning four species (human, mouse, macaque, marmoset) and multiple spatial assay technologies. Six directories carry explicit technology prefixes (`MERFISH_human`, `MERFISH_mouse`, `STARmap_mouse`, `SlideseqV2_mouse`, `Xenium_human`, `Xenium_mouse`), while the remaining fourteen use species/specimen naming (`human`, `macaque1_1`–`macaque1_4`, `macaque2`, `macaque3`, `marmoset_cortex_1`–`4`, `marmoset_sagittal_1`, `mouse1`, `mouse2`). The config simultaneously records `organ: "everything"`, `species: True`, and `assay: True`, signaling that species and assay conditioning is active during pretraining (the species/assay token scheme itself is covered in [Tokenization Pipeline](6-tokenization-pipeline)).

Sources: [stage1_config.py](/brainbeacon/configs/stage1_config.py#L31-L35), [stage1_config.py](/brainbeacon/configs/stage1_config.py#L68-L89)

| Directory | Species | Declared technology |
|---|---|---|
| `MERFISH_human`, `MERFISH_mouse` | human, mouse | MERFISH |
| `Xenium_human`, `Xenium_mouse` | human, mouse | Xenium |
| `STARmap_mouse` | mouse | STARmap |
| `SlideseqV2_mouse` | mouse | SlideSeqV2 |
| `human`, `mouse1`, `mouse2` | human, mouse | — (unprefixed) |
| `macaque1_1`–`macaque1_4`, `macaque2`, `macaque3` | macaque | — (unprefixed) |
| `marmoset_cortex_1`–`4`, `marmoset_sagittal_1` | marmoset | — (unprefixed) |

Sources: [stage1_config.py](/brainbeacon/configs/stage1_config.py#L68-L89)

Each directory holds joblib-serialized tensor shards rather than raw count matrices. `PretrainJoblibDataset` builds a virtual concatenated dataset by scanning `masked_indices` files for their lengths, computing `cumulative_lengths`, and resolving any global index to a `(file_idx, sample_idx)` pair via `np.searchsorted`. This two-level indexing lets a DDP training loop treat 20 independent shards as one addressable sample space. The released Stage 1 checkpoint was trained for 800,000 steps (`stage1_fix_step_800000.pt`), far beyond the config's `total_steps: 100000` default, indicating an extended production run over this corpus.

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L43-L118), [pretrained/README.md](/pretrained/README.md#L15-L24), [stage1_config.py](/brainbeacon/configs/stage1_config.py#L22-L26)

## Shard Schema and Offline Pre-Masking

**Every training sample arrives already masked.** `PretrainJoblibDataset.__getitem__` loads seven parallel arrays per sample, truncates each to `[:, :1000]` — matching `context_length: 1000` and `MAX_LENGTH = 1000` — and casts them to tensors. This means the masking decision is made offline during corpus preparation, not online in the DataLoader; the training loop never calls a random-mask function. Notably, the released config sets `masking_p: 0.0` (with the canonical BERT value `0.15` commented out directly above it), so the active masking rate lives in the shard-generation job, while `masking_p` in this file is an inference-time or ablation knob.

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L43-L118), [stage1_config.py](/brainbeacon/configs/stage1_config.py#L17-L22), [config.py](/brainbeacon/configs/config.py#L31-L32)

| Shard field | dtype on load | Role in training |
|---|---|---|
| `masked_indices` | `torch.long` | Token IDs with `MASK_TOKEN=0` substituted at masked positions — the *input* sequence |
| `mask` | `torch.long` | Visibility map: `1` = kept, `0` = masked (prediction target) |
| `real_indices` | `torch.long` | Original gene IDs — the MLM *labels* |
| `attention_mask` | `torch.bool` | Padding mask fed to `src_key_padding_mask` |
| `connect_comp` | `torch.long` | Homology connected-component IDs (see [Prior Knowledge: Homology and ESM2 Embeddings](8-prior-knowledge-homology-and-esm2-embeddings)) |
| `rna_type` | `torch.long` | RNA-type token IDs |
| `neighbor_gene_distribution` | `torch.float` | Local expression-deviation bin IDs per token (see [Spatial Token Features](7-spatial-token-features-density-and-deviation)) |

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L79-L118)

> [!TIP]
> The mask convention here is **inverted** relative to most MLM implementations: `mask == 0` marks positions to predict, `mask == 1` marks visible context. Any downstream code that reuses these shards must respect this polarity, or loss will silently be computed on visible tokens.

The shard-loading path is also defensive: a `try/except` around the seven `joblib.load` calls prints the offending prefix and recursively retries at `idx + 1` on any corruption, and a null-field check logs the failing file before returning. Errors are absorbed rather than raised — worth knowing when auditing corpus integrity.

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L79-L118)

## Hierarchical Balanced Sampling Across Platform and Species

Each dataset exposes `get_label(idx)`, which maps a global sample index through the same `_find_file_idx` binary search and returns a `(platform_id, species_id)` tuple. This tuple is the key consumed by `HierarchicalDistributedSampler`, which builds a `label_to_indices` map, converts user-supplied per-label weights into a multinomial probability vector (`label_probs`), and — on every epoch — draws `num_samples × num_replicas` labels via `torch.multinomial`, then resolves each drawn label to a uniformly random member of its pool. Rank-local sharding is a strided slice (`indices[rank:total_size:num_replicas]`), and the generator is seeded with `epoch + rank` so sampling is reproducible per rank per epoch.

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L55-L58), [sampler.py](/brainbeacon/sampler.py#L1-L63)

The canonical label IDs come from `configs/config.py`: `species_dict` assigns human=3, mouse=4, macaque=5, marmoset=6, and `technology_dict` assigns merfish=7, xenium=8, starmap=9, slideseqv2=10, stereo=11, snrna=12. Because these IDs occupy the same contiguous space as `MASK_TOKEN=0`, `padding=1`, and `CLS_TOKEN=2` inside the `n_aux=20` special-token budget, sampler labels and input tokens share one vocabulary layout — a deliberate design that lets one embedding table serve both conditioning and masking.

Sources: [config.py](/brainbeacon/configs/config.py#L1-L32), [brain_beacon.py](/brainbeacon/brain_beacon.py#L14-L16)

```mermaid
flowchart LR
    subgraph Corpus["20 pretraining shards (joblib)"]
        A["MERFISH / Xenium<br/>human+mouse"]
        B["STARmap / SlideseqV2<br/>mouse"]
        C["human / mouse1 / mouse2"]
        D["macaque1_1–4, 2, 3"]
        E["marmoset cortex 1–4<br/>sagittal 1"]
    end
    subgraph Dataset["PretrainJoblibDataset"]
        F["cumulative_lengths<br/>global index → (file, sample)"]
        G["7 arrays truncated to [:, :1000]"]
    end
    subgraph Sampler["HierarchicalDistributedSampler"]
        H["label = (platform_id, species_id)"]
        I["multinomial draw over<br/>label_probs (epoch+rank seed)"]
    end
    subgraph Step["train_one_epoch (MLM)"]
        J["masked_fill deviations<br/>at mask==0"]
        K["BrainBeacon encode"]
        L["CrossEntropyLoss<br/>on mask==0 positions"]
    end
    A --> F
    B --> F
    C --> F
    D --> F
    E --> F
    F --> G --> H --> I --> J --> K --> L
```

The diagram above traces one training sample end-to-end: shards feed a virtual concatenated dataset whose labels drive hierarchical sampling, and the drawn sample flows through leak-neutralization into the MLM loss. Read it top-left to bottom-right.

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L43-L118), [sampler.py](/brainbeacon/sampler.py#L30-L63)

## The MLM Objective in `train_one_epoch`

The training step reconstructs a BERT-style denoising task over gene identity. Two safeguards prevent label leakage through side channels before the forward pass. First, the expression-deviation input is neutralized at masked positions — `neighbor_gene_distribution.masked_fill(mask == 0, 0)` — because the deviation feature is derived from the very expression values the model must recover. Second, the ESM2 protein embedding is looked up via `torch.index_select(esm_embedding_map, index=masked_indices_view)`, so masked positions receive the ESM row of `MASK_TOKEN` rather than the true gene's protein embedding; the model cannot cheat by reading protein semantics of the hidden gene.

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L531-L545)

> [!TIP]
> The ESM lookup uses **masked** indices, not `real_indices`. This is the single most subtle point of the pipeline: both the categorical input (`masked_indices`) and the continuous prior (`esm_embedding`) are corrupted in lockstep at target positions, so the loss is a genuine prediction task, not a copy task.

After the forward pass, predictions are element-wise zeroed on padded positions via `mlm_predictions * (1 - attention_mask)`, and the loss restricts itself to prediction targets with `mask_pos = mask == 0`, computing `CrossEntropyLoss` between the `n_tokens + n_aux` logits and `real_indices`. The classifier head is a linear map `dim_model → n_tokens + n_aux` with a per-token learned bias vector, tying output classes to the same vocabulary layout described above.

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L546-L560), [brain_beacon.py](/brainbeacon/brain_beacon.py#L312-L318)

The optimization loop is production-hardened: `autocast()` mixed precision with `GradScaler`, configurable gradient accumulation with DDP `no_sync()` suppression on non-update micro-steps, loss logging every 1000 steps to TensorBoard, and checkpointing every 10,000 global steps as `epoch_{e}_step_{s}.pt`. A `max_steps` guard allows epoch-early termination to hit exact step budgets.

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L546-L560), [brain_beacon.py](/brainbeacon/brain_beacon.py#L560-L625)

## Vocabulary Layout and Special Tokens

The Stage 1 embedding stack allocates its categorical tables to match the shard schema exactly: `basic_embedding` has `n_tokens + n_aux = 92096` rows with `padding_idx=1`, `homo_connect_embedding` has `n_connect_comp + 1 = 46715` rows, and `rna_type_embedding` has `n_rna_type + 1 = 34` rows. The `+1` on the auxiliary tables reserves an out-of-range slot consumed when the corresponding embedding is disabled. Ablation switches (`use_gene_id_emb`, `use_homo_emb`, `use_rna_type_emb`, `use_esm_emb`) can drop any component at runtime, with `comp_mean_bias` substituting mean-of-table vectors and `comp_scale` reweighting surviving components — all without changing tensor shapes, so pretrained checkpoints load across ablation configurations.

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L123-L220), [stage1_config.py](/brainbeacon/configs/stage1_config.py#L12-L16), [stage1_config.py](/brainbeacon/configs/stage1_config.py#L37-L50)

| Token ID(s) | Assigned by | Meaning |
|---|---|---|
| `0` | `MASK_TOKEN` | Masked position placeholder in `masked_indices` |
| `1` | `padding_idx` | Padding / disabled-slot sentinel |
| `2` | `CLS_TOKEN` | Aggregate/readout token |
| `3–6` | `species_dict` | human, mouse, macaque, marmoset |
| `7–12` | `technology_dict` | MERFISH, Xenium, STARmap, SlideSeqV2, stereo, snRNA |
| `15–19` | `cell_density_bin_dict` | Cell-density bins (see [Spatial Token Features](7-spatial-token-features-density-and-deviation)) |
| `20` | `AUX_TOKEN` | End of the 20-slot auxiliary budget (`n_aux`) |
| `20–92095` | gene vocabulary | 92,076 gene IDs |

Sources: [brain_beacon.py](/brainbeacon/brain_beacon.py#L14-L16), [config.py](/brainbeacon/configs/config.py#L1-L32), [stage1_config.py](/brainbeacon/configs/stage1_config.py#L12-L15)

## Relation to Spatial Masking Utilities

The repository also ships cell-level spatial masking utilities in `bbcellformer/utils/mask.py` — `sample_spatial_patch` (random center cell + k nearest spatial neighbors), `drop_nodes` (node-aligned subsampling across the `x_dict` field family), and KNN neighbor construction. These operate on cell *nodes* with coordinates and are consumed by the inter-cell Stage 2 model, not by the Stage 1 token-level MLM loop described here. Similarly, `sparse.py` provides `simple_mask` (zeroing sparse values under a mask) and `mask_with_renormalize` (adding a `log(1/(1-rate))` compensation to dropped values so library-size statistics survive masking). Full treatment of the spatial variant belongs to [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling); the key boundary to remember is **Stage 1 masks tokens within a cell's profile; Stage 2 masks cells within a tissue patch**.

Sources: [mask.py](/brainbeacon/bbcellformer/utils/mask.py#L10-L21), [sparse.py](/brainbeacon/bbcellformer/utils/sparse.py#L28-L43)

## Configuration Reference

The knobs that govern dataset handling and masking for Stage 1 pretraining, all read from `stage1_config`:

| Key | Value | Effect |
|---|---|---|
| `masking_p` | `0.0` (0.15 commented) | Online masking rate; active masking is pre-baked into shards |
| `context_length` | `1000` | Hard token truncation in `__getitem__` |
| `n_tokens` / `n_aux` | `92076` / `20` | Gene vocabulary + special-token budget |
| `n_connect_comp` / `n_rna_type` | `46714` / `33` | Homology and RNA-type table sizes |
| `batch_size` / `num_workers` | `64` / `4` | DataLoader throughput |
| `lr` / `warmup` / `total_steps` / `max_epoch` | `1e-5` / `1000` / `100000` / `100` | Schedule; actual run extended to 800k steps |
| `radius_map` | `'pretrain'` | Density-radius map variant used when generating shard features |
| `species` / `assay` / `organ` | `True` / `True` / `"everything"` | Conditioning flags active during pretraining |
| `use_gene_deviation` / `use_cell_density` / `use_dev_abs` | `True` | Spatial token features injected as inputs (leak-neutralized at masked positions) |

Sources: [stage1_config.py](/brainbeacon/configs/stage1_config.py#L12-L51), [pretrained/README.md](/pretrained/README.md#L15-L24)

## Where to Go Next

With the corpus, sampler, and MLM loss understood, the natural progression is forward into the encoder that consumes these masked sequences: [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-lapters) covers the transformer internals, and [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives) shows how Stage 2 reuses Stage 1 outputs (`bb_emb`) as readout. If you need the complementary inter-cell masking semantics, proceed directly to [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling); for how pretrained weights are fetched and placed, see [Pretrained Weights and Data Setup](3-pretrained-weights-and-data-setup).
