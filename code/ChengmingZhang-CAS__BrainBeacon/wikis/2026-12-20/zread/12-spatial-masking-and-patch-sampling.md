

This page documents the Stage-2 mechanism that converts unbounded tissue slices into bounded, spatially coherent training and evaluation batches, and the masked-cell objective that decides *which cells the model is graded on*. It covers three verifiable layers: the runtime mask builders inside `OmicsFormer`, the spatial patch sampling pipeline (`build_spatial_patch_mask` and its primitives), and the dataset/inference-level patch APIs (`make_spatial_patches`, `make_spatial_neighbors`), together with the loss-gating contract that ties them together. Encoder internals and VAE objectives are out of scope here — see [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers) and [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives).

Sources: [stage2_config.py](brainbeacon/configs/stage2_config.py#L18-L45), [mask.py](brainbeacon/bbcellformer/utils/mask.py#L201-L269)

## Why Bounded, Spatially Coherent Batches Exist

Stage 2 models relationships *between* cells, so a forward pass must contain multiple cells from the same tissue. The configuration caps compute with `max_batch_size: 2000` and `max_train_cells: 50000`, but real spatial-omics slices (MERFISH, Xenium, Slide-seqV2, STARmap, STEREO — the platforms recognized by the data loader) routinely exceed 2000 cells per batch. Two legacy mechanisms handle oversize batches without spatial awareness: `SCPartitionDataset.__getitem__` randomly subsamples cells down to 2000 via `torch.randperm`, and `drop_nodes` drops a `drop_node_rate` fraction of cells uniformly at random. Both destroy the tissue microenvironment — a cell's spatial neighbors are exactly the signal inter-cell attention needs. Spatial patch sampling replaces uniform subsampling with *center + context* assembly: a subset of cells is designated as supervised centers, and their spatial kNN are pulled in as attention-only context.

Sources: [data.py](brainbeacon/bbcellformer/utils/data.py#L283-L299), [mask.py](brainbeacon/bbcellformer/utils/mask.py#L64-L123), [data.py](brainbeacon/bbcellformer/utils/data.py#L13-L14)

The system is deliberately two-tiered:

| Tier | Trigger | Location | Granularity | Output |
|---|---|---|---|---|
| **Runtime masking** | every training forward pass, when `N > max_batch_size` | `HiddenMaskBuilder` → `build_spatial_patch_mask` | per-batch, stochastic per step | subset `x_dict` + row-wise `input_mask` |
| **Dataset/inference patching** | dataset partition (`partition_mode="patch"`) and evaluation | `make_spatial_patches` / `make_spatial_neighbors` | per-slice, deterministic structure | `center_idx`, `full_idx`, `center_mask` per patch |

Note that `brainbeacon/sampler.py`'s `HierarchicalDistributedSampler` is *not* part of this mechanism — it performs label-weighted multinomial sampling to decide which batches reach which DDP rank, orthogonal to the question of which cells within a batch are kept.

Sources: [mask.py](brainbeacon/bbcellformer/utils/mask.py#L357-L367), [data.py](brainbeacon/bbcellformer/utils/data.py#L21-L40), [data.py](brainbeacon/bbcellformer/utils/data.py#L680-L884), [sampler.py](brainbeacon/sampler.py#L1-L63)

```mermaid
flowchart TB
    subgraph TIER1["Tier 1: Runtime masking (training forward pass)"]
        A["Slice batch, N nodes"] --> B{"HiddenMaskBuilder dispatch:<br/>training AND sampling_mode == spatial<br/>AND N > max_batch_size"}
        B -- "yes" --> C["build_spatial_patch_mask:<br/>random centers -> kNN context -> cell_idx -> input_mask"]
        B -- "no" --> D["Random path:<br/>drop_nodes + masked-node marking"]
        C --> E["Encoder attends over<br/>centers + context cells"]
        D --> E
    end
    subgraph TIER2["Tier 2: Dataset / inference patch APIs"]
        F["make_spatial_patches:<br/>grid partition + halo expansion"]
        G["make_spatial_neighbors:<br/>kNN-block subgraphs with budget"]
    end
    E --> H["Decoder + NB objective:<br/>loss multiplied / filtered by input_mask"]
    F -. "same (center, full, center_mask) API" .-> G
```

## The Mask Builder Hierarchy Inside OmicsFormer

`OmicsFormer.__init__` routes masking through a three-way selection driven by `mask_type`: `'input'` instantiates `MaskBuilder`, `'hidden'` instantiates `HiddenMaskBuilder` (carrying `sampling_mode`, `center_ratio`, `knn_k` into it), and zero masking rates fall back to `NullMaskBuilder`. The Stage-2 configuration ships with `mask_type: 'hidden'` and `mask_node_rate: 0.75`, `mask_feature_rate: 0.25`, `drop_node_rate: 0.3` — so the spatial path below is the *default production configuration*.

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L41-L49), [stage2_config.py](brainbeacon/configs/stage2_config.py#L18-L21)

The dispatch happens at a precise point in the forward pass for `mask_type == 'hidden'`: the per-cell hidden state `h` is first assembled from the projected Stage-1 BrainBeacon embedding (`bb_emb`, optionally plus positional encoding), normalized, stored as `x_dict['h']`, and *then* `apply_mask` is called — the spatial patch decision operates on node-aligned hidden states before the encoder ever runs. The builder semantics:

| Builder | Active condition | What is corrupted | `input_mask` shape | Entries graded by loss |
|---|---|---|---|---|
| `NullMaskBuilder` | mask rates = 0 | nothing (optionally `drop_nodes`) | `[N, G]`, all ones | everything |
| `MaskBuilder` (`'input'`) | `mask_type='input'` | sparse `x_seq` entries via Bernoulli (optionally per-cell Beta-distributed rates, capped at 0.9), producing `masked_x_seq` via `simple_mask` | `[N, G]` elementwise | masked genes of the first `mask_node_rate` fraction of cells |
| `HiddenMaskBuilder` (`'hidden'`) | `mask_type='hidden'` | in spatial mode: nothing is corrupted, nodes are *subselected*; in the non-spatial branch, dropout on `h` is computed but the write-back is commented out (see tip below) | `[N, 1]` row-wise | spatial: center rows; non-spatial: first `mask_node_rate` fraction of rows |

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L100-L140), [mask.py](brainbeacon/bbcellformer/utils/mask.py#L272-L386), [sparse.py](brainbeacon/bbcellformer/utils/sparse.py#L36-L43)

## Training-Time Spatial Patch Sampling

`HiddenMaskBuilder.apply_mask` opens with a three-condition guard — `self.training`, `self._sampling_mode == "spatial"`, and `num_nodes > self._max_batch_size` — and, when all hold, *early-returns* `build_spatial_patch_mask(...)`. The early return matters: in the spatial regime, `drop_node_rate` and the hidden-rate marking below it are never executed; spatial subselection fully replaces the random path. With `sampling_mode: "spatial"`, `center_ratio: 0.5`, and `knn_k: 10` from the Stage-2 config, a 4000-cell batch becomes 1000 supervised centers embedded in a ≤2000-node context graph.

Sources: [mask.py](brainbeacon/bbcellformer/utils/mask.py#L357-L367), [stage2_config.py](brainbeacon/configs/stage2_config.py#L39-L45)

`build_spatial_patch_mask` executes five steps:

| Step | Function | Behavior |
|---|---|---|
| 1. Center draw | inline `torch.randperm` | `n_center = int(center_ratio × max_batch_size)`, clamped to `[1, min(max_batch_size, num_nodes)]`; centers are drawn uniformly over the *whole* slice, not from one neighborhood |
| 2. Context pull | `sample_knn_neighbors` | `torch.cdist(center_coord, coord)`, self-distance set to `inf`, `topk(knn_k, largest=False)` — k nearest spatial neighbors per center |
| 3. Index assembly | `build_spatial_cell_idx` | unique centers first (priority), neighbor duplicates and center collisions removed, remaining budget filled by random draw from the neighbor pool; if centers alone exceed the budget, centers are randomly subsampled |
| 4. Subsetting | `drop_nodes(..., cell_idx=...)` | index-selects every node-aligned field: `x_seq`, `bb_emb`, `batch`, `h`, `g`, `coord`, `label`, `lib_size`, `dataset`, covariate fields, `loss_mask` |
| 5. Masking | inline | `input_mask` = zeros `[N, 1]`; center rows set to `1.0` |

Sources: [mask.py](brainbeacon/bbcellformer/utils/mask.py#L201-L269), [mask.py](brainbeacon/bbcellformer/utils/mask.py#L12-L199)

```mermaid
flowchart TD
    S0["x_dict with N nodes, N > max_batch_size"] --> S1["n_center = int(center_ratio * max_batch_size)<br/>clamped to [1, min(max_batch_size, N)]"]
    S1 --> S2["center_idx = randperm(N) first n_center<br/>uniform over the entire slice"]
    S2 --> S3["sample_knn_neighbors:<br/>cdist, self excluded, topk knn_k per center"]
    S3 --> S4["build_spatial_cell_idx:<br/>unique centers first, dedupe neighbors,<br/>random fill to budget, subsample if overflow"]
    S4 --> S5["drop_nodes with cell_idx:<br/>subset every node-aligned field in x_dict"]
    S5 --> S6["input_mask: zeros Nx1,<br/>center rows set to 1"]
    S6 --> S7["Encoder sees centers + context;<br/>loss grades centers only"]
```

A "patch" here is therefore a *union of star-shaped kNN neighborhoods* around globally sampled centers — overlapping stars share cells, and deduplication in step 3 guarantees each cell appears exactly once. The module also retains a simpler primitive, `sample_spatial_patch(coord, n_keep)`, which draws a single random center and keeps its `n_keep` nearest cells — a minimal spatially-contiguous patch useful where the full center/context machinery is unnecessary.

Sources: [mask.py](brainbeacon/bbcellformer/utils/mask.py#L12-L23), [mask.py](brainbeacon/bbcellformer/utils/mask.py#L165-L199)

> [!TIP]
> In the non-spatial branch of `HiddenMaskBuilder.apply_mask`, the line `x_dict['h'] = out_x` that would write the dropout-corrupted hidden states back is **commented out** ([mask.py](brainbeacon/bbcellformer/utils/mask.py#L379-L383)). The code still computes `out_x` and still marks `input_mask` on those nodes, so supervision currently targets nodes whose hidden states were *not* actually corrupted — a deliberate-looking inertness worth checking before reusing this builder for denoising experiments.

## The Masked-Cell Objective: How `input_mask` Gates the Loss

The decoder produces full-slice predictions, but the objective reads `input_mask` to decide what counts. `NBReconstructionLoss` — the active loss, since `dec_mod: 'nbmlp'` routes `OmicsFormer` to `Objectives([{'type': 'nb', 'dae': dae}])` with `dae: True` — first computes `masked_nodes = x_dict['input_mask'].sum(1) > 0`, which in spatial mode selects exactly the center rows and excludes context-only neighbors from both NB terms. When `dae` is enabled during training it additionally computes an NB term against `truth * input_mask` (the denoising reconstruction of masked entries), summed with the clean NB term on masked rows.

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L85-L95), [zinb.py](brainbeacon/bbcellformer/objective/zinb.py#L113-L159)

The other two objectives honor the same contract: `ZINBReconstructionLoss` uses boolean advanced indexing — `x_dict['x_seq'].to_dense()[x_dict['input_mask']]` — so only masked entries enter the ZINB likelihood, while `ReconstructionLoss` (MSE) multiplies both prediction and truth by `input_mask` elementwise and filters rows where `input_mask.sum(1) == 0`. The composition `loss = latent_loss + self.objective(out_dict, x_dict)` in `OmicsFormer.forward` is where this gated objective meets the latent regularization — the latent side is documented in [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives).

Sources: [zinb.py](brainbeacon/bbcellformer/objective/zinb.py#L40-L49), [autoencoder.py](brainbeacon/bbcellformer/objective/autoencoder.py#L19-L26), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L160-L172)

The resulting training signal is precisely *masked-cell modeling over cells*: center cells must be reconstructed while the encoder's attention may (and should) route information through the surrounding context cells. Context cells contribute keys and values but receive no gradient from the reconstruction term — they exist to make center representations spatially informed. This is the inter-cell counterpart of Stage 1's gene-level masking described in [Pretraining Dataset and Masking Strategy](9-pretraining-dataset-and-masking-strategy).

> [!TIP]
> In spatial mode `input_mask` is row-wise `[N, 1]` with all-ones rows for centers. Consequently the `dae` branch of `NBReconstructionLoss` — `(truth * input_mask)[masked_nodes]` — is *identical* to the clean term on those rows (masking a fully-kept row is a no-op), effectively doubling the center-cell weight rather than performing elementwise denoising. True elementwise denoising only materializes under `mask_type='input'`, where `input_mask` has shape `[N, G]` with per-gene zeros.

## Inference and Dataset-Level Patch APIs

Evaluation faces the same oversize-batch problem without gradient noise, and the config exposes a parallel set of knobs: `eval_use_patch: True`, `eval_knn_k: 5`, `eval_center_ratio: 0.5`, `max_eval_batch_size: 2000`. Two deterministic constructors in `utils/data.py` serve this tier, deliberately sharing one output contract — `make_spatial_neighbors`' docstring states it builds "neighbor-based batches with the same API as `make_spatial_patches`" — so a consumer can swap between grid patches and kNN subgraphs without code changes. The `TranscriptomicDataset` constructor likewise accepts `partition_mode` of `"batch"` or `"patch"` with `target_cells_per_patch` and `halo_expand_ratio` as its partition contract.

Sources: [data.py](brainbeacon/bbcellformer/utils/data.py#L21-L40), [data.py](brainbeacon/bbcellformer/utils/data.py#L689-L716), [stage2_config.py](brainbeacon/configs/stage2_config.py#L39-L45)

| Aspect | `make_spatial_patches` | `make_spatial_neighbors` |
|---|---|---|
| Partition strategy | aspect-aware grid over the slice bbox: `n_x = ceil(sqrt(n_target × aspect))`, `n_y = ceil(n_target / n_x)` with `aspect = x_range / y_range` | sequential center blocks `range(0, N, n_center)` swept across the slice |
| Center count | implicit — one grid cell ≈ `target_cells_per_patch` centers | conservative mode (`center_ratio=None`): `n_center = max_full_size // (1 + knn_k)`; efficiency mode: `int(max_full_size × center_ratio)` |
| Context definition | center-cell bounding box expanded by `halo_ratio` on each side; all cells inside the padded box form `full_idx` | per-center kNN union with a budget of `max_full_size − n_centers` |
| Degenerate-patch handling | tiny centers (< `max(min_center_cells, target × min_center_ratio)`) merged into the 4-neighborhood first, then diagonals, preferring the largest / centroid-nearest neighbor; halo recomputed after merging | fair truncation: first guarantee `min_context_per_center` neighbors per center, then round-robin fill of the remaining budget by kNN ring |
| Output per patch | `center_idx`, `full_idx`, `center_mask` (bool over `full_idx`), plus a `grid_info` statistics dict | `full_idx`, `center_idx` (global), `center_mask`, via a global→local `idx_map` |

Sources: [data.py](brainbeacon/bbcellformer/utils/data.py#L420-L677), [data.py](brainbeacon/bbcellformer/utils/data.py#L680-L884)

One naming trap: `use_patch: True` in the Stage-2 config carries the comment `# Deprecated: Not used in training loop.` — training-time patching is owned entirely by `HiddenMaskBuilder`'s spatial dispatch, so `use_patch` should not be read as controlling `build_spatial_patch_mask`. The config's `eval_*` triple is the live switch for the inference tier.

Sources: [stage2_config.py](brainbeacon/configs/stage2_config.py#L39-L45), [mask.py](brainbeacon/bbcellformer/utils/mask.py#L357-L367)

## Configuration Reference

Complete Stage-2 masking and sampling surface, with code-verified defaults:

| Parameter | Value | Role |
|---|---|---|
| `mask_type` | `'hidden'` | selects `HiddenMaskBuilder` (spatial dispatch lives here) |
| `mask_node_rate` | `0.75` | fraction of rows marked for supervision (non-spatial) / unused by spatial branch |
| `mask_feature_rate` | `0.25` | dropout rate prepared on `h` (non-spatial branch) |
| `drop_node_rate` | `0.3` | uniform random node dropping — bypassed when the spatial branch early-returns |
| `sampling_mode` | `'spatial'` | enables `build_spatial_patch_mask` in training |
| `center_ratio` | `0.5` | `n_center = int(center_ratio × max_batch_size)` |
| `knn_k` | `10` | context neighbors pulled per center |
| `max_batch_size` | `2000` | spatial dispatch threshold and node budget |
| `max_train_cells` / `max_eval_batch_size` | `50000` / `2000` | slice capacity / evaluation budget |
| `eval_use_patch`, `eval_knn_k`, `eval_center_ratio` | `True`, `5`, `0.5` | inference-tier patching knobs |
| `use_patch` | `True` (deprecated) | comment: "Not used in training loop" |
| `dae` | `True` | adds the masked-entry NB branch to the objective |

Sources: [stage2_config.py](brainbeacon/configs/stage2_config.py#L18-L51), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L85-L95)

## Where to Go Next

The spatial masking contract is the hinge between Stage-2 components: the marked-up `x_dict` flows into the encoder described in [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers), and the gated objective composes with the latent regularization covered in [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives). To see how the same center/context partitioning behaves when readouts and embeddings are extracted from trained checkpoints, continue to [Pooling and Readout Strategies](14-pooling-and-readout-strategies) and [Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines); for the Stage-1 gene-token counterpart of masking, see [Pretraining Dataset and Masking Strategy](9-pretraining-dataset-and-masking-strategy).
