

This page documents `DS2CDataset` — the runtime bridge between the artifacts produced by the preprocessing pipeline and the tensors consumed by the DeepSpot2Cell model. It covers the on-disk data contract (h5ad-derived h5 files plus per-patch `.npy` embeddings), the sample assembly logic inside `__getitem__`, the two execution modes (Xenium with cell-level ground truth vs. Visium without), the dual-track normalization machinery, and the hexagonal-grid **neighbor context** mechanism that supplies surrounding-spot morphology to the model. Upstream artifact creation is covered in [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) and [Foundation Model Embedding Extraction](13-foundation-model-embedding-extraction); this page begins where those artifacts already exist on disk.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L1-L88), [__init__.py](deepspot2cell/__init__.py#L1-L4)

## The DS2CDataset: One Class, Two Execution Modes

`DS2CDataset` is a plain `torch.utils.data.Dataset` subclass exported from the package root alongside the model ([__init__.py](deepspot2cell/__init__.py#L1-L4)). Its constructor accepts eighteen parameters, but the single most consequential one is `cell_gt_available`, which partitions the class's behavior into two modes: **Xenium mode** (ground truth available — real per-cell expression vectors are loaded from disk) and **Visium mode** (no cell GT — cell expressions are synthesized as zeros and cell *existence* is instead inferred from the embeddings file). All other flags layer on top of this fork: normalization switches (`normalize`, `norm_counts`, `standard_scaling`, `minmax`), context switches (`neighb_degree`, `scellst`), and sampling/balancing controls (`max_patches_per_sample`, `target_patches_per_sample`).

Sources: [dataloader.py](deepspot2cell/dataloader.py#L9-L54)

Construction follows a strict three-stage sequence. First, `load_data()` iterates over `ids_list`, bulk-loads every sample's h5 file via `load_spot_data()`, and flattens the result into `self.patch_barcodes` — a list of `(sample_id, patch_barcode)` tuples that defines the dataset index space; per-sample under-/over-sampling and a global cap are applied here if configured. Second, if `preload_embeddings=True` in Visium mode, all patch `.npy` files are loaded into a RAM cache up front. Third, `_compute_dataset_statistics()` scans every patch to derive the structural constants the rest of the class depends on: `num_genes`, `max_cells` (the fixed padding width for all samples), and the per-gene normalization statistics.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L81-L88), [dataloader.py](deepspot2cell/dataloader.py#L90-L136), [dataloader.py](deepspot2cell/dataloader.py#L198-L217), [dataloader.py](deepspot2cell/dataloader.py#L219-L392)

### Constructor parameter summary

| Parameter | Type | Effect |
|---|---|---|
| `cell_gt_available` | bool | Mode switch: Xenium (real cell GT) vs. Visium (zero cell expressions, embedding-derived cell mask) |
| `neighb_degree` | int | `> 0` enables neighbor-context output fields (currently a gate — see Neighbor Context section) |
| `cell_gene_indices` | int array | Filters `cell_expressions` columns to a hybrid gene subset **at load time** (Xenium mode only) |
| `preload_embeddings` | bool | Visium mode only: bulk-loads all patch `.npy` files into RAM at init |
| `max_patches_per_sample` | int | Hard cap on patches per sample (head-truncation after shuffle) |
| `target_patches_per_sample` | int | Re-samples each sample toward a target count (undersample without replacement, oversample with) |
| `scellst` | bool | Appends `_scellst` suffix to embedding filenames |
| `normalize` / `norm_counts` | bool / float | Count normalization + `log1p` (default target depth 1e4) |
| `standard_scaling` / `minmax` | bool | Z-score or min-max scaling layered after `log1p` (separate scalers for spots and cells) |
| `load_cell_types` | bool | Loads decoded `cell_classes` string arrays from the h5 groups |

Sources: [dataloader.py](deepspot2cell/dataloader.py#L10-L30), [train.py](scripts/train.py#L108-L125)

## On-Disk Data Contract

The dataset reads from two directory trees under `data_path`, both suffixed by `dataset_variant` (e.g. `_v1` from the config's `data.dataset_variant`). The **expression store** is one h5 file per sample at `expressions{dataset_variant}/{sample_id}_expressions.h5`, where each patch barcode is a top-level group containing `spot_expression`, `cell_ids`, `cell_centroids`, optionally `cell_expressions`, and optionally `cell_classes`. The **embedding store** is one `.npy` file per patch at `embeddings{dataset_variant}/{model_name}/{patch_barcode}{emb_suffix}.npy`, where row 0 is the spot-level patch embedding and rows 1..N are per-nucleus embeddings. This layout is produced by the preprocessing and embedding-extraction stages documented in [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) and [Foundation Model Embedding Extraction](13-foundation-model-embedding-extraction).

Sources: [dataloader.py](deepspot2cell/dataloader.py#L138-L196), [dataloader.py](deepspot2cell/dataloader.py#L198-L217), [dataloader.py](deepspot2cell/dataloader.py#L449-L456), [dataset.example.yaml](configs/dataset.example.yaml#L1-L12)

Two conventions embedded in this contract deserve explicit attention. First, the in-spot/out-of-spot classification is purely lexical: a cell id ending in `_out` marks a nucleus adjacent to, but outside, the spot boundary — `__getitem__` derives the `is_inside_spot` mask by testing `cell_id[-4:] == "_out"` ([dataloader.py](deepspot2cell/dataloader.py#L426-L429)). Second, gene filtering is applied **at h5 read time**, not at sample time: when `cell_gene_indices` is set, the `cell_expressions` matrix is column-sliced inside `load_spot_data()`, so the in-memory dataset never holds unfiltered Xenium cell matrices.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L155-L160), [dataloader.py](deepspot2cell/dataloader.py#L182-L186)

```mermaid
flowchart LR
    subgraph FS["data_path/"]
        subgraph EX["expressions_v1/"]
            H5["&lt;sample_id&gt;_expressions.h5"]
        end
        subgraph EM["embeddings_v1/phikonv2/"]
            NPY["&lt;patch_barcode&gt;.npy"]
        end
    end
    H5 -->|"per patch group: spot_expression, cell_ids, cell_centroids, cell_expressions?"| DS
    NPY -->|"row 0 = patch emb, rows 1..N = cell embs"| DS
    DS["DS2CDataset"] --> BT["collated batch dict"]
```

Sources: [dataloader.py](deepspot2cell/dataloader.py#L138-L196), [dataloader.py](deepspot2cell/dataloader.py#L198-L217)

## Sample Assembly in `__getitem__`

`__getitem__` is a defensive, retry-driven assembler. It consults a small in-memory cache (`cache_size = 1000`) first, then enters a retry loop that rejects two failure modes by resampling a random index: spots whose `spot_expression` sums to zero, and patches with **zero surviving cells** (after the nonzero mask). Both guards are capped at 50 attempts before raising `RuntimeError`. This guarantees that every batch element contains at least one usable cell embedding.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L397-L424), [dataloader.py](deepspot2cell/dataloader.py#L459-L461), [dataloader.py](deepspot2cell/dataloader.py#L595-L602)

The cell-existence mask diverges by mode. In **Xenium mode**, a cell survives if its expression row sums to a positive value (`cell_expressions.sum(axis=1) > 0`). In **Visium mode**, no expression exists, so the mask is derived from the embedding file: if the number of embedding rows beyond row 0 matches the nucleus count, cells whose embedding rows are entirely zero are dropped; otherwise all nuclei are kept. This makes the foundation-model embedding file the source of truth for nuclear existence in Visium mode.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L433-L457)

> [!TIP]
> In Visium mode the embeddings file does double duty: it provides morphology features *and* implicitly labels which nuclei are real. A zeroed embedding row silently removes a cell from the sample — so embedding extraction quality directly shapes training-set composition.

After masking, the surviving patch embedding (row 0) and cell embeddings (rows 1..N, masked) are extracted, expressions pass through `preprocess()`, and everything is padded to the dataset-wide constant `max_cells`: embeddings, expressions, inside-spot flags, and centroids all get fixed-width zero-filled buffers, plus a `cell_mask` marking real cells versus padding. The final return dictionary is a flat, model-ready mapping of torch tensors.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L463-L530), [dataloader.py](deepspot2cell/dataloader.py#L366)

### Output dictionary contract

| Key | Shape / Type | Content |
|---|---|---|
| `patch_embedding` | `(emb_dim,)` | Spot-level foundation-model embedding (`.npy` row 0) |
| `cell_embeddings` | `(max_cells, emb_dim)` | Per-nucleus embeddings, zero-padded |
| `spot_expression` | `(num_genes,)` | Normalized spot counts (the prediction target) |
| `cell_expressions` | `(max_cells, num_genes*)` | Normalized per-cell counts; `*` = filtered gene count in Xenium mode, zeros in Visium mode |
| `cell_mask` | `(max_cells,)` | 1.0 for real cells, 0.0 for padding |
| `is_inside_spot` | `(max_cells,)` | 1.0 in-spot, 0.0 for `_out` nuclei |
| `cell_centroids` | `(max_cells, 2)` | (x, y) nucleus coordinates, zero-padded |
| `num_cells` | int | Real cell count (pre-padding) |
| `neighb_embeddings` | `(7, emb_dim)` | Own patch + 6 hex neighbors — only if `neighb_degree > 0` |
| `neighb_masks` | `(7,)` bool | `True` = missing neighbor (zero-filled) |

Sources: [dataloader.py](deepspot2cell/dataloader.py#L499-L530), [dataloader.py](deepspot2cell/dataloader.py#L578-L583)

```mermaid
flowchart TD
    A["__getitem__(idx)"] --> B{"cached?"}
    B -->|yes| R["return cached dict"]
    B -->|no| C["resolve (sample_id, patch_barcode)"]
    C --> D{"spot sum > 0?"}
    D -->|no| E["resample random idx, attempts < 50"]
    E --> C
    D -->|yes| F{"cell_gt_available?"}
    F -->|Xenium| G["mask = cell_expr row sums > 0"]
    F -->|Visium| H["mask = nonzero embedding rows (or all)"]
    G --> I{"any surviving cells?"}
    H --> I
    I -->|no| E
    I -->|yes| J["preprocess(): depth-norm → log1p → scaling"]
    J --> K["pad to max_cells, build masks"]
    K --> L{"neighb_degree > 0?"}
    L -->|yes| M["assemble 6 hex neighbors + own patch"]
    L -->|no| N["return dict"]
    M --> N
```

Sources: [dataloader.py](deepspot2cell/dataloader.py#L397-L602)

## Neighbor Context: The Hexagonal Spatial Graph

When `neighb_degree > 0`, `__getitem__` appends two extra tensors that encode the local tissue neighborhood. The patch barcode `patch_{y}_{x}_{sample_id}` is parsed into integer grid coordinates, and the **six offsets of a hexagonal lattice** are enumerated: top-left `(-1, -1)`, top-right `(-1, +1)`, left `(0, -2)`, right `(0, +2)`, bottom-left `(+1, -1)`, bottom-right `(+1, +1)`. Note the lateral offset of ±2 in x — an artifact of 10x Visium's column-parity coordinate encoding that makes lateral true neighbors appear two units apart. The codebase applies this identical hex-offset set to *both* Visium and Xenium patches, unifying the two technologies under one spatial adjacency rule.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L532-L556)

The returned `neighb_embeddings` tensor has exactly **7 rows**: row 0 is a copy of the sample's own patch embedding, rows 1–6 are the neighbor spot embeddings. Existence is verified with `os.path.exists()` against the embedding directory — neighbors missing from disk are substituted with zero vectors and flagged `True` in `neighb_masks`. Any positive `neighb_degree` currently yields this same single-ring result; the parameter acts as an on/off gate rather than an expansion radius. One asymmetry to be aware of: the own-patch embedding honors the `scellst` filename suffix, while neighbor files are loaded **without** it.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L557-L583), [dataloader.py](deepspot2cell/dataloader.py#L542-L556)

> [!TIP]
> Neighbor lookup never consults the in-memory `patch_barcodes` index — it probes the filesystem directly. Border patches therefore degrade *silently* to zero-embeddings with `neighb_masks=True`; nothing warns you that a sample is truncated at its edges. The downstream aggregation compensates by dividing by the count of *valid* neighbors, so border spots are not diluted toward zero — they simply carry less spatial context.

```mermaid
flowchart TD
    subgraph HEX["Hex ring around patch (y, x)"]
        TL["(-1,-1)"] --> OWN
        TR["(-1,+1)"] --> OWN
        L["(0,-2)"] --> OWN
        Rr["(0,+2)"] --> OWN
        BL["(+1,-1)"] --> OWN
        BR["(+1,+1)"] --> OWN
        OWN["own patch emb (row 0, mask=False)"]
    end
    OWN --> T7["neighb_embeddings: (7, emb_dim)"]
    TL & TR & L & Rr & BL & BR -->|"exists? real emb + mask False : zeros + mask True"| T7
```

Sources: [dataloader.py](deepspot2cell/dataloader.py#L532-L583)

## From Dataset to Model: Context Aggregation

The batch dict maps directly onto the model's forward signature `forward(x, mask, context, context_mask, cell_centroids)` ([model.py](deepspot2cell/model.py#L370-L371)): `context` is `neighb_embeddings` and `context_mask` is `neighb_masks`. Inside `_forward_superspot`, position 0 of the context axis is peeled off as the **own-spot context** (`phi_context_spot_own`), and positions 1–6 form the **neighbor context**. Both are projected through the shared spot-Phi ensemble; neighbor features are then zero-masked, summed over the ring, and divided by the valid-neighbor count (`.clamp(min=1)` guards empty rings). The result is a *mean-of-Phi* neighbor summary — Phi-then-mean, not mean-then-Phi.

Sources: [model.py](deepspot2cell/model.py#L454-L472)

Each cell's final Rho input is the concatenation of three equally-sized blocks: its own cell-Phi features, the broadcast own-spot context, and the broadcast neighbor-mean context — a `phi2rho_size * 3` vector. The optional `context_dropout` layer is applied independently to the own-spot and neighbor summaries, giving the model a regularized incentive not to over-rely on either context channel. For single-cell inference, `_forward_single_cell` performs the identical computation without a batch axis ([model.py](deepspot2cell/model.py#L389-L425)). How this three-block design interacts with the DeepSet ensemble is detailed in [DeepSet Phi-Rho Ensemble Design](8-deepset-phi-rho-ensemble-design), and the attention alternative is covered in [Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding).

Sources: [model.py](deepspot2cell/model.py#L474-L479), [model.py](deepspot2cell/model.py#L389-L425)

## Normalization Pipeline Inside the Dataset

`preprocess()` implements a two-track normalization that mirrors the spot/cell split everywhere else in the class. Both tracks begin with **depth normalization to `norm_counts`** (default 1e4) followed by `log1p`. The spot track divides by its own total. The cell track is more subtle: the divisor is `inspot_total` — the summed counts of *inside-spot* cells only — and this same divisor is applied to both populations, including out-of-spot cells, whose own counts are deliberately *not* used. This enforces a common scale reference: an `_out` nucleus's expression is expressed as if it contributed to the spot's inside total, keeping in/out predictions commensurable.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L604-L628)

On top of `log1p`, two optional rescalings can be layered. `standard_scaling` applies separate `StandardScaler` instances — `spot_scaler` and `cell_scaler` — fitted once during `_compute_dataset_statistics()` over all patches in the dataset; `minmax` applies per-gene min/range statistics gathered in the same pass (with ranges floored at 1e-8 to avoid division collapse, and a dummy all-ones cell range in Visium mode). An `inverse_transform()` method reverses the full chain back to log space for evaluation-time interpretability. The dataset statistics required at inference are persisted by the training script into `dataset_stats.pt`, and validation datasets inherit the training dataset's fitted scalers and min/max arrays by direct attribute copying — the mechanics of persistence are elaborated in [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence).

Sources: [dataloader.py](deepspot2cell/dataloader.py#L219-L392), [dataloader.py](deepspot2cell/dataloader.py#L630-L651), [dataloader.py](deepspot2cell/dataloader.py#L653-L684), [train.py](scripts/train.py#L74-L99), [train.py](scripts/train.py#L158-L172)

> [!TIP]
> The cell normalization divisor is `inspot_total`, *not* each cell's own count total. This is what makes the per-cell predictions a coherent decomposition of the spot expression: summing predicted per-cell (in-spot) vectors approximates the spot-level target, which is precisely the property the auxiliary spot-consistency loss exploits (see [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency)).

## Dataset Wiring in Training and Performance Levers

`scripts/train.py` instantiates one `DS2CDataset` per split through `build_datasets()`, threading `neighb_degree` from the model config block and normalization flags from the `normalization` block into both train and val datasets ([train.py](scripts/train.py#L102-L174)). The `cell_gt_available` flag is read *per split*, so a workflow can train on Xenium ground-truth samples while validating on Visium samples — the dataset class handles both transparently. Standard PyTorch `DataLoader` wrappers add batch collation, worker parallelism, and pinned memory on CUDA hosts.

Sources: [train.py](scripts/train.py#L102-L174), [train.py](scripts/train.py#L177-L200)

Three levers control I/O behavior and class balance. The `preload_embeddings` path bulk-loads every unique patch `.npy` into a RAM dictionary at init (Visium mode only), trading memory for the elimination of per-step disk reads — with a reported RAM footprint at load time. The instance-level `cache` memoizes up to 1000 fully-assembled sample dicts, which primarily pays off with `num_workers=0` or high cache-hit epochs. Finally, `target_patches_per_sample` performs class-style re-sampling toward a fixed per-sample quota (undersampling without replacement when above target, oversampling *with* replacement when below), while `max_patches_per_sample` truncates oversized samples — both are useful when training across samples of very different sizes, a concern that also arises in quality filtering ([Tile Quality Control Filters](14-tile-quality-control-filters)).

Sources: [dataloader.py](deepspot2cell/dataloader.py#L99-L134), [dataloader.py](deepspot2cell/dataloader.py#L198-L217), [dataloader.py](deepspot2cell/dataloader.py#L591-L592)

The utility module `utils_dataloader.py` contains auxiliary and partially legacy helpers — a pandas-query grid-neighbor finder (`compute_neighbors`), Leiden/AESTETIK-based spatial re-sampling with optional count smoothing (`spatial_upsample_and_smooth`), and generic pickle loaders. The dataset class itself carries a `spatial_upsample_and_smooth` stub marked "Not used for now", so these utilities should be treated as exploratory tooling rather than the active data path.

Sources: [utils_dataloader.py](deepspot2cell/utils/utils_dataloader.py#L65-L98), [utils_dataloader.py](deepspot2cell/utils/utils_dataloader.py#L112-L121), [dataloader.py](deepspot2cell/dataloader.py#L686-L689)

```mermaid
flowchart LR
    TR["train.py<br/>build_datasets()"] -->|"cfg → kwargs"| DS1["DS2CDataset (train)"]
    TR --> DS2["DS2CDataset (val)"]
    DS1 -->|"shares scalers,<br/>min/max stats"| DS2
    DS1 --> DL1["DataLoader"]
    DS2 --> DL2["DataLoader"]
    DL1 --> M["DeepSpot2Cell.forward(x, mask,<br/>context, context_mask, centroids)"]
    DL2 --> M
    M --> AGG["mean-of-Phi neighbor aggregation<br/>→ 3-block Rho input"]
```

Sources: [train.py](scripts/train.py#L102-L200), [model.py](deepspot2cell/model.py#L370-L371), [model.py](deepspot2cell/model.py#L454-L479)

## Key Takeaways and Where to Go Next

Three structural facts define this component. First, `DS2CDataset` is a **contract normalizer**: it converts heterogeneous per-technology artifacts into one fixed-shape tensor dictionary (`max_cells` padding, 7-row neighbor tensors), which is what allows a single model definition to serve Visium and Xenium. Second, its **neighbor context is deliberately simple** — a fixed hexagonal ring of foundation-model embeddings with filesystem-driven existence checks and masked mean aggregation downstream — pushing all spatial sophistication into representation quality rather than graph machinery. Third, its **normalization is inseparable from its targets**: the inspot-total cell divisor and the persisted scalers mean that any inference setup must reuse training-time statistics or risk silently incompatible outputs.

Sources: [dataloader.py](deepspot2cell/dataloader.py#L397-L602), [dataloader.py](deepspot2cell/dataloader.py#L604-L651)

For continued reading: the artifacts this class consumes are built in [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) and [Foundation Model Embedding Extraction](13-foundation-model-embedding-extraction), with filtering rules in [Tile Quality Control Filters](14-tile-quality-control-filters); the model side of the context channel continues in [Architecture Overview](7-architecture-overview); the training loop that drives this dataset is documented in [Lightning Training Workflow](17-lightning-training-workflow), statistics persistence in [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence), and every configurable knob referenced above is tabulated in [Configuration Reference](20-configuration-reference).
