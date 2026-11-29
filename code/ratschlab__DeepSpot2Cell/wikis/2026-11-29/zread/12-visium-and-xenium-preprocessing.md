

This page explains how DeepSpot2Cell converts raw spatial transcriptomics slides — H&E-stained whole-slide images (WSIs) plus gene expression data — into the paired training corpus consumed by the model: per-spot image tiles, per-cell morphology embeddings, and their expression matrices. Two parallel entry-point scripts implement the pipeline, one per platform: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L1-L992) for Visium and [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L1-L879) for Xenium. They share geometry, QC, and embedding utilities from `deepspot2cell/utils/` and produce a common HDF5 + NumPy artifact format, so downstream training code treats both platforms identically. For the tutorial walkthrough of this stage, see [Tutorial Notebook Series](3-tutorial-notebook-series).

The defining idea of the whole stage is the **spot patch**: a 112 μm square of H&E tissue centered on a 55 μm "spot" region, annotated with the segmentation polygons of nearby cells, their bounding boxes and centroids (normalized to patch coordinates), and ground-truth expression vectors for both the spot and each cell. Everything in these scripts exists to build, filter, and serialize that unit.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L268-L315), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L202-L237)

## Pipeline at a Glance

Both scripts follow the same nine-stage skeleton. The branch points — where the platforms genuinely differ — are resolution defaults, spot enumeration (real vs. synthetic), cell ground truth (zeros vs. real transcript counts), and spot ground truth (measured counts vs. transcript-derived pseudo-counts).

```mermaid
flowchart TD
    A["iter_hest(HEST samples)"] --> B["1. Resolution normalization<br/>um/px → pixel geometry"]
    B --> C["2. Gene harmonization<br/>standardize + artifact filter + master list"]
    C --> D["3. Expression QC<br/>Visium: spot filters · Xenium: cell filters"]
    D --> E["4. Tissue mask from GeoJSON contours"]
    E --> F["5. Load WSI (pyvips) + cell segmentations"]
    F --> G["6. Cell loop: crop 36μm+ square → resize 224px → batch embed"]
    G --> H["7. Build cKDTree over cell centroids"]
    H --> I["8. Spot loop<br/>Visium: real spots · Xenium: hex grid @ 100μm"]
    I --> J["Crop 112μm context patch + visual QC"]
    J --> K["Cell-patch matching<br/>intersection ≥ 0.6 · tag _in/_out vs 55μm spot"]
    K --> L["9. Assemble ground truth<br/>spot_expression + cell_expressions"]
    L --> M[("expressions.h5<br/>per-patch groups")]
    L --> N[("embeddings/{model}/patch.npy<br/>fp16 stack")]
    L --> O[("preprocessing_stats/{sample_id}.json")]
```

Each stage is idempotent at the sample level: before doing any work, `process_sample` checks whether `{sample_id}_expressions.h5` already exists and skips the sample if so, and the `__main__` block performs the same check across the whole split before loading the morphology model.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L268-L278), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L202-L210), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L941-L954)

## Platform Comparison

Because both scripts converge on one artifact format, it is easiest to understand them through their differences. This table is the map for the rest of the page.

| Dimension | Visium path | Xenium path |
|---|---|---|
| Entry script | `dataset_creation_visium.py` | `dataset_creation_xenium.py` |
| Default resolution | 0.5 μm/px (`pixel_size_um_estimated`) | 0.2125 μm/px |
| Transcript data | Not loaded (`load_transcripts=False`) | Required (`load_transcripts=True`) |
| Spot enumeration | Real Visium spots via `array_row`/`array_col` | Synthetic hexagonal grid, 100 μm center-to-center |
| Cell segmentation | CellViT++ GeoJSON (custom), HEST fallback | HEST `xenium_nucleus` shapes |
| Cell ground truth | Zero-filled dummy matrix | Real per-cell transcript counts |
| Spot ground truth | Measured spot-level expression | Pseudo-counts from transcript KDTree bincount |
| Expression QC target | Spots (counts, genes, MT fraction) | Cells (counts, genes, max counts, noise fraction) |
| Save guard on patch | Skips spots with zero in-spot cells | Skips patches with spot expression sum < 10 |

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L976-L992), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L872-L878)

## Stage 1: Micron-Based Resolution Normalization

Slides arrive at different native resolutions, but the biology is defined in microns — a 55 μm spot is 55 μm on every slide. Both scripts therefore read `pixel_size_um_estimated` from the sample metadata and convert every physical quantity into platform-specific pixel counts at runtime: the 112 μm context patch becomes `crop_size_px = target_context_um / um_per_px`, and the 55 μm spot becomes `spot_diameter_px = spot_diameter_um / um_per_px` ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L297-L318), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L221-L237)). This is why a single config can serve both platforms while the pixel geometry adapts per sample; the parameters `target_input_size_px` (224), `target_context_um` (112), `spot_diameter_um` (55), and `min_cell_context_um` (36) are read with config-driven defaults in both scripts.

Xenium additionally derives `min_cell_crop_px` from the same micron math at the top of its setup, while Visium computes the equivalent inside its cell loop — functionally identical, structurally different. The final tile fed to the morphology model is always resized to `target_input_px` (224×224) with LANCZOS resampling, decoupling the model's input size from the physical field of view.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L300-L318), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L221-L237), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L552-L557)

## Stage 2: Gene Harmonization

Ground truth vectors must be directly comparable across samples, platforms, and eventually the model's output head. Three mechanisms cooperate here. First, `standardize_gene_names` rewrites `var_names` from `SYMBOL`/`gene_name` columns, strips byte-string artifacts and `GRCH38_` prefixes via `clean_gene_string`, and enforces uniqueness ([utils.py](deepspot2cell/utils/utils.py#L22-L56)).

Second, the Xenium path drops artifact genes from the AnnData before anything else, using `is_artifact` — a prefix filter covering technical probes (`BLANK`, `NEGCONTROL`, `UNASSIGNED`, `DEPRECATED`, `ANTISENSE`), mitochondrial RNA (`MT-`, `MTRNR`), and ribosomal genes (`RPS`, `RPL`) ([utils.py](deepspot2cell/utils/utils.py#L33-L41), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L239-L245)). Visium deliberately keeps MT genes until after QC: the mitochondrial fraction is computed as a *filtering signal* while those genes are still present, precisely because they are excluded from the master list later ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L328-L348)).

Third, both scripts load the pre-computed master gene list (`ordered_genes_file` from config) and build a `gene → master index` mapping so every expression vector has identical length and ordering. The Visium loader warns when sample/master overlap drops below 50% ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L102-L133)); the Xenium variant can regenerate the list on the fly via `order_genes` if the file is missing ([dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L91-L121)). How that master list is originally constructed is covered in [Hybrid Gene List Construction](15-hybrid-gene-list-construction).

Sources: [utils.py](deepspot2cell/utils/utils.py#L22-L56), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L328-L348), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L239-L302)

## Stage 3: Quality Control Filters

QC happens at two different granularities depending on what the platform can actually measure — this is the deepest conceptual divergence between the two scripts.

**Visium filters spots.** Per-spot total counts (`min_spot_counts`, default 100), unique genes (`min_spot_genes`, default 50), and mitochondrial fraction (`max_mt_fraction`, default 0.30) are applied via scanpy's `filter_cells` plus a manual MT mask, all before any image work ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L323-L375)).

**Xenium filters cells.** Cell-level transcript aggregation feeds a four-part filter: minimum counts per cell (`min_cell_counts`, 15), minimum detected genes (`min_genes_per_cell`, 10), an upper count bound auto-computed as the sample's 99.5th percentile when `max_cell_counts` is null, and a noise-fraction ceiling (`max_noise_fraction`, 0.05) computed from control-probe transcripts deliberately retained during transcript loading ([dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L359-L406)).

| Filter | Visium (spot-level) | Xenium (cell-level) | Config key | Default |
|---|---|---|---|---|
| Minimum total counts | ✔ `sc.pp.filter_cells(min_counts=...)` | ✔ vectorized check | `min_spot_counts` / `min_cell_counts` | 100 / 15 |
| Minimum unique genes | ✔ `sc.pp.filter_cells(min_genes=...)` | ✔ `np.count_nonzero` | `min_spot_genes` / `min_genes_per_cell` | 50 / 10 |
| Maximum counts | — | ✔ auto 99.5th percentile | `max_cell_counts` | None → auto |
| Mitochondrial fraction | ✔ ≤ 30% | folded into `is_artifact` | `max_mt_fraction` | 0.30 |
| Noise/control fraction | — | ✔ ≤ 5% | `max_noise_fraction` | 0.05 |

Both pipelines additionally apply a **morphological area filter** on segmentation polygons — cells under 6 μm² (debris) or over 400 μm² (merged-cell artifacts) are discarded, with counts accumulated per category for the stats report ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L477-L530), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L412-L481)).

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L323-L375), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L359-L406), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L477-L530)

## Stage 4: Tissue Mask Construction

Every downstream containment test (cell-in-tissue, spot-in-tissue) depends on a single shapely geometry built from `{data_folder}/tissue_seg/{sample_id}_contours.geojson`. `create_tissue_mask` parses GeoJSON polygon features, repairs invalid geometries with `buffer(0)` (falling back to `make_valid` where available), drops polygons that remain invalid, and unions the survivors — with a defensive per-polygon union loop if the batch `unary_union` fails ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L162-L211)). If no valid polygon survives, the sample is skipped entirely rather than silently producing background tiles. The same function exists verbatim in both scripts, a deliberate duplication that keeps each script self-contained.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L162-L211), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L386-L392), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L254-L256)

## Stage 5: Cell Segmentation and the Cell Embedding Loop

The WSI is loaded once into RAM via `pyvips` and randomly accessed with `crop_tile`, which converts a pyvips region into an RGB numpy array ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L394-L400), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L136-L142)). Segmentation sources differ:

- **Visium**: if `use_cellvit` is enabled and `cellvit_plus_seg/{sample_id}.geojson` exists, the raw JSON is read directly (bypassing GDAL), exploded from five class-grouped multipolygons into individual cell polygons, and assigned fresh IDs `cellvit_{i}` ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L402-L429)). Otherwise it falls back to whatever cell segmentation HEST ships with the sample ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L431-L470)).
- **Xenium**: nuclei polygons come from `st.get_shapes('xenium_nucleus', 'he')` with byte-string index decoding ([dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L258-L261)).

The cell loop then runs identically in both scripts. For each surviving cell it: fixes invalid geometry, checks the centroid against the tissue mask, applies the area filter, computes a square crop centered on the centroid sized to `max(cell_bbox_width, cell_bbox_height, min_cell_crop_px)` — at least 36 μm — crops it from the WSI, resizes to 224×224, and buffers it into a batch. When a batch fills, `process_batch` runs the morphology foundation model under `torch.inference_mode` with CUDA autocast, storing the resulting embedding back into a `cell_dict` entry that carries the polygon, centroid, area, bounds, normalized square bbox, and embedding ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L472-L598), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L431-L531)). Which foundation models are supported and how their embeddings are extracted belongs to [Foundation Model Embedding Extraction](13-foundation-model-embedding-extraction).

> [!TIP]
> Xenium's cell loop iterates only over cell IDs that survived transcript QC (`valid_cell_ids = list(cell_expr_dict.keys())`), and resolves geometry through a pre-built `cell_geom_dict` for O(1) lookup — the comment in code notes this fixed a 4-hour ETA bottleneck versus iterating 1.3M GeoDataFrame rows. Visium, having no transcript-attached cells, instead iterates all segmentation polygons and relies on later patch matching to decide relevance.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L402-L470), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L472-L606), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L268-L531)

## Stage 6: Spot Enumeration — Real Spots vs. Synthetic Hex Grid

This is where the two platforms take genuinely different routes to solve the same problem: producing a Visium-compatible lattice of 55 μm spots with 100 μm center-to-center spacing, because the model and dataset loader expect a uniform spot abstraction.

```mermaid
flowchart LR
    subgraph Visium["Visium: real lattice"]
        A1["adata.obs: array_row / array_col"] --> A2["patch_{row}_{col}_{sample_id}"]
        A2 --> A3["center = pxl_col/row_in_fullres"]
    end
    subgraph Xenium["Xenium: synthesized lattice"]
        B1["row_spacing = 100μm × √3⁄2"] --> B2["col offset = row % 2"]
        B2 --> B3["center = (col·c2c/2, row·row_spacing)"]
        B3 --> B4["patch_{row}_{col}_{sample_id}"]
    end
    A3 --> C["tissue containment → KDTree query (p=∞) → 112μm crop → visual QC"]
    B4 --> C
```

Visium reads `array_row`/`array_col` directly from `adata.obs` and warns loudly if they are missing, falling back to a pixel-grid quantization that would break the neighbor graph ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L635-L654)). Xenium, which has no native spot lattice, *manufactures* one: rows are spaced at `c2c × √3/2` pixels and alternate rows are shifted by half a column step, exactly reproducing Visium's hexagonal geometry over the Xenium slide ([dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L550-L601)). This design choice is why Xenium-derived data can train a model evaluated on true Visium slides — see [Virtual Single-Cell ST Problem](6-virtual-single-cell-st-problem) for the rationale.

Each candidate center is first tested against the tissue mask (out-of-tissue patches are counted and dropped), then a cell cKDTree — built once over all embedded cell centroids — returns nearby cells via `query_ball_point(..., r=patch_size, p=np.inf)`, i.e., a square bounding-box query whose radius matches the 112 μm patch, guaranteeing geometric completeness of the candidate set ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L600-L667), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L564-L618)).

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L609-L677), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L550-L636)

## Stage 7: Cell–Patch Matching and In/Out Tagging

For each surviving patch, the candidate cells pass through a three-gate geometric test. Gate 1 is a cheap bounding-box rejection against the patch rectangle. Gate 2 is the precision filter: the cell polygon must intersect the patch box with `intersection.area / cell_area ≥ 0.6` — a cell is only associated with a patch if at least 60% of its area lies inside, eliminating ambiguous half-cut cells at patch borders ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L699-L726), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L653-L669)). Xenium short-circuits gate 2 when the cell's bounding box is entirely inside the patch ([dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L662-L663)).

Gate 3 is not a filter but a *label*: a 55 μm circle (`Point(center).buffer(spot_radius)`) is drawn around the patch center, and each associated cell is tagged `cell_id_in` or `cell_id_out` depending on whether its centroid falls inside that circle ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L704-L732)). This tag travels through the pipeline into HDF5 and lets the training-time loss decide which cells are authoritative for a spot — see [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency). Finally, per-cell bounding boxes and centroids are re-expressed relative to the patch origin and normalized to [0, 1] ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L739-L750)).

Before matching, every patch image must clear `check_patch_quality` — a dual check requiring ≥ 50% non-background pixels and ≥ 35% of pixels within H&E HSV color ranges ([utils_image.py](deepspot2cell/utils/utils_image.py#L62-L95)). The full filter taxonomy is analyzed in [Tile Quality Control Filters](14-tile-quality-control-filters).

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L688-L754), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L629-L691), [utils_image.py](deepspot2cell/utils/utils_image.py#L62-L95)

## Stage 8: Ground-Truth Assembly — The Core Asymmetry

Here the two scripts produce structurally identical HDF5 payloads from epistemically different sources. This is the most important table on the page:

| Ground-truth slot | Visium | Xenium |
|---|---|---|
| `spot_expression` | Measured counts for the spot barcode, remapped into master gene order | `tx_kdtree.query_ball_point(center, spot_radius)` → `np.bincount` of gene indices within the 55 μm circle; patch skipped if total < 10 |
| `cell_expressions` | `np.zeros((n_cells, n_genes))` — placeholder | Real aggregated per-cell transcript count vectors, stacked in `cell_ids` order |
| Source of cell truth | None available (imputed at inference/benchmark time) | Direct measurement |

For Visium, the spot's AnnData row is extracted and re-indexed into the master gene order ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L756-L776)); the zero-filled `cell_expressions` matrix preserves array shape for format compatibility only ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L807-L815)). For Xenium, spot truth is *derived*: the transcript-level cKDTree (built early from all quality-passing, biological transcripts' `he_x`/`he_y` coordinates) is queried at the spot radius and a bincount over master-gene indices yields pseudo-spot expression ([dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L295-L310), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L697-L711)). Cell truth for Xenium comes from the earlier `groupby(['cell_id','feature_name'])` aggregation of cell-assigned transcripts ([dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L325-L357)).

A subtle but meaningful behavioral difference follows: Visium discards patches with zero `_in`-tagged cells ("model has nothing cell-specific to learn from", per the in-code comment), whereas Xenium has no such rule and instead discards patches whose derived spot expression totals fewer than 10 transcripts ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L778-L784), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L693-L711)).

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L756-L826), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L693-L745)

## Stage 9: Output Artifacts

Three artifacts per sample, all written incrementally to keep memory bounded:

**1. Expression HDF5** — `expressions{dataset_variant}/{sample_id}_expressions.h5`. One group per patch (named `patch_{row}_{col}_{sample_id}`), with sample-level attributes and gzip-compressed datasets:

| Dataset / attr | Type | Content |
|---|---|---|
| `spot_expression` | float32, `[n_master_genes]` | Spot ground truth (measured or pseudo) |
| `cell_expressions` | float32, `[n_cells, n_master_genes]` | Per-cell counts (real for Xenium, zeros for Visium) |
| `cell_ids` | string array | Tagged IDs (`..._in` / `..._out`) |
| `cell_centroids` | float32, `[n_cells, 2]` | Patch-normalized centroids |
| `cell_bbxs` | float32, `[n_cells, 4]` | Patch-normalized square bboxes |
| attrs | scalars | `spot_diameter`, `patch_size`, `um_per_px` |

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L807-L822), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L716-L734)

**2. Embedding stacks** — `embeddings{dataset_variant}/{model_name}/{patch_barcode}.npy`. A float16 matrix whose *first row is the spot's own morphology embedding* (from `get_spot_embs`) followed by one row per cell in `cell_ids` order — row *i + 1* of the `.npy` corresponds to entry *i* of the HDF5 `cell_ids` ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L827-L839), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L736-L745)). This positional contract is what the [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context) loader relies on.

**3. Statistics JSON** — `preprocessing_stats/{sample_id}_stats.json` in the experiment output directory. Both scripts record filter funnel counts (spots/cells in, per-filter removals, survivors), all QC thresholds in force, gene overlap percentage, the `cells_per_spot_distribution` histogram (51 bins, Visium only), and an `is_xenium` flag ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L860-L906), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L762-L805)). How these persisted statistics feed later normalization is covered in [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence).

Batch size is auto-tuned from VRAM at startup (`int(vram_gb * 32 / 14)` for GPUs over 13 GB, else 16), configurable via `processing.gpu_batch_size` / `processing.cpu_batch_size` ([dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L956-L967)).

> [!TIP]
> The H5 file is opened *before* the patch loop and flushed every 500 patches — combined with the existence-check resume logic, an interrupted multi-hour run loses at most a few hundred patches, not the whole sample. The embeddings `.npy` files, however, are written last per patch, so a crash mid-patch can leave an H5 group without its matching `.npy`.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L860-L909), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L762-L809), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L956-L976)

## Where This Data Goes Next

The preprocessing stage terminates in static artifacts; everything downstream consumes them read-only. For how those HDF5 groups and `.npy` stacks are turned into training tensors with neighbor context, continue to [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context). For a deeper look at the morphology encoders invoked inside `process_batch`, see [Foundation Model Embedding Extraction](13-foundation-model-embedding-extraction); for the patch-level image acceptance criteria, see [Tile Quality Control Filters](14-tile-quality-control-filters); and for how the master gene ordering used throughout this stage is first built, see [Hybrid Gene List Construction](15-hybrid-gene-list-construction).
