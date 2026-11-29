

DeepSpot2Cell's training corpus is built from millions of image tiles cropped from whole-slide images, and every one of those tiles is a potential liability: background-dominated crops, debris fragments, and apoptotic tissue would silently corrupt the mapping the model learns between morphology and gene expression. Rather than adding a learned quality classifier, the repository enforces a layered suite of **deterministic, handcrafted QC filters** that run exclusively at preprocessing time — image-level visual checks, expression-level statistical checks, transcript-level confidence thresholds, and cell-morphology bounds in physical units. This page dissects each filter, its exact thresholds, and where it sits in the preprocessing funnel.

This page covers the QC mechanics inside `deepspot2cell/utils/utils_image.py`, `deepspot2cell/utils/utils.py`, and their invocation from both preprocessing entry points. For the surrounding crop-and-embed machinery, see [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing); for how QC-passed tiles are later consumed, see [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context).

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L62-L95), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L688-L690)

## The QC Funnel: Filtering Order and Design Philosophy

The core architectural decision is that **quality control is a preprocessing-time concern, not a training-time concern**. The `DS2CDataset` class in `dataloader.py` exposes sampling parameters (`max_patches_per_sample`, `target_patches_per_sample`) but no quality parameters whatsoever — by the time the training loop iterates, every record it touches has already survived the full QC gauntlet and been frozen into `.h5` and `.npy` artifacts. This means filtering happens **before** the expensive foundation-model embedding pass, so rejected tiles never consume GPU cycles.

The complete funnel, as verified in the Visium pipeline, applies gates in a deliberate order — cheap statistical filters first, geometric checks second, and the image-based visual gate only after the tile has been cropped and resized to model input resolution:

```mermaid
flowchart TD
    A[Spot / Cell enters pipeline] --> B{Expression QC<br/>min counts / min genes / MT fraction}
    B -- fail --> X1[Removed before WSI access]
    B -- pass --> C{Tissue containment<br/>centroid inside tissue mask}
    C -- outside --> X2[Skipped - no tissue context]
    C -- inside --> D{Cell area bounds<br/>6-400 um², resolution-normalized}
    D -- fail --> X3[Debris or merged-cell artifact removed]
    D -- pass --> E[Crop tile from WSI + LANCZOS resize to 224px]
    E --> F{Visual QC<br/>check_patch_quality}
    F -- fail --> X4[Background / non-H&E tile rejected]
    F -- pass --> G{Assignment QC<br/>cell-patch overlap ≥ 0.6,<br/>≥ 1 cell inside 55um spot}
    G -- fail --> X5[Spot has no cell-specific signal]
    G -- pass --> H[Embedding extraction + HDF5/NPY persistence]
```

Note the visual gate's exact position: the patch is cropped, explicitly resized with LANCZOS resampling to the target input size, converted back to a NumPy array, and *then* passed through `check_patch_quality` — so the QC verdict applies to precisely the pixels the foundation model would later see. Only after passing the visual gate does the code proceed to spatial cell-assignment logic and, eventually, the GPU-bound embedding call.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L655-L690), [dataloader.py](deepspot2cell/dataloader.py#L10-L40), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L828-L839)

## The Visual QC Gate: Foreground Ratio and H&E Color Signature

The tile-level visual filter is implemented as three small functions in `utils_image.py`, with defaults pinned as module-level constants (`DEFAULT_FOREGROUND_THRESHOLD = 50`, `DEFAULT_HSV_RATIO = 35`). The gate is a **two-stage cascade with short-circuit evaluation**: `check_patch_quality` first demands sufficient tissue content, and only for tiles that pass does it evaluate the color-signature check.

**Stage 1 — foreground_mask.** The tile is converted to grayscale, and OpenCV's inverted binary threshold at intensity 210 classifies pixels: anything darker than 210 is foreground (tissue), anything brighter is the white slide background. The tile passes only if at least `threshold`% (default 50%) of its pixels are foreground. The in-code comment documents the rationale: *"< 210 usually captures tissue vs bright white background"*.

**Stage 2 — hsv_filter.** Surviving tiles are converted to HSV color space and tested against a fixed window — hue ∈ (90, 180), saturation ∈ (8, 255), value ∈ (103, 255) — on OpenCV's 0–179 hue scale, which the code annotates as the range of "H&E colors" (hematoxylin blues through eosin pinks). The saturation floor of 8 is the subtle workhorse here: it excludes achromatic pixels (grays and whites have near-zero saturation), so washed-out or unstained regions fail even if their brightness would otherwise qualify. The tile passes if at least `required_ratio`% of pixels fall inside the window — and `check_patch_quality` raises this from the function default of 20% to `DEFAULT_HSV_RATIO = 35`.

| Check | Function | Metric | Pass condition | Default threshold |
|---|---|---|---|---|
| Tissue content | `foreground_mask` | % pixels with grayscale < 210 | ratio ≥ threshold | **50%** |
| H&E signature | `hsv_filter` | % pixels within HSV window | ratio ≥ required_ratio | **35%** (via `check_patch_quality`) |
| HSV hue window | (inside `hsv_filter`) | OpenCV H ∈ (90, 180) | fixed | not configurable |
| HSV saturation floor | (inside `hsv_filter`) | OpenCV S ≥ 8 | fixed | not configurable |

> [!TIP]
> The two-stage cascade is ordered so that Stage 2 (HSV conversion, the costlier color-space transform) only runs on tiles that already proved ≥ 50% tissue content — a failed Stage 1 returns `False` immediately. If you retune thresholds, preserve this ordering: the foreground check is both cheaper and the more aggressive rejection filter on sparse slides.

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L62-L95), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L679-L690)

## Expression-Side QC: Statistical Filters on Spots and Cells

Image quality is only half the story — the *expression* side of each training pair gets its own statistical screen, and here the two platforms diverge. All thresholds are read from the dataset config with `config['data'].get(...)` fallbacks, so defaults apply when keys are absent (see [Configuration Files Primer](5-configuration-files-primer) and [Configuration Reference](20-configuration-reference)).

**Visium spot filters** run on the `AnnData` object before any image work: a minimum total-count floor (`min_spot_counts`, default 100) via `sc.pp.filter_cells`, a minimum unique-gene floor (`min_spot_genes`, default 50), and an optional apoptotic-tissue guard (`max_mt_fraction`, default 0.30) that drops spots where more than 30% of counts originate from `MT-`/`MTRNR` genes. The mitochondrial fraction is deliberately computed *before* gene subsetting, and the code notes these genes are excluded from the master list anyway — MT content is used purely as a QC signal, never as a training target.

**Xenium cell filters** operate on per-cell aggregated transcript vectors and add two dimensions Visium lacks: an upper-count bound (`max_cell_counts`, defaulting to the **auto-computed 99.5th percentile** of the current sample when unset — a per-sample adaptive outlier guard) and a **noise-fraction** check (`max_noise_fraction`, default 0.05). The noise fraction leverages the fact that Xenium runs include control probes: noise transcripts (`BLANK`, `NEGCONTROL`, etc.) are retained alongside biological ones specifically to compute `noise_frac = noise / (bio + noise)` per cell, then cells exceeding 5% are dropped.

| Layer | Platform | Config key | Default | Targets |
|---|---|---|---|---|
| Min total counts | Visium spot | `min_spot_counts` | 100 | Empty/ambient spots |
| Min unique genes | Visium spot | `min_spot_genes` | 50 | Low-complexity spots |
| Max MT fraction | Visium spot | `max_mt_fraction` | 0.30 | Apoptotic/dying tissue |
| Transcript QV | Xenium | `qv_thr` | 20 | Low-confidence transcript calls |
| Min cell counts | Xenium cell | `min_cell_counts` | 15 | Empty segmentations |
| Min genes per cell | Xenium cell | `min_genes_per_cell` | 10 | Spurious segmentations |
| Max cell counts | Xenium cell | `max_cell_counts` | auto (99.5th pct) | Doublets/outlier cells |
| Max noise fraction | Xenium cell | `max_noise_fraction` | 0.05 | Cells dominated by control probes |

The transcript-level gate runs earliest in the Xenium pipeline: `qv_thr` (set to 20 in the example config) is applied to the raw `st.transcript_df` before any aggregation, retaining only transcripts with quality value strictly greater than the threshold. Gene-name artifact filtering is handled by `is_artifact` in `utils.py`, a prefix matcher that flags technical probes (`BLANK`, `NEGCONTROL`, `UNASSIGNED`, `DEPRECATED`, `ANTISENSE`), mitochondrial noise (`MT-`, `MTRNR`), and ribosomal genes (`RPS`, `RPL`) — the Xenium script applies it as a boolean column mask to drop artifact genes from the expression matrix outright, while simultaneously using it to *tag* (rather than drop) noise transcripts for the noise-fraction computation above.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L323-L375), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L268-L306), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L359-L406), [utils.py](deepspot2cell/utils/utils.py#L33-L41), [dataset.example.yaml](configs/dataset.example.yaml#L13)

## Cell Morphology Filtering in Physical Units

Between expression QC and the visual tile gate sits a morphological filter applied to segmented cell polygons. Both pipelines reject cells whose polygon area falls outside `[min_cell_area_um2, max_cell_area_um2]` — defaults of **6 μm² and 400 μm²** — with the in-code rationale: *"removes debris fragments (too small) and merged-cell artifacts (too large)"*.

The implementation detail that matters is **resolution normalization**. Segmentation masks are in pixel coordinates, but slide scans vary in microns-per-pixel; the scripts therefore convert each polygon's pixel area to physical units using the slide's estimated resolution from metadata (`pixel_size_um_estimated`, defaulting to 0.5 μm/px): `cell_area_um2 = cell_area * (um_per_px ** 2)`. A fixed pixel-area threshold would behave inconsistently across scanners; the μm² formulation makes the filter physically invariant. Each rejection increments a dedicated counter (`cells_filtered_area_small` / `cells_filtered_area_large`) for the audit trail.

The same physical-units philosophy governs the minimum crop size (`min_cell_context_um`, default 36 μm), ensuring every embedded cell tile contains at least that much spatial context regardless of scan resolution. Crucially, this morphology filter runs *before* `crop_tile` and the batched embedding call — consistent with the funnel's cost-ordering principle: no GPU work is spent on debris.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L477-L530), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L296-L318), [dataset_creation_xenium.py](dataset_creation_xenium.py#L412-L414)

## How the Modules Interact

The QC system has a clean dependency structure: a small pure-function library consumed by two platform-specific orchestration scripts, all parameterized from one YAML document, all reporting into per-sample JSON statistics:

```mermaid
flowchart LR
    subgraph config["Configuration"]
        YAML[dataset.yaml<br/>qv_thr, min_spot_counts,<br/>min_cell_area_um2, ...]
    end
    subgraph lib["Shared QC primitives"]
        UI[utils_image.py<br/>foreground_mask / hsv_filter /<br/>check_patch_quality]
        U[utils.py<br/>is_artifact / clean_gene_string]
    end
    subgraph scripts["Orchestration (preprocessing only)"]
        V[dataset_creation_visium.py<br/>spot + cell QC funnel]
        X[dataset_creation_xenium.py<br/>transcript + cell QC funnel]
    end
    subgraph out["QC-passed artifacts"]
        H5[expressions.h5<br/>per-patch groups]
        NPY[embeddings/*.npy<br/>stacked embeddings]
        JSON[preprocessing_stats/*.json<br/>thresholds + removal counts]
    end
    YAML --> V & X
    UI --> V & X
    U --> X
    V --> H5 & NPY & JSON
    X --> H5 & NPY & JSON
    H5 & NPY --> DS[DS2CDataset<br/>training-time, no re-filtering]
```

The Xenium script imports the same `check_patch_quality` gate from `utils_image.py` alongside the `is_artifact` predicate — sharing one visual-QC implementation across both platforms rather than duplicating platform-specific heuristics. The Visium spot loop shows the canonical invocation pattern (`if not check_patch_quality(patch_img): patches_visual_filtered += 1; continue`), executed on the resized 224×224 tile before any geometry assignment or embedding computation.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L31-L32), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L23-L24), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L688-L690)

## Audit Trail: Persistent QC Statistics

Every rejection is instrumented, and the counts — together with the exact thresholds in effect — are serialized to `{output_dir}/{experiment}/preprocessing_stats/{sample_id}_stats.json`. The `qc_thresholds` block records `min_spot_counts`, `min_spot_genes`, `max_mt_fraction`, `min_cell_area_um2`, and `max_cell_area_um2`, while sibling keys record pre/post spot counts and per-filter removal tallies (`qc_spots_min_counts_removed`, `qc_spots_mt_removed`, `qc_cells_area_small_removed`, ...) plus MT-fraction distribution statistics (mean/median/max). The visual gate contributes its own `visual_qc_filtered` counter, echoed in the console summary alongside outside-tissue, no-cells, and no-inner-cells counts, culminating in `TOTAL SAVED PATCHES`.

This persistence design has two practical consequences. First, QC outcomes are *reproducible and diffable* across experiments: a change in any threshold is self-documenting in every sample's stats file. Second, it enables cheap sanity checks before training — if `visual_qc_filtered` suddenly spikes on a new batch of slides, the problem is slide preparation, not the model. The `is_xenium: 0.` flag in the stats schema also lets downstream tooling distinguish Visium-sourced QC reports from Xenium ones.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L846-L906), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L400-L406)

## Design Rationale: Deterministic Filters Before Deep Embeddings

Why handcrafted thresholds instead of a learned tile-quality model? The choice trades some recall flexibility for three properties that matter enormously at preprocessing scale: determinism (identical tiles always get identical verdicts, no model drift), zero GPU cost (filters run with OpenCV on CPU inside the crop loop), and interpretability (each rejection maps to a nameable failure mode). The cost argument is strongest in context — the foundation-model embedding pass is the single most expensive stage of preprocessing, and QC gates sit strictly upstream of it.

| Aspect | Deterministic visual/statistical filters (this design) | Learned quality classifier |
|---|---|---|
| Cost per tile | Millisecond CPU ops (threshold + HSV) | Forward pass through a network |
| Determinism | Exact, reproducible verdicts | Model-version-dependent drift |
| Interpretability | Each failure maps to a named threshold | Opaque score, needs calibration set |
| Coverage | Narrow: background, staining, debris, counts | Broad: could catch folds, blur, markers |
| Maintenance | Retune constants in config | Requires labeled data + retraining |
| GPU embedding savings | Full — gates run before model calls | Only if placed upstream of embeddings |

> [!TIP]
> The auto-computed `max_cell_counts` (99.5th percentile per sample) is the one adaptive threshold in an otherwise fixed system — it handles the reality that transcript-count distributions differ drastically across tissue types. When porting this QC suite to a new platform, prefer adaptive percentile-based bounds for count-like metrics and keep visual thresholds fixed, since staining appearance is more stable across samples than expression magnitudes.

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L62-L95), [dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L362-L371)

## What QC-Passed Tiles Feed, and Where to Go Next

A tile that survives the funnel is persisted as a compressed HDF5 group (spot expression in master gene order, cell IDs tagged `_in`/`_out` relative to the 55 μm spot, normalized centroids and bounding boxes) plus a stacked `.npy` embedding file whose first row is the spot embedding and subsequent rows are its constituent cell embeddings. The gene axis those expressions live on is itself shaped by `is_artifact` — the full story of how the master gene list is assembled is covered in [Hybrid Gene List Construction](15-hybrid-gene-list-construction). How the `DS2CDataset` then reassembles neighbor context from these QC-passed records — with no re-filtering — is detailed in [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context).

For the end-to-end preprocessing orchestration these filters live inside, continue with [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) and [Foundation Model Embedding Extraction](13-foundation-model-embedding-extraction); for the complete catalog of every QC-related config key, finish with [Configuration Reference](20-configuration-reference).
