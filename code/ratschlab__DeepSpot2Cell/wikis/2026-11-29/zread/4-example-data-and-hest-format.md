

DeepSpot2Cell ships a compact, ready-to-run sample dataset so you can execute the tutorials end-to-end before committing to full-scale preprocessing. This page explains what the bundled example data contains, how it follows the **HEST format** (a community standard for spatial transcriptomics + histology pairs), and how both the tutorials and the production preprocessing pipelines consume it. By the end, you will understand every file in `example_data/`, the metadata contract the code relies on, and how the same format scales from a 20 MB toy sample to the 8 TB HEST-1k corpus.

![DeepSpot2Cell architecture: cells, spot tiles, and neighbor tiles feed the model](https://github.com/ratschlab/DeepSpot2Cell/blob/main/figures/architecture.jpg?raw=true)

Sources: [example_data/README.md](example_data/README.md#L1-L12), [tutorials/README.md](tutorials/README.md#L1-L16)

## The Bundled Example: One Xenium Sample, Three Files

The example dataset represents a single Xenium spatial transcriptomics run identified as `ZEN38`, deliberately small so notebooks execute in minutes rather than hours. All three files share the same sample ID prefix, which is the convention you should follow when adding your own samples. The primary consumer is the inference tutorial, which reconstructs the model's expected inputs — a cell tile, the containing spot tile, and neighboring spot tiles — directly from these files.

| File | Format | Content | Used By |
|---|---|---|---|
| `data/h5ad/ZEN38.h5ad` | AnnData (HDF5) | Xenium single-cell gene expression matrix + pixel coordinates per spot | Inference tutorial, expression inspection |
| `data/image/ZEN38.jpg` | JPEG | H&E histology image (downsampled from full resolution) | Tile cropping in all tutorials |
| `data/meta/ZEN38.json` | JSON | Physical calibration: pixel size, spot diameter, inter-spot distance, full-resolution dimensions | Coordinate scaling in `notebook_utils.py` |

One subtlety worth knowing before you run anything: the metadata JSON is listed in the example README but absent from the checked-in `data/` tree alongside the h5ad and image. The tutorial utilities load it eagerly and raise a descriptive `FileNotFoundError` naming the exact expected path if it is missing, so treat all three files as a mandatory set.

Sources: [example_data/README.md](example_data/README.md#L1-L12), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L18-L24), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L106-L115)

## What Is the HEST Format?

[HEST](https://github.com/mahmoodlab/hest) (from Mahmood Lab) is the interchange format this repository standardizes on: it pairs a whole-slide H&E image with spatial transcriptomics data as an `AnnData` object, carrying spatial coordinates and platform metadata together. The repository's two preprocessing entry points both import HEST's official loader — `from hest import iter_hest` — meaning any dataset prepared per the HEST convention works without format conversion code.

```mermaid
flowchart LR
    A["HEST-1k<br/>(HuggingFace corpus)"] -->|"download"| B["data_folder/<br/>HEST layout"]
    B --> C["iter_hest()<br/>HEST loader"]
    C -->|"Xenium path<br/>load_transcripts=True"| D["Single-cell pipeline"]
    C -->|"Visium path<br/>load_transcripts=False"| E["Spot-level pipeline"]
    F["example_data/<br/>ZEN38 mini-sample"] -.->|"same conventions,<br/>consumed directly"| D
    D --> G["Training tensors"]
    E --> G
```

For beginners, the mental model is: **HEST is the container spec; `iter_hest` is the iterator that yields one sample object per slide.** The bundled ZEN38 sample follows the same conventions but is consumed directly by the tutorial utilities instead of through the HEST loader, keeping notebook dependencies light.

Sources: [deepspot2cell/dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L876-L878), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L981-L992), [README.md](README.md#L47-L58)

## Anatomy of the Example Files

### Metadata JSON: The Calibration Contract

The most error-prone part of spatial transcriptomics is mapping between physical units (micrometers) and image pixels, because every scanner produces images at different resolutions. The `ZEN38.json` metadata file is the calibration bridge, and `notebook_utils.py` defines a tolerant schema with fallback chains — multiple accepted key spellings per concept, tried in priority order.

| Concept | Accepted Keys (priority order) | Unit | Purpose |
|---|---|---|---|
| Full-resolution width | `fullres_px_width` → `fullres_width` | pixels | Compute JPEG→fullres scaling factor |
| Full-resolution height | `fullres_px_height` → `fullres_height` | pixels | Compute JPEG→fullres scaling factor |
| Pixel size | `pixel_size_um_embedded` → `pixel_size_um_estimated` → `pixel_size_um` | μm/px | Convert μm measurements to pixels |
| Spot diameter | `spot_diameter` (or pre-computed `spot_diameter_fullres`) | μm (or px) | Size of the 55 μm spot circle drawn on images |
| Inter-spot distance | `inter_spot_dist` | μm | Side length of the context tile cropped per spot |

The loader functions raise `ValueError` with specific messages when required keys are absent — for example, `_compute_spot_radius_fullres` computes `(spot_diameter / pixel_size_um) / 2` to get the spot radius in full-resolution pixels. Note that if `spot_diameter_fullres` exists it is used directly, bypassing the division.

> [!TIP]
> The fallback chains mean you can hand-craft this metadata JSON for your own samples with a minimal set of keys: `fullres_px_width`, `fullres_px_height`, `pixel_size_um`, `spot_diameter`, and `inter_spot_dist`. Everything else in the tutorial machinery derives from these five numbers.

Sources: [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L41-L70), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L33-L35)

### The AnnData File: Expression Plus Coordinates

`ZEN38.h5ad` is a standard `AnnData` object: a cell-by-gene matrix in `adata.X` with gene names in `adata.var_names`. What makes it spatial is the pixel coordinate pair carried in `adata.obs`. The tutorial accessor accepts two naming conventions, checked in order: Visium-style `pxl_row_in_fullres`/`pxl_col_in_fullres`, falling back to Xenium-style `y_pixel`/`x_pixel`. If neither pair exists, a `ValueError` identifies the missing columns explicitly.

This dual convention is intentional — the same accessor serves both platforms the repository supports, so the format you saw for Visium samples on HEST-1k will also work here. In the preprocessing pipelines the analogous field access is `st.adata`, with per-spot quality attributes (like computed mitochondrial fraction) written back into `st.adata.obs` during Visium filtering.

Sources: [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L72-L83), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L287-L341)

## How the Tutorials Consume the Example Data

The inference pathway in `notebook_utils.py` is the clearest demonstration of why the format matters: it turns three static files into the exact three-part input the model architecture expects — cell tiles, the main spot tile, and neighbor spot tiles. The flow below traces that transformation:

```mermaid
flowchart TD
    M["ZEN38.json<br/>(pixel size, spot diameter,<br/>inter-spot distance, fullres dims)"] --> S
    H["ZEN38.h5ad<br/>(expression + pxl coords)"] --> S
    I["ZEN38.jpg<br/>(downsampled H&E)"] --> S
    S["Compute scaling:<br/>image_size / fullres_dims"] --> R["Derive spot radius &<br/>tile side in image pixels"]
    R --> N["Select spot #222 + 6 nearest<br/>neighbors by Euclidean distance"]
    N --> C1["Crop spot tile → outputs/spot_222.png"]
    N --> C2["Crop 6 neighbor tiles → outputs/neighbor_N.png"]
    N --> C3["Crop 5 cell tiles → outputs/cell_N.png"]
    C1 & C2 & C3 --> E["Foundation-model embeddings<br/>per tile"]
    E --> P["_forward_superspot:<br/>cells + context →<br/>per-cell gene predictions"]
```

Neighbor selection is simple geometry: distances from the anchor spot to all others are computed in full-resolution pixel space, sorted, and the nearest six are kept. Tiles are then cropped as squares centered on each spot, clamped to image boundaries. Missing neighbor tiles degrade gracefully — the prediction wrapper substitutes zero-vectors with a boolean mask flag rather than crashing, which you can observe in the context-mask construction.

> [!TIP]
> The hardcoded `SPOT_INDEX = 222` and the five `CELL_BBOXES` in `notebook_utils.py` pin the tutorial to a reproducible region of ZEN38 — spot 222 is simply the 222nd row of the AnnData object. Change `SPOT_INDEX` and the same pipeline visualizes and predicts for any other spot, as long as you supply matching cell bounding boxes.

Sources: [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L26-L29), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L200-L248), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L88-L103), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L281-L291)

## Scaling Up: HEST-1k Directory Layout for Preprocessing

When you move from the tutorial sample to real training data, you download from [HEST-1k](https://huggingface.co/datasets/MahmoodLab/hest) and point `data_folder` in your dataset config at the download root. The preprocessing scripts then expect a specific subdirectory structure, assembled by HEST's own tooling during download:

| Path Pattern | Content | Consumed By |
|---|---|---|
| `{data_folder}/wsis/{sample_id}.tif` | Full-resolution H&E whole-slide image | Both pipelines (loaded via `pyvips`) |
| `{data_folder}/metadata/{sample_id}.json` | Per-sample calibration, key `pixel_size_um_estimated` | Resolution normalization (μm→px conversion) |
| `{data_folder}/tissue_seg/{sample_id}_contours.geojson` | Tissue region polygons | Tissue mask filtering |
| `{data_folder}/cellvit_plus_seg/{sample_id}.geojson` | CellViT++ cell segmentation (optional) | Visium pipeline cell shapes; falls back to HEST built-in segmentation |

The `iter_hest(data_folder, id_list=..., load_transcripts=...)` call signature encodes the platform split: Xenium samples load `load_transcripts=True` to expose the raw `st.transcript_df` (columns `qv`, `feature_name`, `cell_id`, `he_x`, `he_y` used for spot-level expression aggregation), while Visium samples set `load_transcripts=False` since spot-level expression already lives in `st.adata`. Cell nuclei shapes for Xenium arrive via `st.get_shapes('xenium_nucleus', 'he')` — segmentation polygons registered onto the H&E coordinate system.

A practical detail for resolution normalization: when `pixel_size_um_estimated` is missing from metadata, the Xenium pipeline defaults to 0.2125 μm/px and the Visium pipeline to 0.5 μm/px, then converts the physical targets (112 μm context, 55 μm spot diameter) into pixel crop sizes. The example config expresses these as `spot_diameter_px: 160` / `patch_size_px: 224` or, equivalently, micron-based values `spot_diameter: 55.0` / `patch_size: 110.0`.

Sources: [deepspot2cell/dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L218-L258), [deepspot2cell/dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L268-L313), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L294-L318), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L386-L457), [configs/dataset.example.yaml](configs/dataset.example.yaml#L1-L27)

## Common Pitfalls for First-Time Users

Working with spatial data formats surfaces a few predictable failure modes. The table below maps symptoms to root causes in this repository's expectations, all verified in the code paths above:

| Symptom | Root Cause | Fix |
|---|---|---|
| `FileNotFoundError: Expected metadata file ... ZEN38.json` | Metadata JSON absent from `example_data/data/meta/` | Restore all three ZEN38 files as a set |
| `ValueError: Metadata missing full-resolution dimensions` | JSON uses key spellings outside the accepted fallback chains | Rename keys to match the schema table above |
| `ValueError: AnnData object missing pixel coordinate columns` | h5ad lacks both Visium- and Xenium-style coordinate columns | Add `pxl_row_in_fullres`/`pxl_col_in_fullres` to `adata.obs` |
| Crops appear misaligned with spots on the image | JPEG resolution differs from `fullres_px_*` values in metadata | Verify full-resolution dimensions match the original slide |
| `FATAL: WSI not found at ...` in preprocessing | HEST-1k folder incomplete relative to `data_folder` | Confirm `wsis/{sample_id}.tif` and `metadata/`, `tissue_seg/` siblings |

Sources: [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L45-L48), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L106-L115), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L394-L399)

## Where to Go Next

You now know the data contract end to end. The natural reading order from here:

- Run the notebooks hands-on: [Tutorial Notebook Series](3-tutorial-notebook-series)
- Understand the YAML keys you will edit when swapping in real data: [Configuration Files Primer](5-configuration-files-primer)
- Go deeper into how HEST samples become training tensors: [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing)
- Trace the model side of the tile inputs you just saw cropped: [Architecture Overview](7-architecture-overview)
