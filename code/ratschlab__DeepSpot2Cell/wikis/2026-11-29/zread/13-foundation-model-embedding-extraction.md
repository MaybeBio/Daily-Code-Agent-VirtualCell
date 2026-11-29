

DeepSpot2Cell never trains a vision backbone from scratch. Instead, every H&E image crop — whether a 55 μm Visium spot, a segmented single cell, or a Xenium nucleus context — is first converted into a fixed-length **morphology embedding** by a pre-trained pathology foundation model. This page documents exactly how that conversion works: the supported model registry, per-model weight loading, model-specific preprocessing, the batched GPU extraction loop, and how the same machinery is reused at inference time. Everything here lives in two files: `deepspot2cell/utils/utils_image.py` (model registry) and `deepspot2cell/dataset_creation_visium.py` (extraction orchestration).

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L150-L424), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L268-L598)

## Where Extraction Sits in the Data Pipeline

Extraction is the bridge between raw pixels and everything DeepSpot2Cell learns downstream. During preprocessing, `process_sample` loads a whole-slide image through `pyvips`, derives geometry from cell segmentations and spot coordinates, crops tiles, and pushes them through the foundation model in batches. The resulting embeddings are attached to a per-sample `cell_dict` (and spot tensors), which later feed the training dataset. The model and its preprocessing function are created once outside the sample loop and passed in as arguments, so all samples in a run share identical feature semantics.

```mermaid
flowchart TD
    A["WSI (.tif, pyvips)"] --> B["Geometry-driven crops<br/>(cell bboxes / spot context)"]
    B --> C["Square enforcement + resize<br/>to target_input_px (LANCZOS)"]
    C --> D["preprocess()<br/>model-specific normalization"]
    D --> E["morphology_model forward<br/>autocast fp16 + inference_mode"]
    E --> F["Token pooling<br/>CLS / CLS + mean-patch"]
    F --> G["CPU float tensors stored<br/>in cell_dict embeddings"]
```

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L268-L400), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L574-L598), [GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb](tutorials/GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb#L1-L61)

## The Model Registry: One Function, Ten Checkpoints

The single entry point for all morphology feature extraction is `get_morphology_model_and_preprocess(model_name, device, model_path=None)`. It returns a `(morphology_model, preprocess, feature_dim)` tuple: an eval-mode PyTorch module, a PIL-image-to-tensor preprocessing callable, and the embedding dimensionality. The `model_name` string comes straight from the dataset config (`model_name: phikonv2` in the example), and `model_path` points to local checkpoint files or HuggingFace-style directories. An unrecognized name raises a `ValueError` listing every supported key.

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L150-L164), [utils_image.py](deepspot2cell/utils/utils_image.py#L417-L424), [dataset.example.yaml](configs/dataset.example.yaml#L4-L5)

The registry spans three backend families: `timm`-constructed ViTs with locally loaded state dicts, HuggingFace `transformers` models behind thin wrapper classes, and torchvision CNN baselines. Note how the pooling strategy — and therefore the output dimensionality — differs per model:

| `model_name` | Backbone | Feature dim | Token / output strategy | Loader backend |
|---|---|---|---|---|
| `uni` | ViT-L/16 | 1024 | timm pooled output (head removed) | timm + strict `state_dict` |
| `uni2h` | ViT-giant/14, SwiGLU, 8 register tokens | 1536 | timm pooled output | timm + resolved weights file |
| `hoptimus0` | ViT-giant DINOv2 reg4 | 1536 | timm pooled output | timm + resolved weights file |
| `hoptimus1` | ViT-giant DINOv2 reg4, 1.1B params | 1536 | timm pooled output | timm (offline-built) |
| `phikon` | ViT-B | 768 | CLS token (`last_hidden_state[:, 0, :]`) | HF `ViTModel` in wrapper |
| `phikonv2` | ViT-L | 1024 | CLS token (+ `forward_features` for full token map) | HF `AutoModel` in wrapper |
| `midnight` | DINOv2-giant (kaiko-ai) | 3072 | CLS ⊕ mean of patch tokens, concatenated | HF `AutoModel` via `MidnightWrapper` |
| `inception` | Inception v3 | 2048 | `fc` → `Identity` | torchvision default weights |
| `resnet50` | ResNet-50 | 2048 | `fc` → `Identity` | torchvision default weights |
| `densenet121` | DenseNet-121 | 1024 | `classifier` → `Identity` | torchvision default weights |

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L169-L190), [utils_image.py](deepspot2cell/utils/utils_image.py#L197-L229), [utils_image.py](deepspot2cell/utils/utils_image.py#L234-L286), [utils_image.py](deepspot2cell/utils/utils_image.py#L291-L345), [utils_image.py](deepspot2cell/utils/utils_image.py#L348-L364), [utils_image.py](deepspot2cell/utils/utils_image.py#L369-L415)

Two wrapper patterns deserve attention. The Phikon models are wrapped in a local `MyModel` class that runs under `torch.no_grad()` and slices the CLS token from `last_hidden_state`; the `phikonv2` variant additionally exposes `forward_features`, which returns the entire token map when full attention context is needed. The `MidnightWrapper` implements the kaiko-ai authors' pooling recipe: it concatenates the CLS embedding with the mean of all patch embeddings (`tensor[:, 0, :]` + `tensor[:, 1:, :].mean(1)`), producing a 3072-dimensional vector from two 1536-dimensional halves.

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L300-L313), [utils_image.py](deepspot2cell/utils/utils_image.py#L327-L345), [utils_image.py](deepspot2cell/utils/utils_image.py#L28-L45)

## Weight Loading and Offline Portability

Checkpoint resolution is deliberately filesystem-flexible. `_resolve_weights_file` accepts either a direct weights file (`.bin` / `.pth` / `.safetensors`) or a HuggingFace-style directory, probing for `pytorch_model.bin` and `model.safetensors` first and then globbing for any `*.bin` or `*.pth`; if nothing matches, it raises a `FileNotFoundError` that prints the directory contents to speed up debugging. `_load_state_dict` then dispatches: `safetensors.torch.load_file` for `.safetensors`, otherwise `torch.load(..., weights_only=True)` as a safe unpickling default. The UNI v1 branch is the exception — it calls `torch.load` directly on `model_path`, expecting a raw file rather than a directory.

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L101-L134), [utils_image.py](deepspot2cell/utils/utils_image.py#L179-L181)

The HuggingFace-backed models (`phikon`, `phikonv2`, `midnight`) instead use `from_pretrained(model_path)` on a local directory, so they require the full HF directory layout. For the timm family, weight files are loaded with `load_state_dict(..., strict=True)` after the architecture is constructed from explicit kwargs — the H-optimus-1 branch notes this was changed deliberately to bypass the hf-hub network call.

> [!TIP]
> **Air-gapped clusters:** because timm models are constructed with `pretrained=False` plus explicit architecture kwargs and weights are resolved from local paths, embedding extraction runs fully offline. Keep the `model_path` directories intact on your compute nodes — there is no fallback download step.

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L263-L286), [utils_image.py](deepspot2cell/utils/utils_image.py#L293-L294), [utils_image.py](deepspot2cell/utils/utils_image.py#L320-L321)

## Per-Model Preprocessing and Normalization

Each registry entry pairs its model with an exact preprocessing pipeline, because foundation models are sensitive to normalization statistics. The file defines two shared constants reused across branches: `_BIOPTIMUS_NORMALIZE` (H-optimus family, mean `(0.707223, 0.578729, 0.703617)`, std `(0.211883, 0.230117, 0.177517)`) and `_IMAGENET_NORMALIZE` (UNI family, mean `(0.485, 0.456, 0.406)`, std `(0.229, 0.224, 0.225)`). Most ViT branches compose `ToTensor → Resize(224, antialias=True) → normalize`.

| Model branch | Preprocessing chain | Normalization stats |
|---|---|---|
| `uni`, `uni2h` | ToTensor → Resize(224, antialias) | ImageNet |
| `hoptimus0`, `hoptimus1` | ToTensor → Resize(224, antialias) | Bioptimus |
| `phikon`, `phikonv2` | HF `AutoImageProcessor` (`use_fast=True`), pixel values squeezed | defined by model's `preprocessor_config` |
| `midnight` | Resize(224) → CenterCrop(224) → ToTensor | `(0.5, 0.5, 0.5)` / `(0.5, 0.5, 0.5)` (Kaiko-specified) |
| `inception`, `resnet50`, `densenet121` | ToTensor → `weights.transforms(antialias=True)` | torchvision defaults for each weight set |

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L137-L147), [utils_image.py](deepspot2cell/utils/utils_image.py#L184-L188), [utils_image.py](deepspot2cell/utils/utils_image.py#L223-L227), [utils_image.py](deepspot2cell/utils/utils_image.py#L250-L254), [utils_image.py](deepspot2cell/utils/utils_image.py#L280-L284), [utils_image.py](deepspot2cell/utils/utils_image.py#L296-L298), [utils_image.py](deepspot2cell/utils/utils_image.py#L355-L360), [utils_image.py](deepspot2cell/utils/utils_image.py#L376-L379)

Because `preprocess` is an opaque callable from the caller's perspective, the safest contract is: it accepts a PIL RGB image and returns a CHW tensor. This is exactly how `process_batch` and `get_spot_embs` consume it, and it is also how the single-image `extract_embedding` helper works at inference time — swap models via config and the extraction code is untouched.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L60-L80), [utils_image.py](deepspot2cell/utils/utils_image.py#L638-L652)

## The Batched Extraction Loop

Inside `process_sample`, every surviving cell polygon becomes one embedding. The loop validates geometry (`fix_invalid_geometry`), keeps only cells whose centroid falls inside the tissue mask, applies area bounds (defaults: 6–400 μm², removing debris and merged-cell artifacts — details in [Tile Quality Control Filters](14-tile-quality-control-filters)), then crops a square around the centroid from the pyvips WSI. Crops are resized to 224×224 with LANCZOS resampling, appended to an in-memory batch, and the model fires every time the batch reaches `batch_size` (32 on GPU per the example config).

```mermaid
flowchart LR
    A["GeoJSON cell polygon"] --> B{"valid + non-empty?"}
    B -->|no| X["skip"]
    B -->|yes| C{"centroid in tissue mask?"}
    C -->|no| X
    C -->|yes| D{"area within<br/>min/max um2 bounds?"}
    D -->|no| X
    D -->|yes| E["pyvips crop_tile<br/>square bbox around centroid"]
    E --> F["resize to 224x224<br/>LANCZOS"]
    F --> G["accumulate batch"]
    G --> H{"batch full?"}
    H -->|no| G
    H -->|yes| I["process_batch<br/>→ embeddings"]
    I --> J["assign to cell_dict[id]"]
```

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L491-L561), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L574-L588), [dataset.example.yaml](configs/dataset.example.yaml#L24-L26)

`process_batch` is where precision and inference semantics are enforced. Each numpy patch is converted to PIL, non-square images are squared via `resize` to the larger side, tensors are cast to `float16` on CUDA (`float32` on CPU), stacked, and forwarded under `torch.autocast(device_type="cuda", dtype=torch.float16)` nested in `torch.inference_mode()`. Embeddings are detached and moved to CPU immediately, keeping GPU memory bounded across hundreds of thousands of cells. A parallel helper, `get_spot_embs`, applies the identical recipe to a single spot-context crop and squeezes the result to one vector; after the loop, `cell_dict` is filtered so only cells with non-`None` embeddings survive.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L60-L99), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L595-L598)

> [!TIP]
> **Precision reproducibility:** embedding values are computed in fp16 on CUDA but fp32 on CPU (`dtype = torch.float16 if device.type == "cuda" else torch.float32`). The two paths are not bit-identical — train and evaluate on the same device class, and avoid mixing GPU-preprocessed and CPU-preprocessed datasets for one experiment.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L68-L77), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L83-L87)

## Micron-Aware Cropping and Resizing

A distinctive design choice: crop geometry is computed in **microns**, not pixels, then converted using the slide's native resolution. `process_sample` reads `pixel_size_um_estimated` from the sample metadata (default 0.5 μm/px) and derives `crop_size_px = target_context_um / um_per_px` (112 μm of physical context) and `spot_diameter_px = spot_diameter_um / um_per_px` (55 μm), while the model input stays fixed at `target_input_px = 224`. Cells additionally enforce a dynamic minimum crop of `min_cell_context_um = 36.0` μm converted per slide. This makes tile contents resolution-invariant across scanners — two slides digitized at different μm/px produce tiles covering the same tissue area, only downsampled by different factors. The example YAML documents a pixel-based alternative (`spot_diameter_px`, `patch_size_px`), but `process_sample`'s micron-based keys are the authoritative path for Visium dataset creation.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L297-L318), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L472-L475), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L546-L557), [dataset.example.yaml](configs/dataset.example.yaml#L7-L11)

## Embeddings at Inference Time

The same registry serves trained-model inference. `predict_spot_spatial_transcriptomics_from_image_path` and `predict_cell_spatial_transcriptomics_from_image_path` crop tiles from a WSI on the fly, preprocess them, run `morphology_model` under `autocast` fp16 + `inference_mode`, and assemble embedding lists — `[X_spot, X_subspots, X_neighbors]` for spots or `[X_cell, X_neighbors]` for cells — that feed the expression predictor, whose outputs are inverse-transformed back to raw counts. Missing neighbors are padded with zero arrays before the forward pass.

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L488-L539), [utils_image.py](deepspot2cell/utils/utils_image.py#L542-L603)

For the single-cell API, `predict_spot2cell_from_image_paths` defines an inner `extract_embedding(image_path, ...)` that opens a file, squares it, preprocesses, and returns one embedding. Cell, spot, and neighbor embeddings are concatenated into a context tensor; crucially, missing neighbor files produce a zero embedding *and* a corresponding `True` in `context_mask`, so the attention-based model ([Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding)) knows to ignore them rather than treat silence as signal. Predictions are returned as a gene-name-keyed dictionary when a gene list is supplied.

Sources: [utils_image.py](deepspot2cell/utils/utils_image.py#L606-L679), [utils_image.py](deepspot2cell/utils/utils_image.py#L682-L699)

## Configuration and Usage Summary

Extraction behavior is driven by a handful of config keys, consumed either by the registry (`model_name`, `model_path`) or by `process_sample` (sizes, batches, thresholds). The full key inventory lives in [Configuration Reference](20-configuration-reference); the extraction-relevant subset is below.

| Key (under `data:` / `processing:`) | Role | Example value |
|---|---|---|
| `model_name` | Registry key selecting backbone + preprocessing | `phikonv2` |
| `model_path` | Local checkpoint file or HF-style directory | `/absolute/path/to/phikonv2` |
| `target_input_size_px` | Model input resolution after resize | `224` (code default) |
| `target_context_um` | Physical tissue context per crop | `112.0` μm (code default) |
| `spot_diameter_um` | Physical spot diameter for spot crops | `55.0` μm (code default) |
| `min_cell_context_um` | Minimum square crop around a cell | `36.0` μm (code default) |
| `min_cell_area_um2` / `max_cell_area_um2` | Cell polygon area QC before embedding | `6.0` / `400.0` (defaults) |
| `gpu_batch_size` / `cpu_batch_size` | Extraction batching | `32` / `8` |

Sources: [dataset.example.yaml](configs/dataset.example.yaml#L1-L27), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L300-L303), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L472-L479)

End-to-end usage mirrors the preprocessing notebook: instantiate the model once, then stream samples through `process_sample` (or invoke the CLI for larger datasets):

```python
from deepspot2cell.utils.utils_image import get_morphology_model_and_preprocess
model, preprocess, feature_dim = get_morphology_model_and_preprocess("phikonv2", device, model_path)

for i, st in enumerate(iter_hest(data_folder, id_list=samples_to_process, load_transcripts=True)):
    process_sample(samples_to_process[i], st, model, preprocess, device, batch_size, config)
```

```bash
python deepspot2cell/dataset_creation_visium.py --config <your_config.yaml>
```

Sources: [GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb](tutorials/GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb#L1-L61), [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L275-L277)

Processed samples are memoized: `process_sample` exits early when `{sample_id}_expressions.h5` already exists in `expressions{dataset_variant}/`, so re-running the script only fills gaps.

Sources: [dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L274-L277)

## Where to Go Next

Embedding extraction is one stage of the larger data pipeline. Continue with these pages:

- [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) — the full sample orchestration around extraction (gene standardization, expression H5 building).
- [Tile Quality Control Filters](14-tile-quality-control-filters) — the tissue-mask, area, and stain checks that decide *which* crops get embedded.
- [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context) — how stored embeddings are packaged into training samples with neighbor context.
- [Gene Embedding Prediction Head](10-gene-embedding-prediction-head) — how `feature_dim` flows into the model's input projection.
- [Configuration Reference](20-configuration-reference) — every config key, including the extraction ones summarized above.