

The Tutorial Notebook Series is DeepSpot2Cell's hands-on onboarding path for beginner developers. It consists of three sequential Jupyter notebooks in the `tutorials/` directory that walk through the complete lifecycle of the framework: **building training tensors** from spatial transcriptomics slides, **training** the DeepSpot2Cell model, and **running inference** to predict gene expression from raw H&E image crops. Rather than reading about architecture in the abstract, you execute every stage yourself using the bundled `example_data/` assets and the shared helper module `notebook_utils.py`.

The series is deliberately minimal — each notebook is a handful of cells that call into the library's public API — so it is best treated as a *guided execution path* through the repository, not a replacement for the deeper reference pages. This page dissects exactly what each notebook does, what files it touches, what artifacts it produces, and where the sharp edges are for a first-time runner.

Sources: [tutorials/README.md](tutorials/README.md#L1-L14), [README.md](README.md#L31-L41)

## The Series at a Glance

The three notebooks form a strict pipeline: each stage consumes the outputs (or configuration) of the previous one. Preprocessing converts HEST-format spatial transcriptomics samples into embedding tensors and expression files on disk; training reads those tensors to fit a Lightning module; inference loads the trained checkpoint and predicts expression directly from H&E crops of the example Xenium slide.

```mermaid
flowchart LR
    subgraph N1["Notebook 1 — Preprocessing"]
        A[HEST dataset\nZEN38.h5ad + ZEN38.jpg] --> B["process_sample()\npatch + cell embeddings\nexpression H5 files"]
    end
    subgraph N2["Notebook 2 — Training"]
        B --> C["DS2CDataset\n(phikonv2 features)"]
        C --> D["Lightning Trainer\nEarlyStopping +\nModelCheckpoint"]
        D --> E["best-val.ckpt"]
    end
    subgraph N3["Notebook 3 — Inference"]
        F["example_data H&E crops\nvia get_example_spot_context()"] --> G["Morphology model\nembeddings"]
        G --> H["DeepSpot2Cell\n_forward_superspot()"]
        H --> I["Top-10 predicted genes\nper cell"]
        E --> H
    end
```

The overall modeling context for what these notebooks train and run is summarized in the repository's architecture figure — the model consumes cell tiles, spot tiles, and neighbor spot tiles during training, which is precisely the data shape the preprocessing notebook materializes:

![DeepSpot2Cell architecture](https://github.com/ratschlab/DeepSpot2Cell/blob/main/figures/architecture.jpg?raw=true)

| Notebook | File | Core Question Answered | Key Library Entry Points | Primary Outputs |
|---|---|---|---|---|
| 1. Preprocessing | `GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb` | How do raw HEST slides become training tensors? | `process_sample`, `get_morphology_model_and_preprocess`, `iter_hest` | Patch/cell embeddings + expression H5 files per sample |
| 2. Training | `GettingStartedWithDeepSpot2Cell_2_training.ipynb` | How do I fit DeepSpot2Cell on those tensors? | `DS2CDataset`, `DeepSpot2Cell`, Lightning `Trainer` | `results/checkpoints/best-val.ckpt` |
| 3. Inference | `GettingStartedWithDeepSpot2Cell_3_inference.ipynb` | How do I predict expression from H&E crops? | `DeepSpot2Cell.load_from_checkpoint`, `get_example_spot_context` | Gene-to-value dictionaries, saved tile PNGs, annotated figure |

Sources: [tutorials/README.md](tutorials/README.md#L3-L5), [GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb](tutorials/GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb#L8-L51), [GettingStartedWithDeepSpot2Cell_2_training.ipynb](tutorials/GettingStartedWithDeepSpot2Cell_2_training.ipynb#L8-L34), [GettingStartedWithDeepSpot2Cell_3_inference.ipynb](tutorials/GettingStartedWithDeepSpot2Cell_3_inference.ipynb#L8-L49)

## Environment Setup Before Running

The notebooks assume you have installed the repository in editable mode from the project root: `pip install -e .` (per the tutorials README). For a full reproduction-grade setup, the root README recommends the conda route: `conda env create -f environment.yaml`, `conda activate deepspot2cell`, then `pip install -e .`. The environment pins **Python 3.10** and **PyTorch ≥ 2.2.0** with CUDA 12.4 by default (removable for CPU-only machines), plus the spatial-biology stack (`anndata`, `scanpy`) and image tooling (`pyvips`, `shapely`) that the preprocessing stage depends on.

One non-obvious detail: the preprocessing notebook's first code cell executes `os.chdir('../')`, switching the working directory from `tutorials/` to the repository root. This means the notebooks are written to be launched **from inside the `tutorials/` directory** — running them from the repo root would break the relative import of `notebook_utils` in Notebook 3 and duplicate the `chdir` effect. Launching with `jupyter lab` or `jupyter notebook` from `tutorials/` is the safe pattern.

Sources: [tutorials/README.md](tutorials/README.md#L7-L14), [README.md](README.md#L23-L29), [environment.yaml](environment.yaml#L1-L19), [GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb](tutorials/GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb#L22)

## Notebook 1 — Preprocessing HEST Data into Training Tensors

Notebook 1 ("DeepSpot2Cell Data Preprocessing") demonstrates three things: loading HEST datasets, extracting morphology features from histology images, and processing spot-level expression data. Its imports reveal the exact workflow components — `process_sample` from `deepspot2cell.dataset_creation_visium` (the per-sample orchestration function), `get_morphology_model_and_preprocess` from `deepspot2cell.utils.utils_image` (the pathology foundation-model loader), and HEST's `iter_hest` iterator. The notebook defines a `dataset_variant = "_v1"` suffix and a `data_folder` path, then instantiates a morphology model with `get_morphology_model_and_preprocess(model_name, device, model_path=...)` — the factory function whose supported backbones include `phikonv2` (ViT-L, 1024-dim), `uni`, `uni2h`, `hoptimus0/1`, `phikon`, `inception`, `resnet50`, and `densenet121`.

The main execution cell is a compact loop: it streams samples with `iter_hest(data_folder, id_list=samples_to_process, load_transcripts=True)` wrapped in `tqdm`, and calls `process_sample(sample_id, st, model, preprocess, device, batch_size, config)` for each. Setting `load_transcripts=True` is important — the transcript-level data is what enables cell-segmentation-aware expression aggregation inside `process_sample`. On disk, the corresponding CLI path in `dataset_creation_visium.py` creates `embeddings{variant}/{model_name}/` and `expressions{variant}/` directories and skips any sample whose `{id}_expressions.h5` already exists, so re-running the loop is resumable by design.

For workloads beyond the toy loop, the notebook's markdown section "Using the preprocessing scripts" points to the direct CLI entry point — `python deepspot2cell/dataset_creation_visium.py --config <config>` — which reads a YAML config file (the `config` object passed into `process_sample` in the notebook is exactly what this flag provides). A final markdown cell covers **Cell Segmentation**: HEST-1k ships cell segmentations produced by CellViT, and for external datasets you are directed to the CellViT inference documentation. This stage is expanded in depth at [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing), and the config file format is introduced at [Configuration Files Primer](5-configuration-files-primer).

Sources: [GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb](tutorials/GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb#L8-L51), [deepspot2cell/utils/utils_image.py](deepspot2cell/utils/utils_image.py#L150-L164), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L940-L992)

## Notebook 2 — Training the Model with Lightning

Notebook 2 ("Training DeepSpot2Cell") mirrors the production training script `scripts/train.py` in miniature. It imports PyTorch Lightning (`lightning as L`) together with three callbacks/loggers — `EarlyStopping`, `ModelCheckpoint`, and `CSVLogger` — and the two central library objects `DS2CDataset` and `DeepSpot2Cell` from the `deepspot2cell` package `__init__`. The visible configuration anchors are `morphology_model = "phikonv2"` and `batch_size = 64`, with training epoch limits following in the same cell. The dataset object is constructed with the `DS2CDataset(dataset_variant, ids_list, data_path, model_name, ...)` signature, whose keyword surface includes normalization flags (`standard_scaling`, `normalize`, `norm_counts`, `minmax`), context controls (`neighb_degree`, `scellst`), and loading options (`load_cell_types`, `cell_gene_indices`, `preload_embeddings`) — exactly the knobs that [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context) dissects in full.

The training loop itself is delegated to Lightning: the `Trainer` wires the callbacks so that validation loss drives early stopping and the **best checkpoint is written automatically to `results/checkpoints/best-val.ckpt`**. The notebook's final cell ("Save the weights, display the metrics") demonstrates the canonical reload pattern for inference — `DeepSpot2Cell.load_from_checkpoint(f"{save_dir}/checkpoints/best-val.ckpt")` — which is precisely the loading mechanism Notebook 3 then reuses. For reference, the standalone script additionally persists normalization statistics via `save_dataset_statistics` into `dataset_stats.pt`, a persistence mechanism detailed at [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence) and the full loop at [Lightning Training Workflow](17-lightning-training-workflow).

| Lightning Component | Role in the Notebook | Beginner Takeaway |
|---|---|---|
| `EarlyStopping` | Halts training when validation loss stops improving | Protects the toy run from wasting epochs |
| `ModelCheckpoint` | Saves best-validation model to `checkpoints/best-val.ckpt` | You never need to manually save weights |
| `CSVLogger` | Records metrics to CSV for later plotting | The "display the metrics" cell reads from these logs |
| `L.Trainer` | Orchestrates train/val loops over `DS2CDataset` loaders | You write no training loop code yourself |

Sources: [GettingStartedWithDeepSpot2Cell_2_training.ipynb](tutorials/GettingStartedWithDeepSpot2Cell_2_training.ipynb#L8-L34), [deepspot2cell/__init__.py](deepspot2cell/__init__.py#L1-L3), [deepspot2cell/dataloader.py](deepspot2cell/dataloader.py#L9-L30), [scripts/train.py](scripts/train.py#L13-L14), [scripts/train.py](scripts/train.py#L74-L99)

## Notebook 3 — Inference from H&E Image Crops

Notebook 3 ("Inference of DeepSpot2Cell on H&E Images") is where the trained model meets real pixels. Its imports combine three layers: the library API (`DeepSpot2Cell`, `get_morphology_model_and_preprocess`, `predict_spot2cell_from_image_paths` from `deepspot2cell.utils`), the tutorial-local helper `get_example_spot_context` from `notebook_utils`, and a `MODEL_CHECKPOINT_PATH` constant pointing at a trained checkpoint. The second cell selects `device` (`cuda` if available), optionally loads a gene-name list from JSON so predictions map indices to real gene symbols, and instantiates the morphology model + preprocessing transform. The final cell calls `predict_spot_expression_from_image_paths` with the prepared image paths and **prints the top-10 predicted genes sorted by value** for the aggregated spot — a satisfying end-to-end sanity check.

The data-preparation machinery lives in `notebook_utils.get_example_spot_context()`, which is worth understanding because it fabricates the exact tensor layout training used. It loads three example assets — `ZEN38.jpg` (H&E image), `ZEN38.h5ad` (Xenium single-cell data), and `ZEN38.json` (pixel size, spot diameter, coordinate metadata) — then: (1) computes the scaling factor between full-resolution and stored image spaces, (2) derives the spot radius and inter-spot tile side from metadata, (3) locates spot index **222** and its **6 nearest spatial neighbors**, (4) crops square tiles around the spot, neighbors, and 5 hard-coded single-cell bounding boxes, saving each as a PNG into `tutorials/outputs/`, and (5) displays an annotated figure — green outline for the main spot tile, blue for neighbor tiles, red for cell boxes.

```mermaid
flowchart TD
    A["ZEN38.jpg + ZEN38.json + ZEN38.h5ad"] --> B["get_example_spot_context()\nscale coords • find 6 neighbors\ncrop tiles → tutorials/outputs/*.png"]
    B --> C["cell_*.png (5 cells)\nspot_222.png\nneighbor_*.png (6)"]
    C --> D["_extract_embedding()\nphikonv2 forward pass\nper tile"]
    D --> E["cell_tensor + cell_mask\ncontext_tensor + context_mask"]
    E --> F["_forward_superspot()\non loaded DeepSpot2Cell"]
    F --> G["dict: gene → predicted value\n(top-10 printed)"]
```

Sources: [GettingStartedWithDeepSpot2Cell_3_inference.ipynb](tutorials/GettingStartedWithDeepSpot2Cell_3_inference.ipynb#L8-L50), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L191-L248), [example_data/README.md](example_data/README.md#L5-L11)

## Two Prediction Paths: Superspot vs Single-Cell

A subtle but important pattern for beginners: the repository ships **two functionally parallel prediction helpers**, and Notebook 3 touches both names. The package-level API `predict_spot2cell_from_image_paths` (exported from `deepspot2cell.utils`) predicts expression for **one cell** by calling the model's `_forward_single_cell` method — it takes a single `cell_image_path`, a spot image, and neighbor paths, zero-embedding any missing neighbors while marking them in the context mask. The notebook-local `predict_spot_expression_from_image_paths` in `notebook_utils.py` instead predicts expression for **all cells in a spot at once**, stacking cell embeddings into a batched tensor and calling `_forward_superspot` — the same aggregation mode used during training. The end result format is identical: a `dict` mapping gene names (or `gene_{i}` placeholders if no gene list was supplied) to predicted float values.

> [!TIP]
> Don't be confused by Notebook 3 importing `predict_spot2cell_from_image_paths` in its first cell while its execution cell calls `predict_spot_expression_from_image_paths` — the import is the package utility, the call is the superspot variant. If you want per-cell resolution, switch to the package function; for spot-aggregated predictions matching training semantics, keep the notebook helper.

| Aspect | `predict_spot2cell_from_image_paths` (package) | `predict_spot_expression_from_image_paths` (notebook) |
|---|---|---|
| Location | `deepspot2cell/utils/utils_image.py` | `tutorials/notebook_utils.py` |
| Model entry point | `_forward_single_cell` | `_forward_superspot` |
| Cell input | One cell image path | List of cell image paths (batched) |
| Missing-neighbor handling | Zero embedding + `True` mask flag | Zero embedding + `True` mask flag |
| Return value | `dict` gene → float | `dict` gene → float |

Sources: [deepspot2cell/utils/utils_image.py](deepspot2cell/utils/utils_image.py#L606-L699), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L249-L310), [deepspot2cell/utils/__init__.py](deepspot2cell/utils/__init__.py#L1-L3)

## Shared Utilities and Example Data Layout

`notebook_utils.py` is the tutorial glue layer: it hard-codes the example-data paths, the demonstration parameters, and the geometry math that maps biological coordinates onto image pixels. Its module-level constants tell you the entire demonstration scenario at a glance.

| Constant | Value / Target | Purpose in the Tutorial |
|---|---|---|
| `IMAGE_PATH` | `example_data/data/image/ZEN38.jpg` | H&E histology image being probed |
| `H5AD_PATH` | `example_data/data/h5ad/ZEN38.h5ad` | Xenium single-cell expression + spot coordinates |
| `META_PATH` | `example_data/data/meta/ZEN38.json` | Pixel size, spot diameter, full-resolution dimensions |
| `OUTPUT_DIR` | `tutorials/outputs/` | Destination for cropped tile PNGs |
| `SPOT_INDEX` | `222` | The demo spot whose expression is predicted |
| `NEIGHBOR_COUNT` | `6` | Neighbor spot tiles included as spatial context |
| `CELL_BBOXES` | 5 bounding boxes | Hard-coded single-cell crops for prediction |

The example assets follow the [HEST](https://github.com/mahmoodlab/hest) format — the same format Notebook 1 consumes at scale via `iter_hest` — and larger datasets are available from HEST-1k on Hugging Face. The helper functions (`_compute_scaling`, `_compute_spot_radius_fullres`, `_compute_interspot_fullres`, `_find_neighbor_indices`, `_crop_square`) are thin, readable implementations of coordinate mapping and tile extraction, making `notebook_utils.py` itself a good teaching artifact for how spot geometry becomes image crops.

> [!TIP]
> Check the `example_data/data/meta/` directory before running Notebook 3: the tracked repository ships `ZEN38.h5ad` and `ZEN38.jpg`, but `notebook_utils.py` also requires `meta/ZEN38.json` for spot-radius and tile-size math. If that metadata file is missing on your checkout, `get_example_spot_context()` raises a `FileNotFoundError` naming the exact expected path — supply the JSON per the example-data README (pixel size, spot diameter, coordinates) to proceed.

Sources: [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L15-L32), [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L35-L118), [example_data/README.md](example_data/README.md#L5-L11)

## Troubleshooting Guide for First Runs

Beginners most commonly hit four friction points, all traceable to specific lines in the notebook code. Use this table as your pre-flight checklist:

| Symptom | Root Cause | Fix |
|---|---|---|
| `ModuleNotFoundError: notebook_utils` in Notebook 3 | Notebook launched from repo root instead of `tutorials/` | Start Jupyter from `tutorials/` so the sibling module resolves; Notebook 1's `os.chdir('../')` then lands on the root correctly |
| `FileNotFoundError: ... meta/ZEN38.json` in Notebook 3 | Metadata file absent from `example_data/data/meta/` | Provide the metadata JSON (pixel size, spot diameter, fullres dimensions) per `example_data/README.md` |
| Model download/weights error in `get_morphology_model_and_preprocess` | Foundation-model weights are gated or paths unset | Pass `model_path` explicitly (e.g., Phikon v2 weights location); supported names are `phikonv2`, `uni`, `uni2h`, `hoptimus0`, `hoptimus1`, `phikon`, `inception`, `resnet50`, `densenet121` |
| `ValueError: Metadata missing full-resolution dimensions` (or spot diameter) | Metadata JSON missing required keys (`fullres_px_width/height`, `spot_diameter` + `pixel_size_um`, `inter_spot_dist`) | Populate the keys `_compute_scaling`, `_compute_spot_radius_fullres`, and `_compute_interspot_fullres` check for |
| Preprocessing loop re-processes everything | Expectation mismatch | This is intentional resume logic — samples with an existing `{id}_expressions.h5` are skipped, so re-runs only fill gaps |

Sources: [tutorials/notebook_utils.py](tutorials/notebook_utils.py#L191-L210), [deepspot2cell/utils/utils_image.py](deepspot2cell/utils/utils_image.py#L150-L164), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L940-L952)

## Where to Go Next in the Documentation

The tutorial series gives you the *what*; the catalog gives you the *why*. A logical reading progression after completing the notebooks: start with [Example Data and HEST Format](4-example-data-and-hest-format) to fully understand the `ZEN38` assets and HEST conventions Notebook 1 streams, then [Configuration Files Primer](5-configuration-files-primer) to decode the `config` object passed into `process_sample` and the training loop. From there, go deeper on the mechanics you just executed: [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) behind Notebook 1, [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context) and [Foundation Model Embedding Extraction](13-foundation-model-embedding-extraction) behind Notebook 2's data loading, [Lightning Training Workflow](17-lightning-training-workflow) behind Notebook 2's `Trainer`, and [Benchmark Evaluation Protocols](19-benchmark-evaluation-protocols) to evaluate a trained checkpoint the way the paper does. If you want the conceptual foundation first, [Virtual Single-Cell ST Problem](6-virtual-single-cell-st-problem) explains the prediction target itself.

## Project Structure Relevant to This Series

```
tutorials/                                  ← this page's subject
├── GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb   (HEST → tensors)
├── GettingStartedWithDeepSpot2Cell_2_training.ipynb        (Lightning fit)
├── GettingStartedWithDeepSpot2Cell_3_inference.ipynb       (H&E → genes)
├── notebook_utils.py                       (paths, geometry, superspot predictor)
├── README.md                               (setup: pip install -e .)
└── outputs/                                (created at runtime: tile PNGs)

example_data/data/                          ← consumed by Notebook 3
├── h5ad/ZEN38.h5ad                         (Xenium single-cell ST, HEST format)
├── image/ZEN38.jpg                         (H&E histology)
└── meta/ZEN38.json                         (required by notebook_utils; see caveat)

deepspot2cell/                              ← library surface the notebooks call
├── __init__.py                             (DeepSpot2Cell, DS2CDataset, losses)
├── dataset_creation_visium.py              (process_sample + CLI, Notebook 1)
├── dataloader.py                           (DS2CDataset, Notebook 2)
├── model.py                                (DeepSpot2Cell, _forward_superspot)
└── utils/utils_image.py                    (foundation models, package predictor)
```
