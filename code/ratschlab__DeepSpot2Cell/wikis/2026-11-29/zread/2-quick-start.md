

This page gets you from a fresh machine to a trained DeepSpot2Cell model using the repository's example workflow. It covers environment installation, the example dataset, the three canonical commands (preprocessing → training → evaluation), and the configuration anatomy that ties them together. Each step links to deeper documentation pages, so you can treat this as the guided minimum path through the tool — no prior familiarity with the codebase is assumed.

Sources: [README.md](README.md#L23-L40), [tutorials/README.md](tutorials/README.md#L1-L16)

## Before You Begin: The Three-Stage Workflow

DeepSpot2Cell predicts single-cell gene expression from H&E histology images, supervised only by *spot-level* Visium counts. Before touching any commands, internalize the pipeline shape: raw slides are first converted into compact tensor artifacts, those artifacts feed a PyTorch Lightning training run, and the resulting checkpoint is evaluated against cell-level Xenium ground truth. The diagram below uses standard flowchart notation — rectangles are actions, and the braces node represents the data artifacts produced on disk.

```mermaid
flowchart TD
    A["Install environment<br/>conda env create + pip install -e ."] --> B["Obtain HEST-format slide data<br/>(example: ZEN38)"]
    B --> C["Stage 1 — Preprocessing<br/>deepspot2cell/dataset_creation_visium.py<br/>--config CONFIG --split train"]
    C --> D[["Data artifacts:<br/>expressions_v1_example/*.h5<br/>embeddings_v1_example/phikonv2/*.npy"]]
    D --> E["Stage 2 — Training<br/>scripts/train.py --config configs/training.example.yaml"]
    E --> F[["Outputs:<br/>./runs/{name}/ checkpoints<br/>+ dataset_stats.pt"]]
    F --> G["Stage 3 — Evaluation<br/>scripts/evaluation_xenium.py<br/>--config CONFIG --checkpoint CKPT"]
    G --> H[["Metrics CSV +<br/>spatial prediction plots"]]
```

Every stage is driven by a single YAML config file, and all three entry points share the same `--config` flag — this uniformity is the key design decision that makes the workflow learnable in one pass.

| Stage | Entry point | Required CLI args | What you get |
|---|---|---|---|
| Preprocessing | `deepspot2cell/dataset_creation_visium.py` | `--config`, `--split` | H5 expression files + NPY embeddings on disk |
| Training | `scripts/train.py` | `--config` | Model checkpoints, `dataset_stats.pt`, CSV logs |
| Evaluation | `scripts/evaluation_xenium.py` | `--config`, `--checkpoint` | Per-gene metrics CSV, spatial plots |

Sources: [configs/training.example.yaml](configs/training.example.yaml#L1-L9), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L911-L919), [scripts/train.py](scripts/train.py#L329-L337), [scripts/evaluation_xenium.py](scripts/evaluation_xenium.py#L367-L374)

## Step 1 — Install the Environment

The project ships a Conda environment file that pins Python 3.10 and installs PyTorch through the `pytorch`/`nvidia` channels for reliable CUDA integration. The canonical installation is three commands:

```bash
conda env create -f environment.yaml
conda activate deepspot2cell
pip install -e .
```

The `pip install -e .` line installs the `deepspot2cell` package in editable mode (defined in `pyproject.toml`, which declares all remaining dependencies), so that `scripts/` and the tutorial notebooks can `import deepspot2cell` against your working copy of the code. Choose your hardware variant before creating the environment:

| Hardware target | Edit `environment.yaml` | Effect |
|---|---|---|
| GPU, CUDA 12.4 | Keep `pytorch-cuda=12.4` as-is | Default configuration |
| GPU, CUDA 11.8 | Change to `pytorch-cuda=11.8` | Older driver stacks |
| CPU-only | Remove the `pytorch-cuda` line entirely | Preprocessing/training fall back to CPU |

> [!TIP]
> PyTorch is deliberately installed *once* via Conda and never repeated in the pip section — duplicating it in `environment.yaml`'s `pip:` block is the most common cause of broken CUDA builds after installation.

Sources: [README.md](README.md#L23-L29), [environment.yaml](environment.yaml#L1-L56), [pyproject.toml](pyproject.toml#L38-L79)

## Step 2 — Explore the Example Data

The `example_data/` directory ships a miniature HEST-format sample used by the inference tutorial, so you can verify your installation end-to-end before committing to a full preprocessing run. The sample pairs a Xenium single-cell expression matrix with its matching H&E histology image, plus metadata describing pixel size, spot diameter, and coordinates.

| File | Content | Role in the workflow |
|---|---|---|
| `example_data/data/h5ad/ZEN38.h5ad` | Xenium single-cell spatial transcriptomics | Cell-level ground truth |
| `example_data/data/image/ZEN38.jpg` | H&E histology image | Model input imagery |
| `example_data/data/meta/ZEN38.json` | Pixel size, spot diameter, coordinates | Geometric parameters for tiling |

The data follows the [HEST](https://github.com/mahmoodlab/hest) format; for real experiments you would download samples from the HEST-1k dataset on Hugging Face and point your config's `data_folder` at them. The supported pathology foundation models (UNI, H-optimus-0, Phikon v2) are pulled from their Hugging Face pages — adjust the model paths in your config accordingly.

Sources: [example_data/README.md](example_data/README.md#L1-L12), [README.md](README.md#L42-L58)

## Step 3 — Preprocess Slides into Tensors

Preprocessing converts raw HEST slides into the two artifact families the trainer consumes: H5 files holding processed expression matrices, and NPY files holding foundation-model embeddings for every cell patch and spot patch. The Visium entry point iterates HEST samples, extracts tiles using your QC thresholds (spot diameter, patch size, Xenium quality-value cutoff), runs them through the morphology model, and writes results under your `data_folder`:

```bash
python deepspot2cell/dataset_creation_visium.py --config configs/dataset.example.yaml --split train
```

On GPU, the batch size auto-scales with your VRAM unless overridden by `processing.gpu_batch_size` in the config; without CUDA it falls back to `cpu_batch_size`. Output directories are created automatically as `{data_folder}/embeddings{dataset_variant}/{model_name}/` and `{data_folder}/expressions{dataset_variant}/`, where `dataset_variant` (e.g. `_v1_example`) lets you keep multiple preprocessing variants side by side. A Xenium counterpart, `dataset_creation_xenium.py`, exists for cell-segmented platforms.

| Flag | Type | Purpose |
|---|---|---|
| `--config` | required | Path to experiment YAML (defines `data_folder`, splits, model) |
| `--split` | required | Which config split to process (`train`, `val`, ...) |
| `--indices` | optional | Process only specific sample indices from that split |
| `--debug` | optional | Enable RAM/VRAM performance profiling output |
| `--visualize_cells_per_spot` | optional | Save up to 3 example spot visualizations per cells-per-spot count for debugging |

> [!TIP]
> Preprocessing is resumable: the script checks for each sample's expected `{sid}_expressions.h5` file first and skips anything already processed, so you can safely re-run the command after an interruption without duplicating work.

Sources: [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L911-L976), [configs/dataset.example.yaml](configs/dataset.example.yaml#L1-L27), [configs/training.example.yaml](configs/training.example.yaml#L14-L27), [configs/training.example.yaml](configs/training.example.yaml#L81-L87)

## Step 4 — Understand the Training Config

Training is entirely config-driven — you never edit Python to change an experiment. The shipped template, `configs/training.example.yaml`, is organized into six sections, each mapping to a stage of `scripts/train.py`. The most consequential beginner-facing options are tabulated below; the full option surface (optimizer schedule, ensemble size, optional attention/positional-encoding modules, loss variants) is documented in depth on the [Configuration Files Primer](5-configuration-files-primer) page.

| Section | Key option | Example value | Meaning |
|---|---|---|---|
| `experiment` | `name` / `output_dir` | `ds2c_example` / `./runs` | Checkpoints land in `{output_dir}/{name}/` |
| `data` | `data_folder` + `dataset_variant` | `/path/to/your/data` + `_v1_example` | Resolves `expressions_v1_example/` and `embeddings_v1_example/` |
| `data` | `model_name` | `phikonv2` | Embedding model; must match the preprocessing run (`phikonv2`, `hoptimus1`, or registered variants) |
| `data.split` | `type` + `cell_gt_available` | `visium` + `false` for train/val, `xenium` + `true` for test | Visium trains with spot-level supervision only; Xenium split holds cell-level GT for evaluation |
| `normalization` | `normalize` / `norm_counts` | `true` / `10000` | CPM normalization + log1p applied to counts |
| `model` | `neighb_degree` | `1` | Include the 6 hexagonal neighbor spot patches as context (0 = none) |
| `model` | `loss_type` | `mse` | Alternatives: `pearson_mse`, `huber`, `pearson_huber` |
| `dataloader` | `batch_size` | `64` | Spots per batch; 256+ is faster but costs VRAM |
| `trainer` | `max_epochs` / early stopping | `100` / monitor `val_loss`, patience `10` | Lightning trainer behavior |

Sources: [configs/training.example.yaml](configs/training.example.yaml#L6-L104), [configs/training.example.yaml](configs/training.example.yaml#L109-L200)

## Step 5 — Train the Model

With artifacts on disk and config adjusted, training is a single command. The script loads your YAML, fixes the random seed, builds train/val `DS2CDataset` objects (sharing normalization statistics between them), saves those statistics for later inference reuse, constructs a Lightning trainer, and calls `trainer.fit`:

```bash
python scripts/train.py --config configs/training.example.yaml
```

Three observable outputs appear under `./runs/ds2c_example/` (your experiment's `output_dir/name`): Lightning model checkpoints, a `dataset_stats.pt` file capturing every normalization statistic (scalers, gene min/max/range, gene count), and a `logs/` directory from the CSV logger. Adding `--debug` turns on verbose RAM/VRAM tracing and a dataloader sanity check that prints the exact batch tensor shapes (`cell_embeddings`, `neighb_embeddings`, `spot_expression`, `cell_mask`) before the first training step — invaluable when diagnosing shape or memory problems on unfamiliar data.

> [!TIP]
> `dataset_stats.pt` is not optional bookkeeping: at evaluation time the scripts look for it at `Path(checkpoint).parent.parent / "dataset_stats.pt"` to invert normalization before computing metrics, so never move a checkpoint without keeping the run directory structure intact.

Sources: [scripts/train.py](scripts/train.py#L67-L99), [scripts/train.py](scripts/train.py#L329-L393), [scripts/train.py](scripts/train.py#L139-L174)

## Step 6 — Evaluate and Run Inference

Evaluation loads a checkpoint and scores predictions against ground truth, producing per-gene metric CSVs and diagnostic plots. The Xenium evaluation is the cell-level benchmark: it loads your config, restores normalization statistics from the training run, loads the model via `DeepSpot2Cell.load_from_checkpoint`, runs batched inference, inverse-transforms predictions back to raw count space, and computes per-gene and per-cell Pearson/Spearman correlations (including KNN-smoothed spatial variants):

```bash
python scripts/evaluation_xenium.py \
    --config configs/training.example.yaml \
    --checkpoint ./runs/ds2c_example/<checkpoint>.ckpt \
    --split test
```

| Flag | Default | Purpose |
|---|---|---|
| `--config` | required | Same experiment YAML used for training (resolves data paths and split IDs) |
| `--checkpoint` | required | Path to a Lightning `.ckpt` from Step 5 |
| `--split` | `test` | Which config split to evaluate (`test`, `val`, or `train`) |
| `--device` | `cuda` if available, else `cpu` | Compute device override |
| `--debug` | off | Verbose RAM/VRAM logging |

Results are written to `Xenium_{split}_results/` next to the checkpoint — `xenium_full_metrics.csv` plus ceiling curves and spatial plots of the top-4 best-predicted genes. The Visium counterpart, `scripts/evaluation_visium.py`, performs the spot-level benchmark with the same config/checkpoint pattern and emits the five-panel diagnostic suite (biological relevance, generalization, utility, model ceiling, ceiling breakdown) as PNG plots. Before any inference, the scripts pre-check that every sample's `{sid}_expressions.h5` exists and abort with a clear `FATAL` message if preprocessing artifacts are missing — if you see that error, return to Step 3.

Sources: [scripts/evaluation_xenium.py](scripts/evaluation_xenium.py#L367-L429), [scripts/evaluation_xenium.py](scripts/evaluation_xenium.py#L497-L659), [scripts/evaluation_xenium.py](scripts/evaluation_xenium.py#L53-L67), [scripts/evaluation_visium.py](scripts/evaluation_visium.py#L540-L630)

## The Zero-Code Path: Tutorial Notebooks

If you prefer iterating in Jupyter over CLI scripts, the repository mirrors the identical three-stage workflow as an executable notebook series. The notebooks run against the bundled `example_data/` and share helper utilities from `tutorials/notebook_utils.py`, with the same `pip install -e .` setup requirement as the scripted path.

| Notebook | Stage | What you do |
|---|---|---|
| `GettingStartedWithDeepSpot2Cell_1_preprocessing.ipynb` | Preprocessing | Build training tensors from Visium/Xenium input slides |
| `GettingStartedWithDeepSpot2Cell_2_training.ipynb` | Training | Train the model on the generated tensors |
| `GettingStartedWithDeepSpot2Cell_3_inference.ipynb` | Inference | Run inference from H&E image crops |

Each notebook is a softer on-ramp to its corresponding CLI script — the concepts, artifact layouts, and config keys are shared, so switching between the two paths is frictionless. The notebook walkthroughs continue in [Tutorial Notebook Series](3-tutorial-notebook-series).

Sources: [tutorials/README.md](tutorials/README.md#L1-L16), [README.md](README.md#L31-L40)

## Architecture at a Glance

Before moving on, it helps to connect the commands you just learned to the computation they orchestrate. The figure below (from the repository) summarizes the model: during training, each sample contributes a cropped cell tile defined by the segmentation mask, the full 55μm spot tile containing that cell, and neighboring spot tiles — all passed through the foundation model to produce embeddings, pooled into a spot-level prediction that is supervised only by the spot's measured expression.

![deepspot2cell architecture](https://github.com/ratschlab/DeepSpot2Cell/blob/main/figures/architecture.jpg?raw=true)

The schematic below translates that figure into data-flow terms — solid arrows carry image-derived embeddings forward, and the dashed arrow marks the spot-level supervision signal. Reading it top-to-bottom mirrors the preprocessing and training commands from Steps 3–5.

```mermaid
flowchart LR
    subgraph Tiles["Input tiles per spot"]
        HE["H&E slide"] --> T1["Cell tile<br/>(segmentation mask)"]
        HE --> T2["Center spot tile (55μm)"]
        HE --> T3["Neighbor spot tiles"]
    end
    T1 --> FM["Foundation model<br/>(phikonv2 / hoptimus1 / UNI)"]
    T2 --> FM
    T3 --> FM
    FM --> EMB["Patch + cell embeddings<br/>(saved as .npy in preprocessing)"]
    EMB --> PHI["Phi ensemble<br/>(per-cell feature MLPs)"]
    PHI --> POOL["Pooling over cells<br/>(sum/mean, optional attention)"]
    POOL --> RHO["Rho ensemble"]
    RHO --> PRED["Predicted spot expression"]
    SPOT["Visium spot counts (CPM + log1p)"] -. "spot-level supervision (MSE)" .-> PRED
```

Two facts from this picture explain earlier steps: the embeddings computed during preprocessing are frozen inputs to training (that's why `model_name` must match between the two stages), and because supervision is spot-level only, per-cell accuracy can only be measured where cell-level ground truth exists — which is exactly what the Xenium evaluation script in Step 6 does. The full machinery is unpacked in [Architecture Overview](7-architecture-overview) and [DeepSet Phi-Rho Ensemble Design](8-deepset-phi-rho-ensemble-design).

Sources: [README.md](README.md#L11-L14), [figures/architecture.jpg](figures/architecture.jpg), [configs/training.example.yaml](configs/training.example.yaml#L109-L153)

## Project Structure Cheat Sheet

Keep this map handy while following the steps above — it shows where every artifact and entry point you touched lives in the repository:

```
DeepSpot2Cell/
├── environment.yaml            # Step 1: Conda environment definition
├── configs/
│   ├── dataset.example.yaml    # Step 3: preprocessing config (QC thresholds, batch sizes)
│   └── training.example.yaml   # Steps 4–6: full training/evaluation config
├── deepspot2cell/              # The installable Python package
│   ├── dataset_creation_visium.py   # Step 3 entry point
│   ├── dataset_creation_xenium.py   # Xenium preprocessing counterpart
│   ├── model.py / loss.py / dataloader.py
│   └── utils/                  # Image, dataloader, and misc utilities
├── scripts/
│   ├── train.py                # Step 5 entry point
│   ├── evaluation_xenium.py    # Step 6: cell-level benchmark
│   ├── evaluation_visium.py    # Step 6: spot-level benchmark
│   └── generate_hybrid_gene_list.py
├── example_data/data/          # Step 2: ZEN38 HEST-format sample
└── tutorials/                  # Zero-code path (3 notebooks + notebook_utils.py)
```

For programmatic use beyond the scripts, the package exports a deliberately small public API surface — everything else is internal:

| Export | Kind | Role |
|---|---|---|
| `DeepSpot2Cell` | Lightning module | The trainable model (also used via `load_from_checkpoint` at evaluation) |
| `Phi`, `Rho`, `GeneProjectionHead` | Modules | The DeepSet ensemble building blocks |
| `DS2CDataset` | Dataset | Loads preprocessed H5/NPY artifacts with neighbor context |
| `mse`, `pearsonr`, `pearson_mse`, `wmse`, `safe_pearson` | Functions | Loss and correlation primitives |

Sources: [deepspot2cell/__init__.py](deepspot2cell/__init__.py#L1-L4), [configs/training.example.yaml](configs/training.example.yaml#L1-L9)

## Where to Go Next

You now have the complete minimum loop: install → preprocess → train → evaluate. The natural progression deepens each stage you just performed. If the CLI felt opaque, walk the same pipeline interactively in [Tutorial Notebook Series](3-tutorial-notebook-series); if the HEST sample raised questions about real-scale data and formats, continue with [Example Data and HEST Format](4-example-data-and-hest-format); if the config tables above left you wanting the full option reference, read [Configuration Files Primer](5-configuration-files-primer). For the underlying science — why spot-level supervision can yield single-cell predictions — start at [Virtual Single-Cell ST Problem](6-virtual-single-cell-st-problem), or revisit the framing in [Overview](1-overview). Preprocessing internals, from tile extraction to QC filters, are covered in [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) and [Tile Quality Control Filters](14-tile-quality-control-filters), while the training loop and its statistics persistence are detailed in [Lightning Training Workflow](17-lightning-training-workflow) and [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence).
