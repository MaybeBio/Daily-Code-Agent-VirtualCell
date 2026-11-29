

DeepSpot2Cell is a *config-driven* pipeline: nearly every stage — preprocessing, training, and evaluation — is controlled by a single YAML file that you copy, edit, and pass on the command line. This page is your primer on those files: where they live, what each section means, how the code reads them, and which conventions you must respect to keep your experiments reproducible. No prior YAML experience is assumed.

![DeepSpot2Cell architecture](https://github.com/ratschlab/DeepSpot2Cell/blob/main/figures/architecture.jpg?raw=true)

Sources: [README.md](README.md#L52-L58), [configs/dataset.example.yaml](configs/dataset.example.yaml#L1-L27), [configs/training.example.yaml](configs/training.example.yaml#L1-L207)

## Why a Config File?

Running a deep learning pipeline on spatial transcriptomics data involves dozens of knobs: where your data lives, which pathology foundation model produces embeddings, how gene expression is normalized, how many ensemble members the model has, and when training should stop early. Hard-coding these values in scripts would force you to edit Python every time you switch datasets or GPUs. Instead, DeepSpot2Cell externalizes them into YAML templates under `configs/` — the README explicitly instructs you to *"adjust the model paths in your config files accordingly"* and *"adjust the paths in your config files accordingly"* before running anything. Each experiment becomes a small, diffable, version-controllable text file rather than a frozen snapshot of the code.

Sources: [README.md](README.md#L52-L58), [configs/training.example.yaml](configs/training.example.yaml#L1-L4)

## The Two Templates at a Glance

The repository ships two example files with distinct scopes. `dataset.example.yaml` is a minimal template focused on the preprocessing stage (turning raw HEST slides into H5 expression files and patch embeddings), while `training.example.yaml` is the comprehensive template that drives training, checkpointing, and both evaluation scripts. The repository's overall structure places these templates alongside the code that consumes them:

```
DeepSpot2Cell/
├── configs/
│   ├── dataset.example.yaml      # preprocessing-focused template (27 lines)
│   └── training.example.yaml     # full training/eval template (207 lines)
├── deepspot2cell/                # library code (loaders, models, preprocessing)
│   ├── dataset_creation_visium.py
│   ├── dataset_creation_xenium.py
│   ├── generate_hybrid_gene_list.py
│   └── utils/utils.py            # shared load_config(), order_genes()
├── scripts/
│   ├── train.py                  # --config <training.yaml>
│   ├── evaluation_visium.py      # --config <training.yaml> --checkpoint ...
│   └── evaluation_xenium.py      # --config <training.yaml> --checkpoint ...
└── tutorials/                    # notebooks that follow the same config flow
```

The comparison below summarizes how the two templates differ in audience and anatomy. Note an important asymmetry: the preprocessing entrypoints (`dataset_creation_*.py`) actually read a `data.split.<name>.ids` structure, which only `training.example.yaml` provides in full — so the training template doubles as the most robust choice for preprocessing runs, while `dataset.example.yaml` documents the minimal field set in an organ-keyed layout (`lung:`).

| Aspect | `dataset.example.yaml` | `training.example.yaml` |
|---|---|---|
| **Primary stage** | Preprocessing (HEST → H5 + embeddings) | Training + evaluation + checkpointing |
| **Top-level sections** | `data`, `processing` | `experiment`, `data`, `normalization`, `dataloader`, `model`, `trainer`, `processing` |
| **Sample selection layout** | Organ-keyed: `data.lung.train.dataset_ids` | Split-keyed: `data.split.train/val/test.ids` |
| **Consumers** | Preprocessing scripts (via shared `load_config`) | `train.py`, `evaluation_visium.py`, `evaluation_xenium.py`, gene-list generation |
| **Size** | 27 lines | 207 lines, heavily commented |

Sources: [configs/dataset.example.yaml](configs/dataset.example.yaml#L1-L27), [configs/training.example.yaml](configs/training.example.yaml#L1-L60), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L925-L936)

## YAML in Two Minutes

If you have never worked with YAML, only four rules matter here. First, **indentation is nesting**: a key indented under another key becomes its child, so `early_stopping` living under `trainer:` makes it `cfg["trainer"]["early_stopping"]` in Python. Second, `#` starts a comment — the example files are richly commented, and those comments are part of the documentation you should read. Third, lists are written with `-` on repeated lines, which is how sample ID lists (`ids:`) are expressed. Fourth, YAML understands typed scalars natively: `false` is a boolean, `null` means "absent," and `1.0e-4` parses as the float `0.0001` — that scientific notation appears in the learning-rate settings. A loaded config file is therefore just a nested Python dictionary, and everything downstream in this pipeline operates on plain `dict` accesses.

```yaml
trainer:                     # top-level key
  max_epochs: 100            # scalar (int)
  early_stopping:            # nested mapping
    enabled: true            # boolean
    monitor: val_loss        # string
  # patience: 10             # commented out entirely
```

Sources: [configs/training.example.yaml](configs/training.example.yaml#L184-L199), [scripts/train.py](scripts/train.py#L67-L71)

## Anatomy of `dataset.example.yaml`

This 27-line template carries exactly what the preprocessing stage needs: where the raw HEST data lives, which morphology model will produce embeddings, the geometric parameters for cropping image tiles, and a transcript quality filter. The `dataset_variant` suffix deserves special attention — it is appended to output directory names (`expressions_v1/`, `embeddings_v1/`) so that multiple preprocessing variants can coexist under one `data_folder`. The organ-keyed block (`lung:`) names the gene-list output file and lists which HEST sample IDs to process; this layout mirrors what the legacy `order_genes()` utility reads from a config (`config['data'][dataset]['train']['dataset_ids']` and `config['data'][dataset]['ordered_genes_file']`).

| Section | Key | Example value | What it controls |
|---|---|---|---|
| `data` | `data_folder` | `/absolute/path/to/hest_data` | Root of raw HEST downloads and all outputs |
| `data` | `dataset_variant` | `_v1` | Suffix on `expressions{variant}/`, `embeddings{variant}/` |
| `data` | `model_name` | `phikonv2` | Pathology foundation model for patch embeddings |
| `data` | `model_path` | `/absolute/path/to/phikonv2` | Local weights (null/omit for HuggingFace Hub models) |
| `data` | `spot_diameter_px` / `patch_size_px` | `160` / `224` | Spot circle size and tile size in pixels |
| `data` | `qv_thr` | `20` | Xenium transcript quality-value threshold |
| `data.lung` | `ordered_genes_file` | `lung_ordered_genes.json` | Output name for the ordered gene list |
| `data.lung.train` | `dataset_ids` | list of HEST IDs | Samples to preprocess |
| `processing` | `gpu_batch_size` / `cpu_batch_size` | `32` / `8` | Embedding-extraction batch sizes |

The `processing` section is consumed with a VRAM-aware fallback: on GPU the script scales `gpu_batch_size` by available memory (`int(vram_gb * 32 / 14)`), and on CPU it falls back to `cpu_batch_size`.

Sources: [configs/dataset.example.yaml](configs/dataset.example.yaml#L1-L27), [deepspot2cell/utils/utils.py](deepspot2cell/utils/utils.py#L172-L260), [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L956-L976)

## Anatomy of `training.example.yaml`

This template is organized into seven commented sections. Each section maps one-to-one onto a builder function in `scripts/train.py`, which is the mental model to keep: **section → builder function**.

### `experiment` — naming and reproducibility

Three keys define the run's identity: `name` determines the output subdirectory (`{output_dir}/{name}/`), `random_seed` seeds Python/NumPy/PyTorch via `fix_seed()`, and `output_dir` is the root under which all runs live. Both training and evaluation scripts read `experiment.random_seed` to make results reproducible.

Sources: [configs/training.example.yaml](configs/training.example.yaml#L6-L9), [scripts/train.py](scripts/train.py#L347-L354), [deepspot2cell/utils/utils.py](deepspot2cell/utils/utils.py#L152-L163)

### `data` — paths, model, and the train/val/test split

The `data` section tells the dataset classes where preprocessed artifacts live and which samples belong to each split. The `split` block is the heart of the experiment design: each split declares a `type` (`visium` or `xenium`), a `cell_gt_available` flag, and a list of HEST sample IDs. Training uses Visium samples (spot-level supervision only), validation tracks spot-level loss, and the test split holds Xenium samples with per-cell ground truth for `evaluation_xenium.py`.

| Key | Example | Notes |
|---|---|---|
| `data_folder` | `/path/to/your/data` | Must contain `expressions{variant}/` and `embeddings{variant}/` |
| `dataset_variant` | `_v1_example` | Must match what preprocessing produced |
| `model_name` | `phikonv2` | Must match the subfolder inside `embeddings{variant}/` |
| `model_path` | path or null | Local weights for non-Hub models |
| `ordered_genes_file` | `hybrid_genes_example.json` | Relative to `data_folder`; read by evaluation, not training |
| `load_cell_types` | `false` | Optional labels, downstream analysis only |
| `split.{train,val,test}` | `type`, `cell_gt_available`, `ids` | See table below |
| `max_patches_per_sample` | `null` | Cap patches per sample (RAM/balance control) |
| `target_patches_per_sample` | `null` | Over/undersample to a fixed count per epoch |
| `qv_thr`, `spot_diameter_px`, `patch_size_px` | `20`, `160`, `224` | QC thresholds recorded for reproducibility |

| Split | `type` | `cell_gt_available` | Role |
|---|---|---|---|
| `train` | `visium` | `false` | Spot-level supervision (RAM-efficient loading) |
| `val` | `visium` | `false` | Early stopping / checkpoint monitoring |
| `test` | `xenium` | `true` | Cell-level evaluation in `evaluation_xenium.py` |

Sources: [configs/training.example.yaml](configs/training.example.yaml#L14-L86), [scripts/train.py](scripts/train.py#L102-L144), [deepspot2cell/generate_hybrid_gene_list.py](deepspot2cell/generate_hybrid_gene_list.py#L33-L42)

### `normalization` — how expression values are transformed

Four keys define the expression preprocessing applied on-the-fly by the dataset class: `normalize` toggles CPM normalization plus `log1p`, `norm_counts` sets the CPM target (10,000), and `standard_scaling` / `minmax` optionally add Z-scoring or min-max scaling. Crucially, these values flow identically into both training and evaluation datasets, and the fitted statistics are persisted to disk (more on this below) so inference can invert the transform exactly.

Sources: [configs/training.example.yaml](configs/training.example.yaml#L91-L95), [scripts/train.py](scripts/train.py#L108-L117), [scripts/evaluation_xenium.py](scripts/evaluation_xenium.py#L409-L412)

### `dataloader` — throughput knobs

`batch_size` (spots per batch) and `num_workers` (CPU loading processes) are the only keys; the code defaults them to 4 and 0 if the section is missing entirely, and it automatically halves worker count for the validation loader. The template's comment flags an SLURM-specific caveat about COW fork memory accounting — worth reading if you train on an HPC cluster.

Sources: [configs/training.example.yaml](configs/training.example.yaml#L100-L104), [scripts/train.py](scripts/train.py#L177-L206)

### `model` — architecture, optimizer, loss, schedule

This is the largest section and maps directly onto the `DeepSpot2Cell` constructor. Every key is read with a `.get()` default, so the template's commented-out keys (e.g., `n_ensemble_phi`, `p_phi`, `huber_delta`, `attention_heads`) are genuinely optional overrides.

| Group | Key | Template value | Code default | Purpose |
|---|---|---|---|---|
| Optimizer | `lr` | `1.0e-4` | `1e-4` | AdamW learning rate |
| Optimizer | `weight_decay` | `1.0e-6` | `1e-6` | AdamW weight decay |
| Architecture | `n_ensemble` | `8` | `10` | Phi/Rho ensemble members |
| Architecture | `n_ensemble_phi` / `n_ensemble_rho` | commented | `null` | Per-tower override |
| Architecture | `phi2rho_size` | `512` | `512` | Hidden dim (512 for phikonv2, 2048 for hoptimus1) |
| Architecture | `neighb_degree` | `1` | `0` | Neighbor-spot context (1 = 6 hex neighbors) |
| Architecture | `cell_gt_available` | `false` | `false` | Whether training split has cell GT |
| Loss | `loss_type` | `mse` | `mse` | `mse`, `pearson_mse`, `huber`, `pearson_huber` |
| Loss | `huber_delta` | commented | `1.0` | Delta for Huber variants |
| Aggregation | `pooling` | `sum` | `sum` | `sum` or `mean` pooling before Rho |
| Aggregation | `predict_then_sum` | `false` | `false` | Physically-correct per-cell Rho variant |
| Optional modules | `use_attention` | `false` | `false` | Multi-head self-attention over cells |
| Optional modules | `use_positional_encoding` | `false` | `false` | Learnable (x, y) positional encoding |
| Optional modules | `input_layer_norm` / `pool_layer_norm` | `false` | `false` | LayerNorm placement |
| Regularization | `dropout` | `0.3` | `0.3` | Shared dropout (`p_phi`/`p_rho` override) |
| Regularization | `context_dropout` | `0.0` | `0.0` | Random neighbor zeroing |
| Regularization | `aux_loss_weight` | `0.0` | `0.0` | Spot-consistency auxiliary loss |
| LR schedule | `warmup_epochs` / `cosine_epochs` / `eta_min_factor` | `0` / `0` / `0.01` | `0` / `max_epochs` / `0.01` | Warmup + cosine decay; 0/0 = constant LR |

> [!TIP]
> The model's input and output dimensions are never set in the config. `build_model()` infers them from the first dataset sample — `input_size` from the embedding dimension and `output_size` from the number of genes — so switching foundation models or gene lists automatically resizes the network.

Sources: [configs/training.example.yaml](configs/training.example.yaml#L109-L181), [scripts/train.py](scripts/train.py#L209-L257)

### `trainer` — PyTorch Lightning passthrough

The `trainer` section is passed almost verbatim into `L.Trainer` and its callbacks: `max_epochs`, `accelerator`, `devices`, `precision` (32/16 mixed), `accumulate_grad_batches`, `log_every_n_steps`, and an optional `gradient_clip_val` that the code reads even though the template leaves it unset. The nested `early_stopping` block configures the `EarlyStopping` callback — and its `monitor` key doubles as the checkpoint-selection metric, so `monitor: val_spot_pearson` with `mode: max` will both stop and checkpoint on correlation instead of loss. On multi-node SLURM runs, the node count is picked up automatically from the `SLURM_NNODES` environment variable rather than the config.

Sources: [configs/training.example.yaml](configs/training.example.yaml#L184-L199), [scripts/train.py](scripts/train.py#L260-L326)

### `processing` — a second home for preprocessing knobs

Even though this is the *training* template, it carries a `processing` section (`gpu_batch_size: 64`, `cpu_batch_size: 8`) — the template's own comment states these are *"read by dataset_creation_*.py, not train.py."* This makes the file a complete, self-contained record of one experiment across the whole pipeline.

Sources: [configs/training.example.yaml](configs/training.example.yaml#L201-L207), [deepspot2cell/dataset_creation_xenium.py](deepspot2cell/dataset_creation_xenium.py#L854-L865)

## How a Config Becomes a Running System

The flow from YAML text to artifacts on disk is uniform across all five entrypoints. Every script declares a required `--config` argument, loads the file with `yaml.safe_load` into a plain dictionary, and then reads sections with either strict indexing (for mandatory keys) or `.get()` (for optional ones). The diagram below traces that flow — read it left to right: templates feed preprocessing scripts, whose outputs under `data_folder` are what the training config's `data` section then points at, and finally checkpoints feed the evaluation scripts.

```mermaid
flowchart LR
    subgraph CONFIG["configs/"]
        DC["dataset.example.yaml"]
        TC["training.example.yaml"]
    end
    subgraph PRE["Preprocessing stage"]
        DV["dataset_creation_visium.py"]
        DX["dataset_creation_xenium.py"]
        GH["generate_hybrid_gene_list.py"]
    end
    subgraph TE["Training / evaluation stage"]
        TR["scripts/train.py"]
        EV["evaluation_visium.py"]
        EX["evaluation_xenium.py"]
    end
    subgraph DISK["data_folder (preprocessed artifacts)"]
        H5["expressions{variant}/"]
        EMB["embeddings{variant}/{model_name}/"]
        GL["hybrid gene list JSON"]
    end
    subgraph OUT["{output_dir}/{experiment.name}/"]
        CKPT["checkpoints/ + logs/"]
        STATS["dataset_stats.pt"]
    end
    DC --> DV
    DC --> DX
    TC --> GH
    TC --> TR
    TC --> EV
    TC --> EX
    DV --> H5
    DV --> EMB
    DX --> H5
    DX --> EMB
    GH --> GL
    TR --> CKPT
    TR --> STATS
    CKPT --> EV
    CKPT --> EX
    STATS --> EV
    STATS --> EX
```

Mechanically, each script has a three-line loader like this one from `train.py`; the library also exposes a shared `load_config()` in `deepspot2cell/utils/utils.py` that the preprocessing scripts and gene-list generator import instead of duplicating:

```python
def load_config(path: Path) -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    return cfg
```

The two access styles define an implicit required/optional contract worth memorizing as a beginner. Required keys are indexed directly — `cfg["experiment"]["name"]`, `cfg["normalization"]["normalize"]`, `data_cfg["split"][split_name]["ids"]` — and a typo produces an immediate `KeyError`. Optional keys always go through `.get()` with sensible fallbacks — `dl_cfg.get("batch_size", 4)`, `model_cfg.get("loss_type", "mse")`, `early_cfg.get("enabled", False)` — so omitting them silently activates defaults. There is no config inheritance, merging, or schema validation anywhere in the pipeline: what you write is exactly what the dict contains.

Sources: [scripts/train.py](scripts/train.py#L67-L71), [deepspot2cell/utils/utils.py](deepspot2cell/utils/utils.py#L166-L169), [scripts/evaluation_visium.py](scripts/evaluation_visium.py#L31-L33), [scripts/evaluation_xenium.py](scripts/evaluation_xenium.py#L48-L50), [scripts/train.py](scripts/train.py#L329-L354)

## What Training Writes to Disk (and Evaluation Reads Back)

Once `train.py` resolves `output_dir = Path(cfg["experiment"]["output_dir"]) / cfg["experiment"]["name"]`, it saves everything needed for later reuse into that directory. The normalization statistics object is especially important: `save_dataset_statistics()` persists scalers, gene-wise min/max/range, and flags into `dataset_stats.pt`, and both evaluation scripts locate it *relative to the checkpoint path* (`Path(args.checkpoint).parent.parent / "dataset_stats.pt"`) rather than from the config. This is how evaluation reproduces the exact transformation used at training time.

```
{output_dir}/{experiment.name}/
├── dataset_stats.pt            # normalization state (scalers, gene min/max/range)
├── checkpoints/
│   ├── best-val.ckpt           # monitored metric, save_top_k=1
│   └── last.ckpt               # latest epoch, no monitor
└── logs/                       # CSVLogger metrics
```

> [!TIP]
> Because evaluation reloads normalization from `dataset_stats.pt` next to the checkpoint, keep the `normalization` section identical between your training and evaluation config copies — editing it post-hoc would not change what the model sees, since the persisted statistics win.

Sources: [scripts/train.py](scripts/train.py#L74-L99), [scripts/train.py](scripts/train.py#L347-L359), [scripts/evaluation_visium.py](scripts/evaluation_visium.py#L53-L74), [scripts/evaluation_xenium.py](scripts/evaluation_xenium.py#L70-L94), [scripts/train.py](scripts/train.py#L279-L302)

## Conventions and Common Pitfalls

A few conventions bind the config to the filesystem, and misalignment between them produces the most common beginner errors. The `dataset_variant` suffix appears in three places — the config, the directories preprocessing created, and the directories training reads — and any mismatch means "file not found." The `cell_gt_available` flag controls whether per-cell expressions are loaded from H5 files, trading memory for supervision. The table below maps symptoms to causes and fixes.

| Symptom | Underlying cause | Fix |
|---|---|---|
| `KeyError: 'split'` when preprocessing | Used `dataset.example.yaml`'s organ-keyed layout with `dataset_creation_*.py`, which requires `data.split.<name>.ids` | Use a training-style `split` block, or restructure your copy |
| `ValueError: Split '<name>' not found in config` | `--split` argument names a split absent from `data.split` | Add the split or pick `train`/`val`/`test` |
| `FATAL: Missing preprocessed data files!` | `data_folder`/`dataset_variant` in config don't match directories preprocessing produced | Align `dataset_variant` suffix across all configs |
| Wrong embedding model loaded | `model_name` doesn't match a subfolder under `embeddings{variant}/` | Set `model_name` to the exact directory name |
| Gene-list file not found at evaluation | `ordered_genes_file` is resolved relative to `data_folder`, not CWD | Store it under `data_folder` and use a bare filename |
| Evaluation metrics look re-normalized oddly | `normalization` section edited after training | Restore training-time values; `dataset_stats.pt` supplies the true state |

Sources: [deepspot2cell/dataset_creation_visium.py](deepspot2cell/dataset_creation_visium.py#L925-L952), [deepspot2cell/utils/utils.py](deepspot2cell/utils/utils.py#L128-L149), [scripts/evaluation_visium.py](scripts/evaluation_visium.py#L36-L50), [scripts/evaluation_xenium.py](scripts/evaluation_xenium.py#L53-L67), [scripts/train.py](scripts/train.py#L102-L174)

One more subtlety: the code's built-in defaults occasionally differ from the template's values (e.g., `n_ensemble` defaults to `10` in code but `8` in the template; `neighb_degree` defaults to `0` in code but `1` in the template). Treat the template file as the authoritative starting point and the code defaults as safety nets — and when you upgrade the repository, diff your configs against the refreshed examples to catch newly supported keys such as `scellst` or `gradient_clip_val`, which the code reads but the current template omits or comments out.

Sources: [scripts/train.py](scripts/train.py#L219-L252), [scripts/train.py](scripts/train.py#L314-L326), [configs/training.example.yaml](configs/training.example.yaml#L117-L128)

## Where to Go Next

With the config landscape mapped, the natural progression through this documentation is hands-on first, then deep. The [Tutorial Notebook Series](3-tutorial-notebook-series) walks you through preprocessing, training, and inference using these exact files; [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) explains what the `data`/`processing` sections actually produce on disk; [Lightning Training Workflow](17-lightning-training-workflow) details how the `trainer` section maps onto callbacks and checkpointing; and [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence) expands on the `dataset_stats.pt` mechanism introduced above. When you're ready for an exhaustive key-by-key lookup — including the optional override keys only briefly touched on here — head to the [Configuration Reference](20-configuration-reference). If you'd like a gentler on-ramp before editing YAML at all, revisit [Quick Start](2-quick-start) or [Example Data and HEST Format](4-example-data-and-hest-format).
