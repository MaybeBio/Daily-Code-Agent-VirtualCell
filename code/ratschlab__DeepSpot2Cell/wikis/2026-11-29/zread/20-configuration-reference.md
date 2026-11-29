

This page is the exhaustive, code-verified reference for every configuration surface in DeepSpot2Cell. The project uses a deliberately simple convention: plain YAML files loaded with `yaml.safe_load`, consumed as nested dictionaries by the scripts in `scripts/`. There are two distinct configuration surfaces — `configs/training.example.yaml`, which drives training and evaluation, and `configs/dataset.example.yaml`, which drives preprocessing and hybrid gene list construction. Each table below maps every documented key to the exact code location that reads it, including the fallback default used when a key is omitted. This page complements the gentler introduction in [Configuration Files Primer](5-configuration-files-primer); here we go key-by-key.

Sources: [train.py](/scripts/train.py#L67-L71), [dataset.example.yaml](/configs/dataset.example.yaml#L1-L27), [training.example.yaml](/configs/training.example.yaml#L1-L207)

## Configuration Architecture: Which File Feeds Which Entrypoint

The configuration flow follows a hub-and-spoke pattern. `training.example.yaml` is the single source of truth shared by all three runtime entrypoints (`train.py`, `evaluation_xenium.py`, `evaluation_visium.py`), while `dataset.example.yaml` serves the offline preprocessing tools (`dataset_creation_*.py`, `generate_hybrid_gene_list.py`). A critical cross-file contract links training to evaluation: `train.py` persists normalization statistics as `dataset_stats.pt` inside the run directory, and both evaluation scripts relocate that file relative to `--checkpoint` — this is how inference reproduces training-time normalization without any explicit config wiring.

```mermaid
flowchart LR
    subgraph FILES["Configuration Files"]
        TC["configs/training.example.yaml"]
        DC["configs/dataset.example.yaml"]
    end

    subgraph PREPROCESS["Preprocessing Stage"]
        GHL["generate_hybrid_gene_list.py"]
        CR["dataset_creation_visium.py<br/>dataset_creation_xenium.py"]
    end

    subgraph TRAIN["Training Stage — train.py"]
        DS["DS2CDataset"]
        M["DeepSpot2Cell"]
        TR["L.Trainer + Callbacks"]
        STATS[("dataset_stats.pt")]
        CKPT[("checkpoints/best-val.ckpt<br/>checkpoints/last.ckpt")]
    end

    subgraph EVAL["Evaluation Stage"]
        EX["evaluation_xenium.py"]
        EV["evaluation_visium.py"]
    end

    TC --> GHL
    DC --> GHL
    DC --> CR
    TC --> DS
    TC --> M
    TC --> TR
    TR --> STATS
    TR --> CKPT
    TC --> EX
    TC --> EV
    STATS -.->|"loaded via<br/>checkpoint parent dir"| EX
    STATS -.->|"loaded via<br/>checkpoint parent dir"| EV
    CKPT --> EX
    CKPT --> EV
```

Note that the directory layout itself is config-derived: outputs land in `{experiment.output_dir}/{experiment.name}/`, checkpoints in a `checkpoints/` subdirectory, and CSV logs in a `logs/` subdirectory. The evaluation scripts exploit this fixed layout to find `dataset_stats.pt` two levels up from the checkpoint file.

Sources: [train.py](/scripts/train.py#L347-L359), [train.py](/scripts/train.py#L74-L99), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L420-L425), [evaluation_visium.py](/scripts/evaluation_visium.py#L282-L286)

## The `experiment` Section

This small section controls run identity, reproducibility, and output location. All three keys are treated as required by `train.py` — accessing them with plain dictionary indexing (`cfg["experiment"]["name"]`) means a missing key raises `KeyError` rather than falling back silently. Both evaluation scripts also read `experiment.random_seed` before inference to fix RNG state, making evaluation deterministic given the same config.

| Key | Type | Default | Description |
|---|---|---|---|
| `name` | str | *required* | Run name; determines the output subdirectory `{output_dir}/{name}/` |
| `random_seed` | int | *required* | Passed to `fix_seed()` at startup; also forwarded to the `DeepSpot2Cell` constructor for ensemble seeding |
| `output_dir` | path str | *required* | Root directory for all run artifacts (checkpoints, logs, stats) |

Sources: [train.py](/scripts/train.py#L347-L354), [train.py](/scripts/train.py#L236), [training.example.yaml](/configs/training.example.yaml#L6-L9), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L380-L382)

## The `data` Section

The `data` section is the widest-reaching block — it describes where preprocessed tensors live, which morphology embedding model produced them, and how samples are partitioned into train/val/test. The path convention is strict and verified by a pre-flight check: every sample ID must resolve to `{data_folder}/expressions{dataset_variant}/{id}_expressions.h5`, otherwise `evaluation_*` scripts exit before any inference begins.

| Key | Type | Default | Description |
|---|---|---|---|
| `data_folder` | path str | *required* | Root containing `expressions{dataset_variant}/` and `embeddings{dataset_variant}/` |
| `dataset_variant` | str | *required* | Suffix appended to `expressions/` and `embeddings/` directory names; enables parallel preprocessing variants |
| `model_name` | str | *required* | Embedding model identifier; must match the subdirectory inside `embeddings{dataset_variant}/` (e.g., `phikonv2`, `hoptimus1`) |
| `model_path` | path str \| null | `null` | Local weights for models not on HuggingFace Hub; accepts a file or a HF-style directory, which is auto-resolved |
| `ordered_genes_file` | str | *optional* | Hybrid gene list JSON, resolved relative to `data_folder`; read by `evaluation_visium.py` for gene naming, not by `train.py` |
| `load_cell_types` | bool | `False` | Load cell-type labels from H5 files (downstream analysis only) |
| `scellst` | bool | `False` | Enables the scEllSt data-loading mode in the dataset |
| `max_patches_per_sample` | int \| null | `null` | Cap on patches loaded per sample; prevents large samples from dominating |
| `target_patches_per_sample` | int \| null | `null` | Over/undersample each sample to exactly N patches per epoch (balanced multi-tissue training) |
| `qv_thr` | int | documented value `20` | Xenium transcript quality threshold; a preprocessing key kept here for reproducibility |
| `spot_diameter_px` | int | documented value `160` | Visium spot diameter in pixels at processing resolution |
| `patch_size_px` | int | documented value `224` | Patch size fed to the morphology model |

**Split schema** — `data.split` is a nested map with up to three splits (`train`, `val`, `test`), each holding three fields:

| Key | Type | Description |
|---|---|---|
| `type` | `"visium"` \| `"xenium"` | Split modality. Not read by `train.py` itself — but `generate_hybrid_gene_list.py` requires `test.type == "xenium"` to treat those IDs as Xenium panels |
| `cell_gt_available` | bool | `True` loads per-cell expression from H5 (cell-level ground truth); `False` selects the RAM-efficient spot-only path |
| `ids` | list[str] | HEST sample IDs (e.g., `MISC34`, `TENX91`) |

The train/val assembly in `build_datasets` has one behavioral subtlety advanced users should internalize: validation scaling statistics are *not* recomputed — `val_ds` receives the fitted scalers and min/max ranges directly from `train_ds`, guaranteeing that validation loss is measured in training-time normalization space.

Sources: [training.example.yaml](/configs/training.example.yaml#L14-L87), [train.py](/scripts/train.py#L102-L174), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L53-L67), [evaluation_visium.py](/scripts/evaluation_visium.py#L340-L347), [generate_hybrid_gene_list.py](/deepspot2cell/generate_hybrid_gene_list.py#L33-L42)

## The `normalization` Section

Normalization flags flow directly into `DS2CDataset` construction in all three entrypoints. These four keys control the expression transform pipeline (CPM → log1p → optional Z-score/min-max); the full mathematical semantics are covered in [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence).

| Key | Type | Default | Description |
|---|---|---|---|
| `normalize` | bool | *required* | Apply CPM normalization + log1p |
| `norm_counts` | int | *required* | CPM target sum (e.g., `10000` = counts per 10k) |
| `standard_scaling` | bool | *required* | Z-score after log1p (rarely needed) |
| `minmax` | bool | *required* | Min-max scaling after log1p (rarely needed) |

When any scaling is enabled, the fitted parameters are serialized into `dataset_stats.pt` and reloaded by the evaluation scripts — enabling it without understanding that persistence contract will silently break evaluation, because predictions would be denormalized with different statistics.

Sources: [training.example.yaml](/configs/training.example.yaml#L91-L95), [train.py](/scripts/train.py#L113-L116), [train.py](/scripts/train.py#L158-L172), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L409-L412)

## The `dataloader` Section

The dataloader section is optional in code — `build_dataloaders` uses `cfg.get("dataloader", {})`, so omitting the whole section yields batch size 4 and zero workers. Note that the validation loader derives its worker count from the training value (halved, floored at 0), not from an independent key.

| Key | Type | Code default | YAML example | Description |
|---|---|---|---|---|
| `batch_size` | int | `4` | `64` | Spots per batch; 256+ speeds up training but needs proportionally more VRAM |
| `num_workers` | int | `0` | `4` | CPU workers for training data; val workers = `num_workers // 2` (0 if ≤ 2) |

> [!TIP]
> The YAML comment warns about SLURM with COW fork memory accounting: under such schedulers, DataLoader workers can trigger OOM because the fork copies the parent's memory pages. The documented remediation is `num_workers: 0` or `prefetch_factor=1` — a real operational constraint, not a theoretical one.

Sources: [training.example.yaml](/configs/training.example.yaml#L100-L104), [train.py](/scripts/train.py#L177-L206)

## The `model` Section

The largest section, consumed almost entirely by `build_model`, which maps each key onto the `DeepSpot2Cell` constructor via `model_cfg.get(key, default)`. Two dimensions are *not* configurable here: `input_size` (embedding dimension) and `output_size` (gene count) are inferred at runtime by probing `train_ds[0]` — this is what makes the model automatically adapt to any foundation model embedding and any hybrid gene list. Architectural semantics of these knobs live in [DeepSet Phi-Rho Ensemble Design](8-deepset-phi-rho-ensemble-design) and [Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding).

### Optimizer and Schedule

| Key | Type | Code default | Description |
|---|---|---|---|
| `lr` | float | `1.0e-4` | Learning rate |
| `weight_decay` | float | `1.0e-6` | Weight decay |
| `warmup_epochs` | int | `0` | Linear LR warmup duration |
| `cosine_epochs` | int | `trainer.max_epochs` if unset | Cosine decay horizon; set to expected early-stopping epoch. `0`/`0` disables scheduling (constant LR) |
| `eta_min_factor` | float | `0.01` | Final LR = `lr × eta_min_factor` |

### Architecture

| Key | Type | Code default | Description |
|---|---|---|---|
| `n_ensemble` | int | `10` in code; example YAML uses `8` | Number of Phi/Rho ensemble members (median/mean aggregated) |
| `n_ensemble_phi` | int \| null | `None` | Override Phi ensemble count independently |
| `n_ensemble_rho` | int \| null | `None` | Override Rho ensemble count independently |
| `phi2rho_size` | int | `512` | Hidden dimension of Phi/Rho MLPs; `512` for phikonv2 (emb_dim 768), `2048` for hoptimus1 (emb_dim 1536) |
| `dropout` | float | `0.3` | Shared dropout applied to all layers |
| `dropout_phi` / `dropout_rho` | float | `None` | Per-module dropout overrides — **see caution below** |
| `neighb_degree` | int | `0` in `build_datasets` | Visium hex-neighbor context depth; `0` = none, `1` = 6 neighbors (recommended) |
| `cell_gt_available` | bool | `False` | Whether the training split has per-cell ground truth (almost always `false` for Visium) |

### Loss, Aggregation, and Optional Modules

| Key | Type | Code default | Description |
|---|---|---|---|
| `loss_type` | str | `"mse"` | One of `"mse"`, `"pearson_mse"`, `"huber"`, `"pearson_huber"` |
| `huber_delta` | float | `1.0` | Delta for Huber variants (ignored by MSE variants) |
| `pooling` | `"sum"` \| `"mean"` | `"sum"` | How per-cell features are pooled before Rho |
| `predict_then_sum` | bool | `False` | Physically-correct variant: Rho per-cell in linear space, then sum, then log1p |
| `use_attention` | bool | `False` | Multi-head self-attention over cells before aggregation |
| `attention_heads` | int | — | Heads for the attention module |
| `use_positional_encoding` | bool | `False` | Learnable spatial encoding from (x, y) cell centroids |
| `input_layer_norm` | bool | `False` | LayerNorm on raw embeddings before Phi (helps hoptimus1 scale variance) |
| `pool_layer_norm` | bool | `False` | LayerNorm after pooling, before Rho |
| `context_dropout` | float | `0.0` | Randomly zeros neighbor embeddings during training (regularization against context over-reliance) |
| `aux_loss_weight` | float | `0.0` | Auxiliary spot-consistency loss weight; `0.0` disables |

> [!TIP]
> **Naming mismatch to know about:** the commented-out overrides in the example YAML are written as `p_phi` / `p_rho`, but `build_model` actually reads `dropout_phi` / `dropout_rho`. If you uncomment the YAML as-is, the per-module dropout will silently not take effect. Similarly, the YAML's `n_ensemble: 8` and "8 is a good default" comment diverge from the code fallback of `10` — the explicit YAML value always wins, so keep it set.

Sources: [train.py](/scripts/train.py#L209-L257), [training.example.yaml](/configs/training.example.yaml#L109-L181)

## The `trainer` Section

These keys configure the PyTorch Lightning `Trainer` and its callbacks. Two checkpointing callbacks are installed unconditionally: a monitored `best-val` checkpoint and an unmonitored `last` checkpoint, both written to `{output_dir}/{experiment.name}/checkpoints/`. Early stopping is opt-in via `enabled: true`.

| Key | Type | Code default | Description |
|---|---|---|---|
| `max_epochs` | int | `50` | Maximum training epochs |
| `accelerator` | `"auto"` \| `"gpu"` \| `"cpu"` | `"auto"` | Hardware accelerator |
| `devices` | int \| `"auto"` | `1` | Number of GPUs |
| `precision` | `32` \| `16` | `32` | Precision mode (`16` = mixed precision) |
| `accumulate_grad_batches` | int | `1` | Gradient accumulation steps |
| `gradient_clip_val` | float \| null | `None` | Gradient clipping value |
| `log_every_n_steps` | int | `50` | Logging frequency |

**Early stopping sub-block** (`trainer.early_stopping`):

| Key | Type | Code default | Description |
|---|---|---|---|
| `enabled` | bool | `False` | Opt-in switch — code checks this before appending the callback |
| `monitor` | str | `"val_loss"` | Metric to watch; `"val_spot_pearson"` requires `mode: max` |
| `patience` | int | `5` in code; YAML example uses `10` | Epochs without improvement before stopping |
| `mode` | `"min"` \| `"max"` | `"min"` | Direction of improvement |
| `min_delta` | float | `0.0` | Minimum improvement threshold |

The same `monitor`/`mode` pair controls *both* early stopping and best-checkpoint selection — changing the monitor redirects the "best model" definition, so the two are coupled by design. Additionally, `train.py` auto-detects multi-node SLURM execution from the `SLURM_NNODES` environment variable and forwards it to the Trainer, so multi-node jobs need no config change.

Sources: [training.example.yaml](/configs/training.example.yaml#L186-L200), [train.py](/scripts/train.py#L260-L326), [train.py](/scripts/train.py#L310-L318)

## The `processing` Section (Preprocessing Time)

This section exists in both YAML files but is **not read by `train.py`** — as its own comment states, it is consumed by the offline preprocessing utilities and gene list generation. `generate_hybrid_gene_list.py` reads `processing.qv_thr` with a code fallback of `20` and ignores its absence gracefully, while `dataset_creation_*.py` use the batch sizes for GPU/CPU embedding extraction during tile processing.

| Key | Type | Documented value | Description |
|---|---|---|---|
| `gpu_batch_size` | int | `32` (dataset.yaml) / `64` (training.yaml) | Image batch size for embedding extraction on GPU |
| `cpu_batch_size` | int | `8` | Fallback batch size on CPU |
| `qv_thr` | int | `20` | Xenium transcript quality-value filter applied during preprocessing |

Sources: [training.example.yaml](/configs/training.example.yaml#L204-L207), [dataset.example.yaml](/configs/dataset.example.yaml#L24-L27), [generate_hybrid_gene_list.py](/deepspot2cell/generate_hybrid_gene_list.py#L42)

## The `dataset.example.yaml` Schema (Preprocessing Surface)

The preprocessing config mirrors the shape of the training config but is organized around an *organ-first* hierarchy: each tissue key (e.g., `lung`) declares its own gene list and its own `train`/`ood` sample partitions, enabling per-organ preprocessing runs against a shared `data_folder`. The pixel/micron dimension pair is mutually exclusive — the example shows pixel keys active (`spot_diameter_px: 160`, `patch_size_px: 224`) with micron equivalents commented out, and this dimensional contract feeds directly into the tile extraction covered in [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing).

| Key | Type | Documented value | Description |
|---|---|---|---|
| `data.data_folder` | path | — | Absolute path to HEST data root |
| `data.dataset_variant` | str | `_v1` | Output directory suffix for this preprocessing run |
| `data.model_name` | str | `phikonv2` | Target morphology model for embeddings |
| `data.model_path` | path | — | Local weights; accepted as a weights file or a HF-style directory, auto-resolved by probing `pytorch_model.bin`/`model.safetensors`/`*.bin`/`*.pth` |
| `data.spot_diameter_px` | int | `160` | Visium spot diameter in pixels |
| `data.patch_size_px` | int | `224` | Patch extraction size in pixels |
| `data.qv_thr` | int | `20` | Transcript QC threshold |
| `<organ>.ordered_genes_file` | str | `lung_ordered_genes.json` | Per-organ ordered gene list artifact |
| `<organ>.train.dataset_ids` | list[str] | — | Sample IDs for the organ's training partition |
| `<organ>.ood.dataset_ids` | list[str] | `[]` | Sample IDs held out for out-of-distribution evaluation |
| `processing.gpu_batch_size` | int | `32` | GPU embedding extraction batch |
| `processing.cpu_batch_size` | int | `8` | CPU embedding extraction batch |

Sources: [dataset.example.yaml](/configs/dataset.example.yaml#L1-L27), [utils_image.py](/deepspot2cell/utils/utils_image.py#L101-L115)

## CLI Reference for Config-Consuming Scripts

Every entrypoint pairs a `--config` YAML with script-specific overrides. The evaluation scripts deliberately re-read the *same* training YAML rather than introducing a separate eval config — which is why the `data.split` schema requires all three splits to coexist even when only one is evaluated at a time.

| Script | Argument | Required | Default | Description |
|---|---|---|---|---|
| `train.py` | `--config` | yes | — | Path to training YAML |
| `train.py` | `--debug` | no | off | Verbose debug logging incl. RAM/VRAM and batch shape printing |
| `evaluation_xenium.py` | `--config` | yes | — | Path to training YAML |
| `evaluation_xenium.py` | `--checkpoint` | yes | — | Lightning checkpoint; also anchors the `dataset_stats.pt` lookup and results output dir |
| `evaluation_xenium.py` | `--split` | no | `test` | Which `data.split` entry to evaluate |
| `evaluation_xenium.py` | `--device` | no | `cuda` if available | Torch device |
| `evaluation_xenium.py` | `--debug` | no | off | Verbose mode |
| `evaluation_visium.py` | `--config` | yes | — | Path to training YAML |
| `evaluation_visium.py` | `--checkpoint` | yes | — | Checkpoint path (same stats-file anchoring) |
| `evaluation_visium.py` | `--split` | no | `val` | One of `train`, `val`, `test` — validated against `data.split` keys |
| `evaluation_visium.py` | `--device` | no | `cuda` if available | Torch device |

Two consumption asymmetries are worth noting: the Xenium evaluator defaults `cell_gt_available` to `True` when absent from the split config (cell-level ground truth is the point of Xenium evaluation), and it restricts the dataset to Xenium panel genes via `ordered_genes_file` while the model still emits the full gene space — predictions are filtered post-hoc. The Visium evaluator hardcodes its inference loader to `batch_size=64`, bypassing the `dataloader` section entirely, since evaluation throughput is not a training-time trade-off.

Sources: [train.py](/scripts/train.py#L329-L337), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L367-L374), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L396-L429), [evaluation_visium.py](/scripts/evaluation_visium.py#L238-L244), [evaluation_visium.py](/scripts/evaluation_visium.py#L290)

## Cross-File Contracts: The Artifact Graph

The configuration system's correctness depends on three implicit contracts between files — none of them validated by schema, all of them verifiable in code:

1. **`dataset_stats.pt` relocation contract.** `train.py` saves statistics to `{output_dir}/{name}/dataset_stats.pt`; evaluation scripts compute the path as `Path(args.checkpoint).parent.parent / "dataset_stats.pt"`. Because checkpoints live in `{output_dir}/{name}/checkpoints/`, `parent.parent` lands exactly on the run directory. If you move checkpoints out of the training layout, statistics silently won't load and the script merely prints a warning while assuming no scaling.
2. **`model_name` ↔ embeddings directory contract.** `model_name` must equal the subdirectory name under `embeddings{dataset_variant}/`, since the dataset loader composes paths from it. A typo surfaces as a file-not-found deep inside dataset iteration, not at config parse time.
3. **Gene-order contract.** `ordered_genes_file` JSON defines the model's output column order. `evaluation_visium.py` resolves it relative to `data_folder` and aligns gene names to prediction indices; the Xenium evaluator uses the same file to pre-filter the dataset to panel genes. Regenerating the gene list after training invalidates all checkpoints — the full procedure is documented in [Hybrid Gene List Construction](15-hybrid-gene-list-construction).

```mermaid
flowchart TB
    subgraph RUNDIR["{output_dir}/{experiment.name}/"]
        STATS["dataset_stats.pt<br/>(normalization params)"]
        BEST["checkpoints/best-val.ckpt<br/>(monitor-selected)"]
        LAST["checkpoints/last.ckpt<br/>(final epoch)"]
        LOGS["logs/<br/>(CSVLogger)"]
    end
    TRAINCFG["training.yaml<br/>experiment.output_dir + experiment.name"] --> RUNDIR
    USER["--checkpoint argument"] -->|"parent.parent"| STATS
    STATS -->|"warning only if missing"| EVALCFG["Evaluation scripts<br/>(assume no scaling)"]
```

Sources: [train.py](/scripts/train.py#L74-L99), [train.py](/scripts/train.py#L279-L300), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L70-L77), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L420-L422), [evaluation_visium.py](/scripts/evaluation_visium.py#L53-L59), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L656-L659)

## Key Extraction Utilities Behind the Scenes

Two helper layers sit between YAML and the model, and both are worth knowing when extending the configuration. First, preprocessing scripts import a shared `load_config` from `deepspot2cell.utils.utils` rather than reimplementing YAML parsing — so any config-loading change propagates to the whole preprocessing suite. Second, the morphology model registry in `utils_image.py` defines what `model_name` values are legal: beyond the two documented defaults, the registry pattern supports additional vision foundation models (e.g., the `MidnightWrapper` concatenates CLS and mean-patch tokens into a 3072-dim embedding, which is why `phi2rho_size: 2048` guidance depends on which model you pick). QC behavior during preprocessing is anchored by module-level defaults — `DEFAULT_FOREGROUND_THRESHOLD = 50` and `DEFAULT_HSV_RATIO = 35` — which are constants in code rather than YAML keys, a deliberate boundary between tunable pipeline parameters and fixed QC policy as described in [Tile Quality Control Filters](14-tile-quality-control-filters).

Sources: [dataset_creation_visium.py](/deepspot2cell/dataset_creation_visium.py#L31-L32), [dataset_creation_xenium.py](/deepspot2cell/dataset_creation_xenium.py#L23-L24), [utils_image.py](/deepspot2cell/utils/utils_image.py#L28-L45), [utils_image.py](/deepspot2cell/utils/utils_image.py#L62-L64)

## Common Configuration Pitfalls

| Pitfall | Symptom | Root Cause | Fix |
|---|---|---|---|
| Uncommenting `p_phi`/`p_rho` from the YAML | Per-module dropout silently stays `None` | `train.py` reads keys `dropout_phi`/`dropout_rho` | Rename the keys to `dropout_phi`/`dropout_rho` |
| Missing `data.split.train.ids` | Immediate `ValueError` at startup | `build_datasets` validates train IDs explicitly | Populate at least one training ID |
| Checkpoint moved out of run directory | Evaluation runs but warns "Stats file not found. Assuming no scaling" | `parent.parent` no longer resolves to run dir | Keep checkpoints in `checkpoints/`, or copy `dataset_stats.pt` alongside |
| `test.type` not `"xenium"` in training YAML | `generate_hybrid_gene_list.py` falls back to Visium-only HVG selection | The tool gates Xenium extraction on `type == "xenium"` | Set `type: xenium` on the test split |
| `dataloader` section omitted | Tiny effective batch size (4), single-process loading | `cfg.get("dataloader", {})` defaults | Add explicit `batch_size`/`num_workers` |
| `standard_scaling: true` at eval without stats | Predictions in wrong scale | Scaling params only exist in `dataset_stats.pt` | Preserve the run-directory layout |

Sources: [train.py](/scripts/train.py#L129-L136), [train.py](/scripts/train.py#L229-L230), [evaluation_xenium.py](/scripts/evaluation_xenium.py#L70-L73), [generate_hybrid_gene_list.py](/deepspot2cell/generate_hybrid_gene_list.py#L39-L51), [train.py](/scripts/train.py#L177-L180)

## Where to Go Next

With the full key inventory in hand, the natural progression through the catalog is to see these keys in action: [Lightning Training Workflow](17-lightning-training-workflow) traces the `trainer` and `model` sections through the training loop, [Benchmark Evaluation Protocols](19-benchmark-evaluation-protocols) covers how the evaluation scripts' CLI options shape metric computation, and [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context) explains what `neighb_degree` and the split flags actually do to tensor construction. For the upstream half of `dataset.example.yaml`, continue with [Visium and Xenium Preprocessing](12-visium-and-xenium-preprocessing) and [Foundation Model Embedding Extraction](13-foundation-model-embedding-extraction).
