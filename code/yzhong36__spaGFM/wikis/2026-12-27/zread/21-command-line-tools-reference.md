

This page is the complete reference for spaGFM's six command-line tools. Every stage of a spatial transcriptomics workflow — data conversion, zero-shot inference, fine-tuning, fine-tuned inference, evaluation, and visualization — is exposed as an installed console command, so you can run the full pipeline without writing any Python. Each tool below documents its purpose, an executable example, and a full parameter table with defaults verified directly from the source code.

## Installation Prerequisites and Command Registry

The console commands are created by `pip install -e .` run from the repository root, after the conda environment is in place. The project's `[project.scripts]` table registers exactly six commands, each mapped to a `main()` function inside a dedicated `CLI_*.py` script. If you skip the editable install, the `spagfm-*` commands will not exist on your `PATH` — and the scripts cannot be run directly either, because they import from the `spaGFM` package namespace.

| Console command | Registered entry point | Workflow stage |
|---|---|---|
| `spagfm-adata2pyg` | `spaGFM.stRoamer.utils.CLI_adata2pyg:main` | Data conversion |
| `spagfm-inference` | `spaGFM.stRoamer.inference.CLI_inference:main` | Zero-shot embedding extraction |
| `spagfm-finetune` | `spaGFM.stRoamer.training.CLI_run_train_ft:main` | Fine-tuning training |
| `spagfm-finetune-inference` | `spaGFM.stRoamer.inference.CLI_run_inference_ft:main` | Fine-tuned prediction |
| `spagfm-evaluate` | `spaGFM.stRoamer.evaluation.CLI_evaluation:main` | Downstream benchmarking |
| `spagfm-plot-umap` | `spaGFM.stRoamer.utils.CLI_plot_UMAP:main` | Visualization |

Sources: [pyproject.toml](pyproject.toml#L43-L49), [README.md](README.md#L25-L37)

Note that core dependencies (torch, PyG, einops, wandb) install with the base package, while `anndata`, `pandas`, and `scanpy` are declared as the optional `data` extra. The conversion, evaluation, and plotting tools import these libraries, so make sure your conda environment provides them (the official `environment.yaml` does).

Sources: [pyproject.toml](pyproject.toml#L19-L37), [README.md](README.md#L23-L31)

## Pipeline Overview: How the Six Tools Chain Together

Before diving into individual tools, it helps to see how files flow between them. The diagram below shows the artifacts each command consumes (left of arrow) and produces (right of arrow). The typical sequence is: convert data → zero-shot inference → evaluation, or convert data → fine-tune → fine-tuned inference → evaluation. This diagram is a Mermaid flowchart: rectangles are files/artifacts, arrows are labeled with the command performing the transformation.

```mermaid
flowchart LR
    A[".h5ad AnnData<br/>(cells, coords, labels, features)"] -->|"spagfm-adata2pyg"| B[".pt PyG graph<br/>(x, edge_index, y)"]
    B -->|"spagfm-inference"| C["Embeddings<br/>(default suffix: spaGFM.pt)"]
    B -->|"spagfm-finetune"| D["Fine-tuned checkpoints<br/>(best_model.pt + per-epoch)"]
    D -->|"spagfm-finetune-inference"| E["Prediction tables<br/>(.h5ad / .csv / .pt)"]
    C -->|"spagfm-evaluate"| F["Metric stats<br/>(*_{method}_spaGFM_{metric}_stat.pt)"]
    E -->|"spagfm-evaluate"| F
    A -.->|"spagfm-plot-umap"| G["UMAP figures<br/>(PNG, 300 DPI)"]
```

Sources: [pyproject.toml](pyproject.toml#L43-L49), [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L31-L108)

A deliberate design detail connects two tools out of the box: `spagfm-inference` saves embedding files with the default suffix `spaGFM.pt`, and `spagfm-evaluate` discovers its inputs by scanning a directory for that exact same default suffix. Keep both defaults (or change both in tandem) and the outputs of inference become the inputs of evaluation automatically.

Sources: [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L78-L82), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L58-L63), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L578-L580)

> [!TIP]
> The `spagfm-*` commands exist only after `pip install -e .` because every CLI script imports `from spaGFM.stRoamer...`. Running `python spaGFM/stRoamer/inference/CLI_inference.py --help` directly still requires the editable install to resolve those package imports — install first, then either invocation style works since each script ends with `if __name__ == "__main__": main()`.

## Tool 1: `spagfm-adata2pyg` — Convert AnnData to PyG Graphs

This tool reads one or more `.h5ad` files (or whole directories of them) and writes one `.pt` PyTorch Geometric graph per input file, ready for fine-tuning or inference. For each file it extracts node features from an `adata.obsm` key, builds a spatial neighbor graph from Delaunay triangulation of the coordinates, encodes string or integer labels into numeric codes, and records an `is_assigned` boolean mask marking which cells carry a real label versus the unassigned sentinel value. The underlying graph construction mathematics is covered in [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction); here we focus only on the command interface.

Sources: [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L2-L2), [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L149-L184)

```bash
# Convert every .h5ad under ./data, reading labels from obs["niche"]
# and node features from obsm["X_pca"]:
spagfm-adata2pyg ./data --label-key niche --repr-key X_pca --recursive

# Single file with explicit output directory and FOV tracking
# (enables the fov_group evaluation split later):
spagfm-adata2pyg ./data/sample1.h5ad \
    --label-key niche --repr-key X_pca \
    --output-dir ./graphs --fov-key fov_id
```

| Flag | Type / Default | Description |
|---|---|---|
| `data_paths` (positional) | one or more paths | `.h5ad` files or directories containing them |
| `--label-key` | required | `adata.obs` column containing labels |
| `--repr-key` | required | `adata.obsm` key containing node features |
| `--output-dir` | default: each input's own directory | Directory for `.pt` outputs |
| `--recursive` | store-true | Search directories recursively for `.h5ad` |
| `--spatial-key` | default `spatial` | `adata.obsm` key with spatial coordinates |
| `--coord-keys` | default `x_pixel y_pixel` | `obs` coordinate columns used if `--spatial-key` is absent |
| `--fov-key` | default None | `obs` column with FOV ids; stores `graph.fov` and `graph.pos` |
| `--threshold` | float, default `0.99` | Quantile threshold for Delaunay edge filtering |
| `--unassigned-label` | default `UNASSIGNED` | Label value treated as unlabeled for `graph.is_assigned` |
| `--overwrite` | store-true | Overwrite existing `.pt` files (refuses otherwise) |
| `--write-updated-h5ad` | store-true | Write `is_assigned` and numeric label codes back into the input `.h5ad` |

Sources: [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L20-L87)

Two validation rules are worth remembering. Coordinates must be a 2D array matching `adata.n_obs` rows, and **at least three observations per file are required** because Delaunay triangulation is undefined below that. Labels are flexible: fully numeric columns are kept as integers (remapped to a contiguous 0..N-1 range if gapped), while anything else is factorized via pandas `Categorical`; the code-to-string mapping is stored on the graph as `label_mapping`.

Sources: [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L109-L126), [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L129-L146)

The output filename is `{input_stem}.pt` placed in `--output-dir` (or next to the input if unset). If the target exists and `--overwrite` was not passed, the tool raises `FileExistsError` and stops. Passing `--write-updated-h5ad` additionally mutates the input `.h5ad` in place, adding an `is_assigned` obs column, a `{label_key}_code` numeric column, and a `{label_key}_mapping` entry in `.uns`.

Sources: [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L187-L201), [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L203-L223)

## Tool 2: `spagfm-inference` — Zero-Shot Embedding Extraction

This tool loads pretrained spaGFM checkpoints and extracts embeddings for your graphs without any training — the model's pretrained representations are applied as-is. It accepts checkpoint files or glob patterns and can iterate over multiple checkpoints × multiple graphs in one invocation. The embedding semantics are explained in [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction); this section documents the command surface.

Sources: [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L2-L12)

```bash
spagfm-inference \
    --model-pattern "/checkpoints/human_317M/step_150000.pt" \
    --graph-paths ./graphs/test1.pt ./graphs/test2.pt \
    --save-path ./embeddings \
    --gpu-id 0 \
    --walk-length 8 \
    --batch-size 256
```

| Flag | Type / Default | Description |
|---|---|---|
| `--model-pattern` | required | Checkpoint glob pattern or exact file path |
| `--graph-paths` | one or more paths, required | `.pt` graph files, or `.h5ad` files carrying `adata.uns['pyG_graph']` |
| `--save-path` | required | Directory for inference outputs (created if missing) |
| `--gpu-id` | int, default `0` | CUDA device index (falls back to CPU if no CUDA) |
| `--batch-size` | int, default `256` | Inference batch size |
| `--walk-length` | int, default None | Override the checkpoint's `params.walk_length` |
| `--n-total-rw` | int, default None | Override the checkpoint's `params.n_total_rw` |
| `--output-suffix` | str, default `spaGFM.pt` | Suffix for saved embedding files |
| `--use-amp` | store-true | Enable automatic mixed precision |
| `--amp-dtype` | `float16` / `bfloat16`, default `bfloat16` | AMP dtype |
| `--weights-only` / `--no-weights-only` | default: weights-only on | Torch checkpoint loading safety mode |

Sources: [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L31-L108)

The run loop is a cross product: every matched checkpoint is evaluated against every input graph. When `--walk-length` or `--n-total-rw` is supplied, the tool patches those values into the checkpoint's `params` dict before inference — and raises a clear `KeyError` if the checkpoint lacks a `params` dictionary. The device is `cuda:{gpu-id}` when CUDA is available, otherwise CPU, so the tool never crashes on a GPU-less machine.

Sources: [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L111-L159)

## Tool 3: `spagfm-finetune` — Fine-Tune Pretrained Checkpoints

This tool adapts pretrained spaGFM weights to a labeled task (classification or regression) using your train/validation graph splits. Its signature feature is the **walk-length sweep**: one complete fine-tuning run is executed for *each* value in `--walk-lengths`, with each run writing checkpoints to its own directory. The fine-tuning head designs (pooling strategies, CLS tokens, decoders) selectable via these flags are detailed in [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies).

Sources: [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L2-L2), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L238-L241)

```bash
spagfm-finetune ./splits/fold1 36M \
    --model-file ./checkpoints/human_36M.pt \
    --task-type classification \
    --epochs 50 --batch-size 80 --lr 0.005

# Minimal single-walk-length run to save disk:
spagfm-finetune ./splits/fold1 \
    --model-file ./checkpoints/human_36M.pt \
    --walk-lengths 8
```

| Flag | Type / Default | Description |
|---|---|---|
| `train_file_fold` (positional) | required | Folder containing `train.pt` and `val.pt` |
| `model_name` (positional) | optional | Label used in output paths, e.g. `36M` |
| `model_weight_file` (positional) | optional | Single pretrained checkpoint (prefer `--model-file`) |
| `--model-file` | repeatable | Pretrained checkpoint; pass multiple times to loop over models |
| `--train-file-name` / `--val-file-name` | default `train.pt` / `val.pt` | Graph filenames inside the fold folder |
| `--train-graph` / `--val-graph` | default None | Explicit graph paths overriding the folder convention |
| `--no-validation` | store-true | Train-only run; skips weighted validation and `best_model.pt` |
| `--save-folder` | default `<fold>/ft_checkpoints` | Checkpoint output root |
| `--frozen-backbone` | store-true | Freeze the backbone encoders |
| `--batch-size` | int, default `80` | Fine-tuning batch size |
| `--lr` | float, default `0.005` | Learning rate |
| `--epochs` | int, default `50` | Number of fine-tuning epochs |
| `--log-every-n-batches` | int, default `50` (0 disables) | Batch-level log frequency |
| `--save-epoch-wise-size` | int, default `1` (0 = best-only) | Save checkpoints every N epochs |
| `--walk-lengths` | one or more ints, default `1 2 ... 8` | Walk lengths to fine-tune (one run per value) |
| `--n-total-rw` | int, default None | Override `n_total_rw` |
| `--task-type` | `classification` / `regression` | Task head type |
| `--output-dim` | int, default None | Decoder dim; auto-inferred from unique labels if unset |
| `--label-attr` | str, default `niche` | Graph attribute copied to `graph.y` before training |
| `--subgraph-pooling` | `attn` / `mean` / `cls`, default `attn` | Subgraph pooling strategy |
| `--subgraph-cls-token` | store-true | Enable a fine-tuning CLS token |
| `--nonlinear-decoder` | store-true | Two-layer decoder instead of the default linear one |
| `--gpu-id` / `--device` | int `0` / str None | Device; `--device` (e.g. `cpu`, `cuda:1`) overrides `--gpu-id` |
| `--use-amp` / `--amp-dtype` | store-true / default `bfloat16` | Mixed precision controls |
| `--log-file` | default `<save_path>/train.log` | Optional log file path |

Sources: [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L17-L142)

Output layout is deterministic: `<save-root>/{frozen|unfrozen}/{model_label}/walk_{N}/`, where the backbone state, model label, and walk length segment each run. The label attribute resolution is forgiving — if `--label-attr` is absent from the graph, an existing `y` attribute is used; if both are missing, training aborts with a clear error. For classification, labels must be non-negative integers and `--output-dim` defaults to the count of unique labels; for regression, the dimension defaults to the label width.

Sources: [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L174-L188), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L209-L241), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L242-L262)

> [!TIP]
> The default `--walk-lengths` of 1 through 8 means one checkpoint launch triggers **eight sequential fine-tuning runs** per model file, each with its own checkpoint directory and log file — a common surprise for first-time users watching disk usage climb. Pass `--walk-lengths 8` for a single production run and reserve the full sweep for experiments.

## Tool 4: `spagfm-finetune-inference` — Predict with Fine-Tuned Checkpoints

This tool applies fine-tuned checkpoints to held-out test graphs and writes per-cell prediction tables. It is checkpoint-source-flexible: you can list files explicitly, supply a glob pattern, or point at a directory root that is searched recursively for files named `best_model.pt` — the default filename produced by `spagfm-finetune` with validation enabled.

Sources: [CLI_run_inference_ft.py](spaGFM/stRoamer/inference/CLI_run_inference_ft.py#L2-L2), [CLI_run_inference_ft.py](spaGFM/stRoamer/inference/CLI_run_inference_ft.py#L52-L66)

```bash
# Predict on all folds of a cross-validation split, using every
# best_model.pt found under the fine-tuning output root:
spagfm-finetune-inference \
    --test-file-folder ./splits \
    --checkpoint-root ./splits/ft_checkpoints/unfrozen/36M \
    --output-dir ./predictions \
    --output-format h5ad
```

| Flag | Type / Default | Description |
|---|---|---|
| `--graph-paths` | one or more paths | Explicit test graph `.pt` files |
| `--test-file-folder` | default None | Folder with `fold*/` subdirectories |
| `--folds` | one or more names, e.g. `1 2 3 4` | Restrict which folds to read from `--test-file-folder` |
| `--test-file-name` | default `test.pt` | Test graph filename inside each fold |
| `--checkpoint-paths` | one or more paths | Explicit fine-tuned checkpoint files |
| `--checkpoint-pattern` | default None | Glob pattern for checkpoints |
| `--checkpoint-root` | default None | Directory searched recursively for `--checkpoint-file-name` |
| `--checkpoint-file-name` | default `best_model.pt` | Filename matched under `--checkpoint-root` |
| `--output-dir` | required | Directory for prediction outputs |
| `--output-format` | `h5ad` / `csv` / `pt`, default `h5ad` | Prediction table format |
| `--label-attr` | str, default `niche` | Graph label attribute surfaced into the output |
| `--batch-size` | int, default `256` | Inference batch size |
| `--pattern-batch-size` | int, default `8192` | Batch size while sampling random-walk patterns |
| `--gpu-id` / `--device` | int `0` / str None | Device selection; `--device` wins |
| `--use-amp` / `--amp-dtype` | store-true / default `bfloat16` | Mixed precision controls |
| `--save-attention` | store-true | Save attention weights as a `.pt` dictionary |
| `--seed` | int, default `12345` | Random seed for pattern generation |

Sources: [CLI_run_inference_ft.py](spaGFM/stRoamer/inference/CLI_run_inference_ft.py#L22-L97)

Graph and checkpoint sources are merged, deduplicated, and validated — every resolved path must exist or the tool aborts with the missing list. Checkpoints must contain an `ft_params` entry (stale or incompatible files fail fast with `KeyError`); stored random-walk caches are stripped from `ft_params` and regenerated fresh from your graph under `--seed`.

Sources: [CLI_run_inference_ft.py](spaGFM/stRoamer/inference/CLI_run_inference_ft.py#L110-L149), [CLI_run_inference_ft.py](spaGFM/stRoamer/inference/CLI_run_inference_ft.py#L170-L202)

Outputs follow two naming patterns: prediction tables are written as `{graph_stem}_ft_predictions.{h5ad|csv|pt}`, where each checkpoint contributes two obs columns — `{checkpoint_name}_prediction` (argmax class) and `{checkpoint_name}_confidence` (max softmax probability). With `--save-attention`, per-graph attention tensors from all checkpoints are collected into `{graph_stem}_attention.pt` keyed by checkpoint name.

Sources: [CLI_run_inference_ft.py](spaGFM/stRoamer/inference/CLI_run_inference_ft.py#L238-L240), [CLI_run_inference_ft.py](spaGFM/stRoamer/inference/CLI_run_inference_ft.py#L269-L282)

## Tool 5: `spagfm-evaluate` — Benchmark Embeddings on Downstream Tasks

This tool scores saved embeddings (or `.h5ad` files with an embedding key in `obsm`) using three standard probes. It handles split generation, low-abundance label filtering, repeated evaluations, and writes one results file per method × metric combination. The statistical methodology behind each probe belongs to [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics); below is the operational reference.

Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L2-L10), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L541-L617)

```bash
spagfm-evaluate \
    --embedding-dir ./embeddings \
    --save-path ./eval_results \
    --output-suffix spaGFM.pt \
    --method linear_probe_node \
    --label-attr niche \
    --embedding-attr spaGFM
```

The `--method` choice determines which probe parameter group matters. All three accept `.pt` embedding graphs or `.h5ad` files; for `.h5ad` input, `--label-attr` names an `obs` column and `--embedding-attr` names an `obsm` key, and the file must carry exactly one value in `obs['dataset']` (or whatever `--dataset-attr` you choose).

| Method | Key parameters (defaults) | Behavior |
|---|---|---|
| `linear_probe_node` | `--linear-probe-lr 0.01`, `--linear-probe-weight-decay 0.001`, `--linear-probe-epochs 100` | Trains a linear classifier on frozen embeddings |
| `knn_node` | `--knn-k 5`, `--knn-batch-size 2048` | k-nearest-neighbor label voting |
| `kmeans_node` | `--kmeans-num-clusters` (defaults to #labels), `--kmeans-n-init 10`, `--kmeans-max-iter 500`, `--kmeans-random-state 0`, `--kmeans-num-runs 10` | Clustering; PCA applied first by default |

Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L65-L188), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L265-L301)

Split and filtering options control how train/test cells are drawn per dataset: `--split` chooses from `low`, `median`, `high`, `very_high` (random cells by abundance class) or `fov_group` (held-out FOV regions, requiring graphs to contain `fov`, `pos`, and `edge_index` — the artifacts written by `spagfm-adata2pyg --fov-key`). `--split-n-regions` (default 4) sets the number of held-out regions, `--split-buffer-hops` (default 48) drops training cells within that many graph hops of any test cell to prevent leakage, and `--split-repeat` (default 10) repeats the protocol. Label filtering drops labels only when *both* thresholds are violated: frequency below `--min-label-ratio` (0.01) *and* count below `--min-label-count` (100); both are ignored for regression metrics.

Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L78-L127), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L208-L232)

Results land in `--save-path` as `{step_name}_{method}_spaGFM_{metric}_stat.pt`, one file per normalized metric, where `step_name` is derived from the embedding filename stem. Argument sanity is enforced up front — cluster counts must be ≥ 2, iteration counts ≥ 1, `--min-label-ratio` in [0, 1) — so misconfiguration fails before any compute is spent.

Sources: [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L545-L558), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L609-L613)

## Tool 6: `spagfm-plot-umap` — Visualize Embeddings

This tool computes and saves UMAP projections from one or more `.h5ad` embedding files, coloring cells by `obs` keys of your choice. It supports incremental PCA pre-reduction (batched, so large datasets fit through a 50-dimensional bottleneck by default) and an optional GPU-backed UMAP via RAPIDS. This is typically the last step after merging inference embeddings into an `.h5ad`.

Sources: [CLI_plot_UMAP.py](spaGFM/stRoamer/utils/CLI_plot_UMAP.py#L2-L2), [CLI_plot_UMAP.py](spaGFM/stRoamer/utils/CLI_plot_UMAP.py#L80-L97)

```bash
spagfm-plot-umap ./figures ./embeddings_merged.h5ad spaGFM \
    --color-keys condition technology \
    --max-cells-per-file 50000
```

| Flag | Type / Default | Description |
|---|---|---|
| `figure_save_folder` (positional) | required | Directory for figures and optional output AnnData |
| `data_paths` (positional) | one or more paths | `.h5ad` files or directories containing them |
| `repr_key` (positional) | required | `adata.obsm` key holding the representation to embed |
| `--color-keys` | default `technology file condition` | `obs` keys used to color plots (missing keys render as `NA`) |
| `--recursive` | store-true | Recursive directory search |
| `--sample-fraction` | float in (0, 1], default None | Fraction of cells sampled per file before UMAP |
| `--max-cells-per-file` | int, default None | Hard cap on cells per input file |
| `--random-state` | int, default `42` | Seed for sampling and UMAP |
| `--n-neighbors` | int, default `15` | UMAP neighborhood size |
| `--min-dist` | float, default `0.5` | UMAP minimum distance |
| `--metric` | default `euclidean` | UMAP distance metric |
| `--pca-dim` | int, default `50` (0 disables) | PCA dimensions before UMAP |
| `--pca-batch-size` | int, default `10000` | Rows per incremental PCA batch |
| `--backend` | `auto` / `cpu` / `gpu` | `gpu` requires RAPIDS cudf/cuml; `auto` falls back to CPU |
| `--dpi` | int, default `300` | Figure DPI |
| `--output-prefix` | default: `repr_key` | Prefix for figure filenames |
| `--save-adata` | default None | Optional `.h5ad` path saving combined obs + X_umap |
| `--show` | store-true | Display plots interactively as well as saving |

Sources: [CLI_plot_UMAP.py](spaGFM/stRoamer/utils/CLI_plot_UMAP.py#L17-L119)

Sampling is deterministic and per-file offset: when subsampling applies, each file draws with seed `random_state + file_index`, producing reproducible downsampled figures. Every sampled cell's obs row is retained alongside its `source_file`, so multi-file UMAPs remain traceable back to their origin.

Sources: [CLI_plot_UMAP.py](spaGFM/stRoamer/utils/CLI_plot_UMAP.py#L141-L156), [CLI_plot_UMAP.py](spaGFM/stRoamer/utils/CLI_plot_UMAP.py#L159-L198)

## Shared Conventions Across All Tools

Three conventions repeat across the CLI family and are worth learning once. Device selection follows a single precedence rule everywhere it appears: an explicit `--device` string (e.g. `cpu`, `cuda:1`) overrides `--gpu-id`, which itself only applies when CUDA is available. Mixed precision is always opt-in via `--use-amp` with `--amp-dtype` defaulting to `bfloat16` everywhere (inference, fine-tuning, and fine-tuned inference alike). Input path handling also repeats: multi-path arguments deduplicate while preserving order, directories are globbed (recursively only when `--recursive` is passed), and missing files produce an error listing exactly which paths were not found.

| Convention | Rule | Where it applies |
|---|---|---|
| Device precedence | `--device` > `--gpu-id` > CPU fallback | finetune, finetune-inference, inference |
| AMP | `--use-amp` to enable; dtype default `bfloat16` | inference, finetune, finetune-inference |
| Path dedup + existence checks | sorted, deduplicated, missing paths reported | all tools with multi-path arguments |
| Overwrite protection | outputs refuse to clobber without a flag (`--overwrite`) | adata2pyg |

Sources: [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L145-L148), [CLI_run_inference_ft.py](spaGFM/stRoamer/inference/CLI_run_inference_ft.py#L100-L103), [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L114-L114)

## Troubleshooting Guide

The tools fail fast with descriptive errors. The table below maps the most common beginner-facing errors to their causes and fixes, all traceable to the raising code sites.

| Error message | Cause | Fix |
|---|---|---|
| `Output exists, pass --overwrite to replace` | Target `.pt` graph already on disk | Add `--overwrite`, or change `--output-dir` |
| `At least three observations are required for Delaunay graph construction` | Input `.h5ad` has fewer than 3 cells | Use a larger tissue section |
| `Missing adata.obsm['...'] and obs coordinate column(s)` | Neither `--spatial-key` nor fallback `--coord-keys` present | Provide correct keys for your data |
| `Checkpoint is missing ft_params` | File is a pretrained (not fine-tuned) checkpoint | Point at outputs of `spagfm-finetune` |
| `Checkpoint is missing params dict; cannot set walk_length` | Override flag used on incompatible checkpoint | Drop `--walk-length`/`--n-total-rw` or use a full checkpoint |
| `Classification labels must be non-negative integers` | Negative labels passed during fine-tuning | Remap labels to 0..N-1 before conversion |
| `Graph is missing both '...' and 'y' labels` | `--label-attr` not present on the graph | Convert with the right `--label-key` |
| `Provide --graph-paths or --test-file-folder` / `Provide --checkpoint-paths, ...` | No input source given | Supply at least one of the listed alternatives |
| `Loading .h5ad input requires the 'anndata' package` | Data extra not installed | Install anndata/scanpy (included in `environment.yaml`) |
| `--test-file-folder` fold missing | Fold name mismatch (expects `fold1` style) | Use `--folds` with matching names; `fold` prefix is auto-added |

Sources: [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L120-L126), [CLI_run_inference_ft.py](spaGFM/stRoamer/inference/CLI_run_inference_ft.py#L181-L182), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L180-L188), [CLI_evaluation.py](spaGFM/stRoamer/evaluation/CLI_evaluation.py#L272-L275)

## Where to Go Next

For guided walkthroughs that use these commands end-to-end, continue with the hands-on pages: run pretrained checkpoints without training in [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial), then adapt them to your labels in [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial). To understand *why* the graph conversion step builds Delaunay neighbors, read [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction); to understand what the zero-shot embeddings represent, see [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction); and to interpret the evaluation statistics produced by `spagfm-evaluate`, consult [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics).
