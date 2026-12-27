
![scFM BenchScope logo](https://github.com/marakeby/scfm-benchscope/blob/main/docs/assets/scfm-benchscope-logo.png?raw=true)

# Dataset and Weights Setup

This page walks you through acquiring the two categories of large artifacts that benchmark experiments consume — **benchmark datasets** (`.h5ad` single-cell files plus precomputed split files) and **model weights** (pretrained checkpoints and gene/token dictionaries) — and wiring their locations into the evaluation engine. Installation of the software itself (Pixi environments, pip, Docker) is covered separately in [Installation and Environments](3-installation-and-environments); the repository is explicit that "weights and datasets are not inside the environments," so this provisioning step is always your responsibility.

Sources: [installation.md](/docs/installation.md#L32-L33), [download_data.sh](/scripts/download_data.sh#L1-L3)

## The Provisioning Pipeline at a Glance

The setup follows a fixed three-step order that the repository's scripts encode in their header comments: model weights (`(2)`), then datasets (`(3)`), with package installation as step `(1)`. Between downloads and your first experiment sits a thin path-resolution layer — `setup_path.py` — that translates relative fragments inside experiment YAML files into absolute filesystem locations using environment variables. The entire flow looks like this:

```mermaid
flowchart LR
    A["Install software<br/>(pixi install)"] --> B["Step 1: source<br/>set_runtime_paths.sh"]
    B --> C["Step 2: download<br/>model weights"]
    C --> D["Step 3: download<br/>datasets"]
    D --> E["run-exp reads YAML<br/>relative fragments"]
    E --> F["setup_path.py joins<br/>SCFM_MODELS_PATH / SCFM_DATA_PATH"]
    F --> G["Evaluation engine<br/>loads real files"]
```

Both download scripts are config-file-driven: you copy an `.env.example` template into a real `.env` file, edit it, and run the script. Neither script downloads anything until you set at least one transport variable — an empty configuration exits gracefully with "Nothing to do."

Sources: [download_data.sh](/scripts/download_data.sh#L1-L8), [download_model_weights.sh](/scripts/download_model_weights.sh#L1-L8), [set_runtime_paths.sh](/scripts/set_runtime_paths.sh#L1-L9)

## Step 1: Configure Runtime Paths

Before downloading anything, decide where artifacts will live on your machine. The evaluation engine reads three environment variables at Python import time: `SCFM_DATA_PATH` (where datasets resolve), `SCFM_MODELS_PATH` (where checkpoints resolve), and `SCFM_OUTPUT_PATH` (where run outputs and the global `metrics_runs.csv` ledger are written). An optional fourth variable, `SCFM_PARAMS_PATH`, can replace the bundled experiment YAML tree with your own.

The repository ships a loader script that makes this ergonomic. Copy the example config, edit the values, then **source** (do not execute) the script so the exports affect your current shell:

```bash
cp scripts/config/runtime_paths.env.example scripts/config/runtime_paths.env
$EDITOR scripts/config/runtime_paths.env
source scripts/set_runtime_paths.sh
```

The script has two safety properties worth knowing as a beginner: it refuses to run when executed directly (which would affect only a subshell and silently do nothing), and any variable you already exported in your shell is left unchanged — the config file only fills in the gaps. If no config file exists, the defaults reproduce the repository's original layout under `$HOME/mnt/`.

| Variable | Default in loader script | Purpose |
| --- | --- | --- |
| `SCFM_DATA_PATH` | `$HOME/mnt/DATA` | Base directory for relative `dataset.path` fragments |
| `SCFM_MODELS_PATH` | `$HOME/mnt/MODELS` | Base directory for relative checkpoint/dictionary fragments |
| `SCFM_OUTPUT_PATH` | `$HOME/mnt/__output_v6` | Run directories and global run ledger |
| `SCFM_PARAMS_PATH` | unset (bundled YAML used) | Optional custom experiment YAML root |

Sources: [setup_path.py](/src/scfm_cancer_eval/setup_path.py#L17-L29), [runtime_paths.env.example](/scripts/config/runtime_paths.env.example#L1-L14), [set_runtime_paths.sh](/scripts/set_runtime_paths.sh#L11-L34), [running-evaluations.md](/docs/running-evaluations.md#L28-L46)

> [!TIP]
> `SCFM_DATA_PATH` and friends are read **once, at import time** of `setup_path.py` — not at load time of each dataset. If you change a path variable, restart your Python process or your `run-exp` invocation; a stale shell session will keep resolving to the old location.

## Step 2: Download Model Weights

Model weights are fetched by `scripts/download_model_weights.sh`, driven by a config file you create from its example. The script supports three independent mechanisms, each activated by a flag in `model_weights.env`, and it works through the Pixi-managed Python environment (`pixi run -e default python`) so `huggingface_hub` is available even before you configure anything else.

| Mechanism | Activation flag | What it fetches | Lands where |
| --- | --- | --- | --- |
| Git LFS pull | `PULL_GENEFORMER_LFS=1` | Large Geneformer objects already cloned into `third_party/Geneformer` | Inside that checkout |
| HF checkpoint snapshot | `HF_DOWNLOAD_GENEFORMER_V2_104M=1` | The Geneformer V2 104M model repo (`ctheodoris/Geneformer-V2-104M` by default) | `$MODEL_ROOT/Geneformer-V2-104M` |
| HF dictionary snapshot | `HF_DOWNLOAD_GENEFORMER_DICTS=1` + `HF_REPO_GENEFORMER_DICTS` | Geneformer token/gene dictionaries | `DICT_DEST` (default `$HOME/mnt/gf_dicts_v2`) |

The workflow is the same copy-edit-run pattern as the data script:

```bash
cp scripts/config/model_weights.env.example scripts/config/model_weights.env
$EDITOR scripts/config/model_weights.env
bash scripts/download_model_weights.sh
```

Internally, each Hugging Face download goes through a `hf_snapshot` helper that calls `huggingface_hub.snapshot_download(repo_id, local_dir, token)`. For **gated models**, set `HF_TOKEN` (or `HUGGINGFACE_HUB_TOKEN`) in the env file — the helper reads either automatically. When the script finishes it prints the resolved `MODEL_ROOT`, which must match where your experiment YAML expects weights to sit (the next section shows exactly how that expectation is expressed).

Sources: [download_model_weights.sh](/scripts/download_model_weights.sh#L11-L81), [model_weights.env.example](/scripts/config/model_weights.env.example#L1-L26)

## Step 3: Download Benchmark Datasets

Datasets are fetched by `scripts/download_data.sh`, the third script in the numbered sequence. Unlike weights — which are model-specific snapshots — datasets are large `.h5ad` expression matrices plus JSON split files, and the script offers **three interchangeable transports** so you can pull from whatever source hosts your copy:

| Transport | Variable | Tool required | Default destination |
| --- | --- | --- | --- |
| Google Cloud Storage | `GCS_SYNC_URI` | `gsutil` (Google Cloud SDK) | `$DATA_ROOT/mnt/DATA/` |
| HTTP(S) single file | `DATA_URL` (+ optional `DATA_DEST`) | `curl` or `wget` | `$DATA_ROOT/mnt/DATA/downloaded.h5ad` |
| Local/NFS rsync | `RSYNC_SRC` | `rsync` | `$DATA_ROOT/mnt/DATA/` |

A minimal config syncing a bucket prefix looks like this (the example file comments suggest `gs://your-bucket/brca_full/` as the GCS pattern):

```bash
cp scripts/config/data_download.env.example scripts/config/data_download.env
$EDITOR scripts/config/data_download.env
bash scripts/download_data.sh
```

Two details matter for correctness. First, `DATA_ROOT` defaults to `$HOME`, and all destination paths are constructed underneath it — this is deliberate, because the script's closing message reminds you to point `setup_path.py`'s `DATA_PATH` at the same root. Second, the HTTP transport's example destination (`brca_full/cancer_cells_only.h5ad`) mirrors a fragment that actually appears in bundled experiment configs, reinforcing that **your directory layout underneath `DATA_ROOT` must match the fragments in the YAML files you plan to run**.

Sources: [download_data.sh](/scripts/download_data.sh#L9-L63), [data_download.env.example](/scripts/config/data_download.env.example#L1-L19)

## The Path Resolution Contract: How Downloads Meet Experiments

This is the conceptual heart of the setup. Experiment YAML files never contain absolute paths to your disks. Instead they contain **relative fragments**, and `setup_path.py` joins them against the environment variables from Step 1. Understanding this contract means you can predict exactly where each downloaded artifact must land.

For **datasets**, a bundled config like the BRCA cell-type experiment references `dataset.path: brca_full/cells_only_13gigs.h5ad` and split files under `data_splits/brca_full/brca_cell_type/`. These fragments resolve under `SCFM_DATA_PATH` — the documented contract states this variable is used "for relative `dataset.path` values."

```mermaid
flowchart TB
    subgraph YAML["Bundled experiment YAML"]
        D1["dataset.path:<br/>brca_full/cells_only_13gigs.h5ad"]
        D2["train_test_split:<br/>data_splits/brca_full/brca_cell_type/...json"]
        M1["model_dir: Geneformer"]
        M2["dict_dir: Geneformer/gf_dicts_v2"]
    end
    subgraph ENV["Environment (Step 1)"]
        E1["SCFM_DATA_PATH<br/>e.g. $HOME/mnt/DATA"]
        E2["SCFM_MODELS_PATH<br/>e.g. $HOME/mnt/MODELS"]
    end
    D1 --> J1["Joined at load time"] --> F1["SCFM_DATA_PATH/brca_full/...h5ad"]
    D2 --> J1 --> F2["SCFM_DATA_PATH/data_splits/..."]
    M1 --> J2["resolve_under_models_path()"] --> F3["SCFM_MODELS_PATH/Geneformer"]
    M2 --> J2 --> F4["SCFM_MODELS_PATH/Geneformer/gf_dicts_v2"]
    E1 -.feeds.-> J1
    E2 -.feeds.-> J2
```

For **model weights**, the resolution is implemented explicitly: `resolve_under_models_path()` takes any non-empty relative string and returns `MODELS_PATH/value`, leaving absolute paths untouched, and `resolve_models_path_params()` walks nested parameter dicts recursively so keys such as `model_dir` and `dict_dir` resolve at any depth (including nested blocks like `continue_training`). A concrete example: the Geneformer V2 104M config sets `model_dir: Geneformer` and `dict_dir: Geneformer/gf_dicts_v2`, so after Step 2 downloads the checkpoint into `$MODEL_ROOT/Geneformer-V2-104M`, the HF download destination (repo basename) and the YAML fragment must agree.

The bundled dataset tree spans five cancer studies — `brca` (subtype, cell type, chemo, immunotherapy pre/post, outcome), `crc`, `luad`, `melanoma`, and `pancancer` — each with configs referencing fragments under the same `SCFM_DATA_PATH` root. If your GCS/rsync source replicates that layout (e.g., a `brca_full/` prefix), everything resolves without any YAML editing.

| Artifact type | Where YAML references it | Resolved against | Produced by |
| --- | --- | --- | --- |
| Raw expression matrix | `dataset.path` | `SCFM_DATA_PATH` | `download_data.sh` (any transport) |
| Train/test & CV split JSONs | `train_test_split` / `cv_splits` | `SCFM_DATA_PATH` | Same download (they ship with the dataset) |
| Checkpoint directory | `embedding.params.model_dir` | `SCFM_MODELS_PATH` | `download_model_weights.sh` (HF snapshot or LFS) |
| Gene/token dictionaries | `embedding.params.dict_dir` | `SCFM_MODELS_PATH` | `download_model_weights.sh` (`HF_DOWNLOAD_GENEFORMER_DICTS`) |

Sources: [dataset_full.yaml](/src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml#L4-L12), [cancer_cells.yaml](/src/scfm_cancer_eval/yaml/datasets/brca/chemo/cancer_cells.yaml#L4-L12), [V2-104M-i4096.yaml](/src/scfm_cancer_eval/yaml/models/geneformer/V2-104M-i4096.yaml#L11-L12), [setup_path.py](/src/scfm_cancer_eval/setup_path.py#L27-L55), [running-evaluations.md](/docs/running-evaluations.md#L38-L44), [data_loader.py](/src/scfm_cancer_eval/data/data_loader.py#L97-L110)

> [!TIP]
> The fastest sanity check after downloads: run `pixi run -e default run-exp exp/pca/n50/brca_cell_type.yaml`. PCA/HVG baselines run in the default environment with no model weights, so a successful run proves your `SCFM_DATA_PATH` layout is correct before you invest in model-specific downloads.

## Verify and Troubleshoot

Before running a real experiment, verify the three-way alignment between (a) your env-file settings, (b) the actual filesystem layout the scripts produced, and (c) the fragments in the YAMLs you intend to run. The most common beginner failure mode is a mismatch between the download destination and the YAML fragment — for example, syncing a bucket whose files unpack under a different prefix than `brca_full/`.

| Symptom | Likely cause | Fix |
| --- | --- | --- |
| "Nothing to do" from download script | No transport variable set in the `.env` | Set `GCS_SYNC_URI`, `DATA_URL`, or `RSYNC_SRC` |
| `gsutil not found` | Google Cloud SDK missing | Install SDK, run `gcloud auth login` |
| Gated-model download fails with 401/403 | Missing or invalid HF token | Add `HF_TOKEN` to `model_weights.env` |
| Experiment can't find `.h5ad` | Fragment mismatch between YAML and `SCFM_DATA_PATH` layout | Align directory names, or edit `dataset.path` |
| Weights not found but datasets work | `SCFM_MODELS_PATH` unset or `model_dir` fragment mismatch | Re-source `set_runtime_paths.sh`, check HF destination name |
| Path changes have no effect | Variables read at import time; stale process | Restart the Python process / re-run `run-exp` |

For debugging dataset contents themselves (obs columns, layer names, label keys that your YAML filters on), the repository provides `scripts/inspect_h5ad_metadata.py` as an inspection utility. Note also that a helpful short-circuit exists for development: dataset YAMLs contain commented-out `max_cells` subsample options, and the `run-exp` CLI accepts `--max-cells` for the same purpose.

Sources: [download_data.sh](/scripts/download_data.sh#L17-L24), [download_model_weights.sh](/scripts/download_model_weights.sh#L34-L58), [dataset_full.yaml](/src/scfm_cancer_eval/yaml/datasets/brca/cell_type/dataset_full.yaml#L28-L32), [running-evaluations.md](/docs/running-evaluations.md#L82-L89)

## Where to Go Next

With artifacts provisioned and paths wired, you are ready to launch evaluations. The natural progression through the catalog:

1. **[Evaluating Your Own Model](5-evaluating-your-own-model)** — if your goal is benchmarking a custom model via the adapter protocol, this is your next stop.
2. **[Experiment Runner Pipeline](7-experiment-runner-pipeline)** — to understand what happens between `run-exp` and the results directory, including how the resolved configuration is assembled.
3. **[YAML Composition System](8-yaml-composition-system)** — to learn how the `dataset`, `models`, and `exp` YAML trees you just provisioned for are composed into full experiment configs.

The dedicated [Running Evaluations](docs/running-evaluations.md) reference also documents the `pixi run download-data` / `pixi run download-models` task aliases, which are thin wrappers around the two scripts covered on this page — useful once the manual copy-edit-run flow above feels routine.
